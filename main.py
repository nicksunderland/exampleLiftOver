#!/usr/bin/env python3
"""
Download UCSC's liftOver utility, run it on an example GWAS dataset to
convert coordinates from hg19 to hg38, and report any variants that land
on a *different chromosome* after the conversion.

Chromosome-switching on liftOver is a known, if uncommon, phenomenon: a
handful of regions were rearranged between genome assembly builds (often
around centromeres, segmental duplications, or contig patches), so a
position that was on chr1 in hg19 can genuinely map to chr21 in hg38.
The bundled example dataset (resources/example_gwas_hg19.tsv) includes
variants deliberately drawn from several such regions alongside ordinary
variants, so a normal run of this script will show both stable and
switching variants.
"""

import argparse
import platform
import stat
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESOURCES = ROOT / "resources"
DOWNLOADS = ROOT / "downloads"
DEFAULT_OUTPUT = ROOT / "output"

UCSC_EXE_BASE = "https://hgdownload.soe.ucsc.edu/admin/exe"
UCSC_CHAIN_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
)


def detect_ucsc_platform_dir() -> str:
    """Map the current OS/architecture to a UCSC exe subdirectory."""
    system = platform.system()
    machine = platform.machine().lower()

    if system == "Linux":
        if machine in ("x86_64", "amd64"):
            return "linux.x86_64"
        if machine in ("aarch64", "arm64"):
            return "linux.aarch64.v492"
        raise RuntimeError(f"No known UCSC liftOver build for Linux/{machine}")

    if system == "Darwin":
        if machine == "arm64":
            return "macOSX.arm64"
        if machine == "x86_64":
            return "macOSX.x86_64"
        raise RuntimeError(f"No known UCSC liftOver build for macOS/{machine}")

    raise RuntimeError(
        f"UCSC does not publish a liftOver binary for {system}/{machine}. "
        "Supported platforms: Linux (x86_64, aarch64), macOS (x86_64, arm64)."
    )


def download(url: str, dest: Path, executable: bool = False) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"    already present: {dest.relative_to(ROOT)}")
        return
    print(f"    downloading {url}")
    request = urllib.request.Request(url, headers={"User-Agent": "curl/8.0"})
    with urllib.request.urlopen(request) as response:
        dest.write_bytes(response.read())
    if executable:
        dest.chmod(dest.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)


def get_liftover_binary() -> Path:
    plat_dir = detect_ucsc_platform_dir()
    url = f"{UCSC_EXE_BASE}/{plat_dir}/liftOver"
    dest = DOWNLOADS / "liftOver"
    print(f"[1/4] Fetching liftOver binary for {platform.system()}/{platform.machine()} "
          f"(UCSC dir: {plat_dir})")
    download(url, dest, executable=True)

    # Smoke-test the binary so we fail fast with a clear message (e.g. if
    # macOS Gatekeeper blocks an unsigned downloaded binary).
    try:
        subprocess.run([str(dest)], capture_output=True, text=True, timeout=15)
    except PermissionError as exc:
        raise RuntimeError(
            f"Downloaded liftOver at {dest} is not runnable ({exc}). "
            "On macOS this is sometimes Gatekeeper quarantining the file; try:\n"
            f"    xattr -d com.apple.quarantine {dest}"
        ) from exc
    return dest


def get_chain_file() -> Path:
    dest = DOWNLOADS / "hg19ToHg38.over.chain.gz"
    print("[2/4] Fetching hg19 -> hg38 liftOver chain file")
    download(UCSC_CHAIN_URL, dest)
    return dest


def read_gwas(path: Path) -> dict:
    """Read the tab-separated GWAS file into {SNP: {CHR, BP, ...}}."""
    variants = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            snp = fields[idx["SNP"]]
            chrom = fields[idx["CHR"]]
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            variants[snp] = {
                "chr_hg19": chrom,
                "bp_hg19": int(fields[idx["BP"]]),
            }
    return variants


def gwas_to_bed(variants: dict, bed_path: Path) -> None:
    with open(bed_path, "w") as fh:
        for snp, info in variants.items():
            bp = info["bp_hg19"]
            # BED is 0-based half-open; GWAS BP convention is 1-based.
            fh.write(f"{info['chr_hg19']}\t{bp - 1}\t{bp}\t{snp}\n")


def run_liftover(liftover_bin: Path, chain_file: Path, bed_in: Path,
                  bed_out: Path, bed_unmapped: Path) -> None:
    cmd = [str(liftover_bin), str(bed_in), str(chain_file), str(bed_out), str(bed_unmapped)]
    print(f"[3/4] Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.stdout.strip():
        print("    " + result.stdout.strip().replace("\n", "\n    "))
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        raise RuntimeError("liftOver exited with a non-zero status")


def analyze(variants: dict, bed_out: Path, bed_unmapped: Path, results_path: Path):
    lifted = {}
    with open(bed_out) as fh:
        for line in fh:
            chrom, _start, end, name = line.rstrip("\n").split("\t")
            lifted[name] = (chrom, int(end))

    unmapped = set()
    with open(bed_unmapped) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            *_rest, name = line.rstrip("\n").split("\t")
            unmapped.add(name)

    rows = []
    for snp, info in variants.items():
        if snp in lifted:
            chr_hg38, bp_hg38 = lifted[snp]
            switched = chr_hg38 != info["chr_hg19"]
            status = "mapped"
        else:
            chr_hg38, bp_hg38 = "NA", "NA"
            switched = False
            status = "unmapped"
        rows.append({
            "SNP": snp,
            "CHR_hg19": info["chr_hg19"],
            "BP_hg19": info["bp_hg19"],
            "CHR_hg38": chr_hg38,
            "BP_hg38": bp_hg38,
            "CHROM_SWITCHED": switched,
            "STATUS": status,
        })

    results_path.parent.mkdir(parents=True, exist_ok=True)
    with open(results_path, "w") as fh:
        fh.write("SNP\tCHR_hg19\tBP_hg19\tCHR_hg38\tBP_hg38\tCHROM_SWITCHED\tSTATUS\n")
        for r in rows:
            fh.write(
                f"{r['SNP']}\t{r['CHR_hg19']}\t{r['BP_hg19']}\t{r['CHR_hg38']}\t"
                f"{r['BP_hg38']}\t{r['CHROM_SWITCHED']}\t{r['STATUS']}\n"
            )
    return rows


def print_summary(rows) -> None:
    total = len(rows)
    mapped = [r for r in rows if r["STATUS"] == "mapped"]
    unmapped = [r for r in rows if r["STATUS"] == "unmapped"]
    switched = [r for r in mapped if r["CHROM_SWITCHED"]]

    print("\n[4/4] Results")
    print(f"    total variants:            {total}")
    print(f"    successfully lifted:       {len(mapped)}")
    print(f"    unmapped (dropped):        {len(unmapped)}")
    print(f"    switched chromosome:       {len(switched)}")

    if switched:
        print("\n    Variants that changed chromosome (hg19 -> hg38):")
        print(f"    {'SNP':<14}{'hg19':<16}{'hg38':<16}")
        for r in switched:
            hg19 = f"{r['CHR_hg19']}:{r['BP_hg19']}"
            hg38 = f"{r['CHR_hg38']}:{r['BP_hg38']}"
            print(f"    {r['SNP']:<14}{hg19:<16}{hg38:<16}")
    else:
        print("\n    No chromosome switches observed in this run.")


def main():
    parser = argparse.ArgumentParser(
        description="Download UCSC liftOver and demonstrate chromosome-switching "
                     "on an example GWAS dataset (hg19 -> hg38)."
    )
    parser.add_argument(
        "--input", default=str(RESOURCES / "example_gwas_hg19.tsv"),
        help="Path to the input GWAS file (tab-separated, columns: SNP CHR BP ...)",
    )
    parser.add_argument(
        "--outdir", default=str(DEFAULT_OUTPUT),
        help="Directory to write intermediate BED files and the results table",
    )
    args = parser.parse_args()

    gwas_path = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    liftover_bin = get_liftover_binary()
    chain_file = get_chain_file()

    variants = read_gwas(gwas_path)
    bed_in = outdir / "input_hg19.bed"
    bed_out = outdir / "lifted_hg38.bed"
    bed_unmapped = outdir / "unmapped.bed"
    results_path = outdir / "results.tsv"

    gwas_to_bed(variants, bed_in)
    run_liftover(liftover_bin, chain_file, bed_in, bed_out, bed_unmapped)
    rows = analyze(variants, bed_out, bed_unmapped, results_path)
    print_summary(rows)
    print(f"\n    Full results written to: {results_path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
