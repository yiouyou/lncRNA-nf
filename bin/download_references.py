#!/usr/bin/env python3
"""
Download reference data, models, and databases for lncrna-nf pipeline.

Usage:
    python download_references.py --target test              # Test data only (~15 MB)
    python download_references.py --target human             # Human GENCODE refs
    python download_references.py --target mouse             # Mouse GENCODE refs
    python download_references.py --target pfam              # Pfam-A.hmm database
    python download_references.py --target cpat_models       # CPAT species models
    python download_references.py --target all               # Everything

    # With SOCKS5 proxy:
    python download_references.py --target test --proxy socks5h://127.0.0.1:1080

    # Custom output directory:
    python download_references.py --target human --outdir /data/refs
"""

import argparse
import gzip
import os
import shutil
import ssl
import subprocess
import sys
import urllib.request
from pathlib import Path


RESOURCES = {
    "test": {
        "description": "Test data (S. cerevisiae yeast, ~15 MB)",
        "track": "A+B",
        "required": False,
        "files": [
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/genome.fasta",
                "dest": "test/reference/genome.fasta",
                "size": "234 KB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/genes_with_empty_tid.gtf.gz",
                "dest": "test/reference/genes_with_empty_tid.gtf.gz",
                "size": "10 KB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/transcriptome.fasta",
                "dest": "test/reference/transcriptome.fasta",
                "size": "156 KB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz",
                "dest": "test/fastq/SRR6357070_1.fastq.gz",
                "size": "2.2 MB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_2.fastq.gz",
                "dest": "test/fastq/SRR6357070_2.fastq.gz",
                "size": "2.2 MB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357072_1.fastq.gz",
                "dest": "test/fastq/SRR6357072_1.fastq.gz",
                "size": "2.1 MB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357072_2.fastq.gz",
                "dest": "test/fastq/SRR6357072_2.fastq.gz",
                "size": "2.2 MB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357076_1.fastq.gz",
                "dest": "test/fastq/SRR6357076_1.fastq.gz",
                "size": "2.3 MB",
            },
            {
                "url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357076_2.fastq.gz",
                "dest": "test/fastq/SRR6357076_2.fastq.gz",
                "size": "2.3 MB",
            },
        ],
    },
    "human": {
        "description": "Human GENCODE v47 reference (GRCh38, ~4 GB)",
        "track": "A",
        "required": True,
        "files": [
            {
                "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/GRCh38.primary_assembly.genome.fa.gz",
                "dest": "human/GRCh38.primary_assembly.genome.fa.gz",
                "size": "~900 MB",
                "decompress": True,
            },
            {
                "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz",
                "dest": "human/gencode.v47.annotation.gtf.gz",
                "size": "~50 MB",
                "decompress": True,
            },
        ],
    },
    "mouse": {
        "description": "Mouse GENCODE M36 reference (GRCm39, ~3 GB)",
        "track": "A",
        "required": True,
        "files": [
            {
                "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz",
                "dest": "mouse/GRCm39.primary_assembly.genome.fa.gz",
                "size": "~700 MB",
                "decompress": True,
            },
            {
                "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz",
                "dest": "mouse/gencode.vM36.annotation.gtf.gz",
                "size": "~40 MB",
                "decompress": True,
            },
        ],
    },
    "sorghum": {
        "description": "Sorghum bicolor reference (Ensembl Plants r59, example non-model organism)",
        "track": "B",
        "required": False,
        "files": [
            {
                "url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/fasta/sorghum_bicolor/dna/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna.toplevel.fa.gz",
                "dest": "sorghum/genome.fa.gz",
                "size": "~200 MB",
                "decompress": True,
            },
            {
                "url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/gtf/sorghum_bicolor/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.59.gtf.gz",
                "dest": "sorghum/annotation.gtf.gz",
                "size": "~20 MB",
                "decompress": True,
            },
        ],
    },
    "pfam": {
        "description": "Pfam-A HMM database (optional, for Track B protein domain filtering)",
        "track": "B",
        "required": False,
        "files": [
            {
                "url": "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz",
                "dest": "pfam/Pfam-A.hmm.gz",
                "size": "~60 MB",
                "decompress": True,
                "post_cmd": "hmmpress {dest_dir}/Pfam-A.hmm",
            },
        ],
    },
    "cpat_models": {
        "description": "CPAT + LncFinder species-specific models from LncRAnalyzer",
        "track": "B",
        "required": False,
        "git_clone": {
            "url": "https://gitlab.com/nikhilshinde0909/LncRAnalyzer.git",
            "dest": "lncranalyzer_tmp",
            "copy_rules": [
                {
                    "src_glob": "Models/CPAT/*",
                    "dest_dir": "models/cpat/",
                },
                {
                    "src_glob": "Models/LncFinder/*",
                    "dest_dir": "models/lncfinder/",
                },
            ],
        },
    },
}

VALID_TARGETS = list(RESOURCES.keys()) + ["all"]


def _make_ssl_context(insecure=False):
    """Create SSL context, optionally skipping verification."""
    if insecure:
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        return ctx
    return None


def _download_with_urllib(url, dest, insecure=False):
    """Download using Python urllib (no proxy support for SOCKS5)."""
    ctx = _make_ssl_context(insecure)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "lncrna-nf/1.0"})
        with urllib.request.urlopen(req, context=ctx, timeout=120) as resp:
            with open(dest, "wb") as f:
                shutil.copyfileobj(resp, f)
        return True
    except Exception as e:
        print(f"  [FAIL] urllib: {e}", file=sys.stderr)
        return False


def _download_with_curl(url, dest, proxy=None, insecure=False):
    """Download using curl (supports SOCKS5 proxy)."""
    cmd = ["curl", "--silent", "--show-error", "--location",
           "--retry", "3", "--retry-delay", "5",
           "-o", str(dest)]
    if proxy:
        cmd += ["--proxy", proxy]
    if insecure:
        cmd += ["--insecure"]
    cmd.append(url)

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  [FAIL] curl: {result.stderr.strip()}", file=sys.stderr)
        return False
    return True


def _has_curl():
    """Check if curl is available."""
    try:
        subprocess.run(["curl", "--version"], capture_output=True)
        return True
    except FileNotFoundError:
        return False


def download_file(url, dest, proxy=None, insecure=False):
    """Download a file, using curl (if proxy needed) or urllib."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [skip] {dest.name} already exists")
        return True

    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"  Downloading {dest.name} ...")

    ok = False

    if _has_curl():
        ok = _download_with_curl(url, dest, proxy, insecure)

    if not ok:
        dest.unlink(missing_ok=True)
        print("  Retrying with urllib ...")
        ok = _download_with_urllib(url, dest, insecure=True)

    if not ok:
        dest.unlink(missing_ok=True)
    return ok


def decompress_gz(filepath):
    """Decompress a .gz file using Python gzip module (cross-platform)."""
    filepath = Path(filepath)
    if not filepath.name.endswith(".gz"):
        return
    decompressed = filepath.with_suffix("")
    if decompressed.exists() and decompressed.stat().st_size > 0:
        print(f"  [skip] {decompressed.name} already decompressed")
        return

    print(f"  Decompressing {filepath.name} ...")
    try:
        with gzip.open(filepath, "rb") as f_in:
            with open(decompressed, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
    except Exception as e:
        print(f"  [FAIL] decompress: {e}", file=sys.stderr)
        decompressed.unlink(missing_ok=True)


def git_clone_and_copy(config, outdir, proxy=None, insecure=False):
    """Clone a git repo and copy specified files."""
    clone_dest = Path(outdir) / config["dest"]

    if not clone_dest.exists():
        print(f"  Cloning {config['url']} ...")
        cmd = ["git", "clone", "--depth", "1", config["url"], str(clone_dest)]
        env = os.environ.copy()
        if proxy:
            env["ALL_PROXY"] = proxy
        if insecure:
            env["GIT_SSL_NO_VERIFY"] = "1"

        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if result.returncode != 0:
            print(f"  [FAIL] git clone: {result.stderr.strip()}", file=sys.stderr)
            return False

    import glob as globmod
    for rule in config.get("copy_rules", []):
        dest_dir = Path(outdir) / rule["dest_dir"]
        dest_dir.mkdir(parents=True, exist_ok=True)
        src_pattern = str(clone_dest / rule["src_glob"])
        matched = globmod.glob(src_pattern)
        if not matched:
            print(f"  [WARN] No files matched: {rule['src_glob']}")
            continue
        for src in matched:
            src_path = Path(src)
            dest_path = dest_dir / src_path.name
            if not dest_path.exists():
                import shutil
                shutil.copy2(src, dest_path)
                print(f"  Copied {src_path.name} -> {dest_dir}")
            else:
                print(f"  [skip] {dest_path.name} already exists")

    return True


def download_target(target_name, outdir, proxy=None, insecure=False):
    """Download all files for a given target."""
    config = RESOURCES[target_name]
    print(f"\n{'='*60}")
    print(f"  {target_name.upper()}: {config['description']}")
    print(f"  Track: {config['track']} | Required: {'Yes' if config.get('required') else 'Optional'}")
    print(f"{'='*60}")

    success = True

    if "git_clone" in config:
        ok = git_clone_and_copy(config["git_clone"], outdir, proxy, insecure)
        if not ok:
            success = False
    else:
        for f in config.get("files", []):
            dest = Path(outdir) / f["dest"]
            ok = download_file(f["url"], dest, proxy, insecure)
            if ok and f.get("decompress"):
                decompress_gz(dest)
            if ok and f.get("post_cmd"):
                cmd = f["post_cmd"].format(dest_dir=dest.parent)
                print(f"  Running: {cmd}")
                result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
                if result.returncode != 0:
                    print(f"  [WARN] Post-processing failed: {result.stderr.strip()}")
            if not ok:
                success = False

    return success


def list_targets():
    """Print all available download targets."""
    print("\nAvailable download targets:\n")
    print(f"  {'Target':<15} {'Track':<6} {'Required':<10} Description")
    print(f"  {'-'*15} {'-'*6} {'-'*10} {'-'*45}")
    for name, config in RESOURCES.items():
        req = "Yes" if config.get("required") else "Optional"
        print(f"  {name:<15} {config['track']:<6} {req:<10} {config['description']}")
    print(f"\n  {'all':<15} {'A+B':<6} {'—':<10} Download everything above")
    print()


def print_usage_after_download(targets, outdir):
    """Print nextflow commands using downloaded data."""
    outdir = Path(outdir).resolve()
    print(f"\n{'='*60}")
    print("  Download complete. Usage examples:")
    print(f"{'='*60}\n")

    if "test" in targets or "all" in targets:
        print("  # Copy test data to pipeline tests/data/ directory:")
        print(f"  cp -r {outdir}/test/* <pipeline_dir>/tests/data/\n")

    if "human" in targets or "all" in targets:
        genome = outdir / "human" / "GRCh38.primary_assembly.genome.fa"
        gtf = outdir / "human" / "gencode.v47.annotation.gtf"
        print("  # Track A (human known lncRNA):")
        print(f"  nextflow run main.nf --mode known \\")
        print(f"      --genome_fasta {genome} \\")
        print(f"      --gtf {gtf} \\")
        print(f"      --gencode true \\")
        print(f"      --input samplesheet.csv \\")
        print(f"      -profile docker --outdir results\n")

    if "mouse" in targets or "all" in targets:
        genome = outdir / "mouse" / "GRCm39.primary_assembly.genome.fa"
        gtf = outdir / "mouse" / "gencode.vM36.annotation.gtf"
        print("  # Track A (mouse known lncRNA):")
        print(f"  nextflow run main.nf --mode known \\")
        print(f"      --genome_fasta {genome} \\")
        print(f"      --gtf {gtf} \\")
        print(f"      --gencode true \\")
        print(f"      --input samplesheet.csv \\")
        print(f"      -profile docker --outdir results\n")

    if "pfam" in targets or "all" in targets:
        pfam = outdir / "pfam" / "Pfam-A.hmm"
        print(f"  # Add Pfam filtering to Track B:")
        print(f"  --pfam_db {pfam}\n")

    if "cpat_models" in targets or "all" in targets:
        print(f"  # Add species-specific CPAT models to Track B (example: human):")
        print(f"  --cpat_hexamer {outdir}/models/cpat/Homo_sapiens_hexamer.TSV \\")
        print(f"  --cpat_model {outdir}/models/cpat/Homo_sapiens.logit.RData\n")
        print(f"  # Available species: ls {outdir}/models/cpat/\n")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--target", required=False, default=None,
                        help=f"What to download: {', '.join(VALID_TARGETS)}")
    parser.add_argument("--list", action="store_true",
                        help="List available download targets")
    parser.add_argument("--outdir", default="./refs",
                        help="Output directory (default: ./refs)")
    parser.add_argument("--proxy", default=None,
                        help="Proxy URL (e.g., socks5h://127.0.0.1:1080)")
    parser.add_argument("--insecure", action="store_true",
                        help="Skip SSL certificate verification")
    args = parser.parse_args()

    if args.list or args.target is None:
        list_targets()
        return

    if args.target not in VALID_TARGETS:
        print(f"Error: unknown target '{args.target}'", file=sys.stderr)
        print(f"Valid targets: {', '.join(VALID_TARGETS)}", file=sys.stderr)
        sys.exit(1)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if args.target == "all":
        targets = list(RESOURCES.keys())
    else:
        targets = [args.target]

    all_ok = True
    for t in targets:
        ok = download_target(t, outdir, args.proxy, args.insecure)
        if not ok:
            all_ok = False

    print_usage_after_download(targets, outdir)

    if not all_ok:
        print("\n[WARN] Some downloads failed. Re-run to retry.", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
