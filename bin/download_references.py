#!/usr/bin/env python3
"""
Download reference data, models, and databases for lncrna-nf pipeline.

Usage:
    python download_references.py --target test              # Test data only (~15 MB)
    python download_references.py --target human             # Human GENCODE refs
    python download_references.py --target mouse             # Mouse GENCODE refs
    python download_references.py --target arabidopsis       # Arabidopsis TAIR10 refs
    python download_references.py --target pfam              # Pfam-A.hmm + hmmpress index
    python download_references.py --target cpat_models       # CPAT human/mouse/fly/zebrafish
    python download_references.py --target plant_models      # Plant-trained CPAT models
    python download_references.py --target all               # Everything

    # China mirror (jsDelivr CDN for GitHub raw, EBI HTTPS for Pfam):
    python download_references.py --target cpat_models --mirror cn

    # SOCKS5 proxy:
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


def _gh_raw(repo, ref, path, mirror=None):
    """Build a GitHub raw URL, optionally rewritten through a CDN mirror."""
    if mirror == "cn":
        return f"https://cdn.jsdelivr.net/gh/{repo}@{ref}/{path}"
    return f"https://raw.githubusercontent.com/{repo}/{ref}/{path}"


def build_resources(mirror=None):
    """Build the RESOURCES catalog. URLs depend on the mirror flag."""
    return {
        "test": {
            "description": "Test data (S. cerevisiae yeast, ~15 MB)",
            "track": "A+B",
            "required": False,
            "files": [
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/genome.fasta",
                 "dest": "test/reference/genome.fasta", "size": "234 KB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/genes_with_empty_tid.gtf.gz",
                 "dest": "test/reference/genes_with_empty_tid.gtf.gz", "size": "10 KB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference/transcriptome.fasta",
                 "dest": "test/reference/transcriptome.fasta", "size": "156 KB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz",
                 "dest": "test/fastq/SRR6357070_1.fastq.gz", "size": "2.2 MB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_2.fastq.gz",
                 "dest": "test/fastq/SRR6357070_2.fastq.gz", "size": "2.2 MB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357072_1.fastq.gz",
                 "dest": "test/fastq/SRR6357072_1.fastq.gz", "size": "2.1 MB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357072_2.fastq.gz",
                 "dest": "test/fastq/SRR6357072_2.fastq.gz", "size": "2.2 MB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357076_1.fastq.gz",
                 "dest": "test/fastq/SRR6357076_1.fastq.gz", "size": "2.3 MB"},
                {"url": "https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357076_2.fastq.gz",
                 "dest": "test/fastq/SRR6357076_2.fastq.gz", "size": "2.3 MB"},
            ],
        },
        "human": {
            "description": "Human GENCODE v47 reference (GRCh38, ~4 GB)",
            "track": "A",
            "required": True,
            "files": [
                {"url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/GRCh38.primary_assembly.genome.fa.gz",
                 "dest": "human/GRCh38.primary_assembly.genome.fa.gz",
                 "size": "~900 MB", "decompress": True},
                {"url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz",
                 "dest": "human/gencode.v47.annotation.gtf.gz",
                 "size": "~50 MB", "decompress": True},
            ],
        },
        "mouse": {
            "description": "Mouse GENCODE M36 reference (GRCm39, ~3 GB)",
            "track": "A",
            "required": True,
            "files": [
                {"url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz",
                 "dest": "mouse/GRCm39.primary_assembly.genome.fa.gz",
                 "size": "~700 MB", "decompress": True},
                {"url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz",
                 "dest": "mouse/gencode.vM36.annotation.gtf.gz",
                 "size": "~40 MB", "decompress": True},
            ],
        },
        "arabidopsis": {
            "description": "Arabidopsis thaliana TAIR10 reference (Ensembl Plants r59)",
            "track": "B",
            "required": False,
            "files": [
                {"url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz",
                 "dest": "arabidopsis/genome.fa.gz",
                 "size": "~35 MB", "decompress": True},
                {"url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.59.gtf.gz",
                 "dest": "arabidopsis/annotation.gtf.gz",
                 "size": "~10 MB", "decompress": True},
            ],
        },
        "sorghum": {
            "description": "Sorghum bicolor reference (Ensembl Plants r59)",
            "track": "B",
            "required": False,
            "files": [
                {"url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/fasta/sorghum_bicolor/dna/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna.toplevel.fa.gz",
                 "dest": "sorghum/genome.fa.gz",
                 "size": "~200 MB", "decompress": True},
                {"url": "https://ftp.ensemblgenomes.org/pub/plants/release-59/gtf/sorghum_bicolor/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.59.gtf.gz",
                 "dest": "sorghum/annotation.gtf.gz",
                 "size": "~20 MB", "decompress": True},
            ],
        },
        "pfam": {
            "description": "Pfam-A HMM database + hmmpress index (Track B protein domain filtering)",
            "track": "B",
            "required": False,
            "files": [
                {"url": "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz",
                 "dest": "pfam/Pfam-A.hmm.gz",
                 "size": "~1.5 GB", "decompress": True,
                 "post_cmd": "hmmpress -f {dest_dir}/Pfam-A.hmm"},
            ],
        },
        "cpat_models": {
            "description": "CPAT prebuilt models — human/mouse/fly/zebrafish (from liguowang/cpat)",
            "track": "B",
            "required": False,
            "files": [
                # Note CPAT's case mismatch: zebrafish/fly hexamer files are lowercase,
                # logitModel/cutoff files are TitleCase. Don't "fix" filenames.
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Human_Hexamer.tsv", mirror),
                 "dest": "cpat_models/Human_Hexamer.tsv", "size": "~70 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Human_logitModel.RData", mirror),
                 "dest": "cpat_models/Human_logitModel.RData", "size": "~15 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Human_cutoff.txt", mirror),
                 "dest": "cpat_models/Human_cutoff.txt", "size": "~10 B"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Mouse_Hexamer.tsv", mirror),
                 "dest": "cpat_models/Mouse_Hexamer.tsv", "size": "~70 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Mouse_logitModel.RData", mirror),
                 "dest": "cpat_models/Mouse_logitModel.RData", "size": "~15 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Mouse_cutoff.txt", mirror),
                 "dest": "cpat_models/Mouse_cutoff.txt", "size": "~10 B"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/fly_Hexamer.tsv", mirror),
                 "dest": "cpat_models/fly_Hexamer.tsv", "size": "~70 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Fly_logitModel.RData", mirror),
                 "dest": "cpat_models/Fly_logitModel.RData", "size": "~15 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/fly_cutoff.txt", mirror),
                 "dest": "cpat_models/fly_cutoff.txt", "size": "~10 B"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/zebrafish_Hexamer.tsv", mirror),
                 "dest": "cpat_models/zebrafish_Hexamer.tsv", "size": "~70 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/Zebrafish_logitModel.RData", mirror),
                 "dest": "cpat_models/Zebrafish_logitModel.RData", "size": "~15 KB"},
                {"url": _gh_raw("liguowang/cpat", "master", "prebuilt_models/zebrafish_cutoff.txt", mirror),
                 "dest": "cpat_models/zebrafish_cutoff.txt", "size": "~10 B"},
            ],
        },
        "plant_models": {
            "description": "Plant-trained CPAT model (xuechantian/Plant-LncRNA-pipline; pan-plant)",
            "track": "B",
            "required": False,
            "files": [
                {"url": _gh_raw("xuechantian/Plant-LncRNA-pipline", "master", "Model/Plant_Hexamer.tsv", mirror),
                 "dest": "cpat_models/Plant_Hexamer.tsv", "size": "~70 KB"},
                {"url": _gh_raw("xuechantian/Plant-LncRNA-pipline", "master", "Model/Plant.logit.RData", mirror),
                 "dest": "cpat_models/Plant_logitModel.RData", "size": "~15 KB"},
                # No bundled cutoff; voting_filter.py falls back to 0.5 when absent.
            ],
        },
    }


VALID_TARGETS_HINT = "test, human, mouse, arabidopsis, sorghum, pfam, cpat_models, plant_models, all"


def _make_ssl_context(insecure=False):
    if insecure:
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        return ctx
    return None


def _download_with_urllib(url, dest, insecure=False):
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
    try:
        subprocess.run(["curl", "--version"], capture_output=True)
        return True
    except FileNotFoundError:
        return False


def _ghproxy_fallback(url):
    """Wrap a github.com / raw.githubusercontent.com URL with mirror.ghproxy.com."""
    if "raw.githubusercontent.com" in url or "github.com" in url:
        return f"https://mirror.ghproxy.com/{url}"
    return None


def download_file(url, dest, proxy=None, insecure=False, mirror=None):
    """Download a file. On --mirror cn, retry via ghproxy if jsDelivr fails."""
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
        # ghproxy fallback for GitHub URLs when --mirror cn was requested
        if mirror == "cn":
            fb = _ghproxy_fallback(url.replace("https://cdn.jsdelivr.net/gh/", "https://raw.githubusercontent.com/")
                                   .replace("@master/", "/master/"))
            if fb:
                print(f"  Retrying via ghproxy: {fb}")
                if _has_curl():
                    ok = _download_with_curl(fb, dest, proxy, insecure)

    if not ok:
        dest.unlink(missing_ok=True)
        print("  Retrying with urllib ...")
        ok = _download_with_urllib(url, dest, insecure=True)

    if not ok:
        dest.unlink(missing_ok=True)
    return ok


def decompress_gz(filepath):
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


def download_target(target_name, resources, outdir, proxy=None, insecure=False, mirror=None):
    config = resources[target_name]
    print(f"\n{'='*60}")
    print(f"  {target_name.upper()}: {config['description']}")
    print(f"  Track: {config['track']} | Required: {'Yes' if config.get('required') else 'Optional'}")
    print(f"{'='*60}")

    success = True
    for f in config.get("files", []):
        dest = Path(outdir) / f["dest"]
        ok = download_file(f["url"], dest, proxy, insecure, mirror)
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


def list_targets(resources):
    print("\nAvailable download targets:\n")
    print(f"  {'Target':<15} {'Track':<6} {'Required':<10} Description")
    print(f"  {'-'*15} {'-'*6} {'-'*10} {'-'*55}")
    for name, config in resources.items():
        req = "Yes" if config.get("required") else "Optional"
        print(f"  {name:<15} {config['track']:<6} {req:<10} {config['description']}")
    print(f"\n  {'all':<15} {'A+B':<6} {'—':<10} Download everything above")
    print()
    print("Mirror options:")
    print("  --mirror cn        Use jsDelivr CDN for GitHub raw + ghproxy fallback")
    print()


def print_usage_after_download(targets, outdir):
    outdir = Path(outdir).resolve()
    print(f"\n{'='*60}")
    print("  Download complete. Usage examples:")
    print(f"{'='*60}\n")

    if "test" in targets or "all" in targets:
        print("  # Copy test data to pipeline tests/data/ directory:")
        print(f"  cp -r {outdir}/test/* <pipeline_dir>/tests/data/\n")

    if "human" in targets or "all" in targets:
        print("  # Track A (human known lncRNA):")
        print(f"  nextflow run main.nf --mode known \\")
        print(f"      --genome_fasta {outdir}/human/GRCh38.primary_assembly.genome.fa \\")
        print(f"      --gtf {outdir}/human/gencode.v47.annotation.gtf \\")
        print(f"      --gencode true --input samplesheet.csv \\")
        print(f"      -profile docker --outdir results\n")

    if "arabidopsis" in targets or "all" in targets:
        print("  # Track B (Arabidopsis novel lncRNA discovery):")
        print(f"  nextflow run main.nf --mode novel \\")
        print(f"      --genome_fasta {outdir}/arabidopsis/genome.fa \\")
        print(f"      --gtf {outdir}/arabidopsis/annotation.gtf \\")
        print(f"      --cpat_hexamer {outdir}/cpat_models/Plant_Hexamer.tsv \\")
        print(f"      --cpat_model {outdir}/cpat_models/Plant_logitModel.RData \\")
        print(f"      --pfam_db {outdir}/pfam/Pfam-A.hmm \\")
        print(f"      --input samplesheet.csv -profile docker --outdir results\n")

    if "pfam" in targets or "all" in targets:
        print(f"  # Add Pfam filtering to Track B:")
        print(f"  --pfam_db {outdir}/pfam/Pfam-A.hmm   # the .h3* index is auto-built\n")

    if "cpat_models" in targets or "plant_models" in targets or "all" in targets:
        print(f"  # CPAT model files (pick by species):")
        print(f"  --cpat_hexamer {outdir}/cpat_models/Human_Hexamer.tsv \\")
        print(f"  --cpat_model   {outdir}/cpat_models/Human_logitModel.RData \\")
        print(f"  --cpat_cutoff  {outdir}/cpat_models/Human_cutoff.txt\n")
        print(f"  # Available species: ls {outdir}/cpat_models/\n")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--target", required=False, default=None,
                        help=f"What to download. Valid: {VALID_TARGETS_HINT}")
    parser.add_argument("--list", action="store_true",
                        help="List available download targets")
    parser.add_argument("--outdir", default="./refs",
                        help="Output directory (default: ./refs)")
    parser.add_argument("--mirror", choices=["cn"], default=None,
                        help="Mirror profile: 'cn' uses jsDelivr CDN + ghproxy fallback "
                             "for GitHub-hosted files (CPAT/plant models). EBI Pfam/GENCODE "
                             "URLs already serve well from China via HTTPS.")
    parser.add_argument("--proxy", default=None,
                        help="Proxy URL (e.g., socks5h://127.0.0.1:1080)")
    parser.add_argument("--insecure", action="store_true",
                        help="Skip SSL certificate verification")
    args = parser.parse_args()

    resources = build_resources(mirror=args.mirror)
    valid_targets = list(resources.keys()) + ["all"]

    if args.list or args.target is None:
        list_targets(resources)
        return

    if args.target not in valid_targets:
        print(f"Error: unknown target '{args.target}'", file=sys.stderr)
        print(f"Valid targets: {', '.join(valid_targets)}", file=sys.stderr)
        sys.exit(1)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    targets = list(resources.keys()) if args.target == "all" else [args.target]

    all_ok = True
    for t in targets:
        ok = download_target(t, resources, outdir, args.proxy, args.insecure, args.mirror)
        if not ok:
            all_ok = False

    print_usage_after_download(targets, outdir)

    if not all_ok:
        print("\n[WARN] Some downloads failed. Re-run to retry.", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
