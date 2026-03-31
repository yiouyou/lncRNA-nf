#!/usr/bin/env bash
# Download test data for lncrna-nf pipeline (offline-friendly)
# Usage: bash tests/download_test_data.sh [--proxy socks5h://host:port]
#
# If your server uses a SOCKS5 proxy, pass it via --proxy:
#   bash tests/download_test_data.sh --proxy socks5h://127.0.0.1:1080
#
# The script uses curl with --proxy and --insecure so that SOCKS5 proxies
# and self-signed corporate SSL certs both work.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${SCRIPT_DIR}/data"
PROXY=""

# Parse args
while [[ $# -gt 0 ]]; do
    case "$1" in
        --proxy) PROXY="$2"; shift 2 ;;
        *) echo "Unknown arg: $1"; exit 1 ;;
    esac
done

CURL_OPTS="--silent --show-error --location --retry 3 --retry-delay 5"
if [[ -n "$PROXY" ]]; then
    CURL_OPTS="${CURL_OPTS} --proxy ${PROXY}"
fi
# Accept self-signed / corporate SSL intercepts
CURL_OPTS="${CURL_OPTS} --insecure"

mkdir -p "${DATA_DIR}/reference" "${DATA_DIR}/fastq"

BASE_REF="https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a/reference"
BASE_FQ="https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004"

download() {
    local url="$1"
    local dest="$2"
    if [[ -f "$dest" ]]; then
        echo "  [skip] $(basename "$dest") already exists"
        return
    fi
    echo "  Downloading $(basename "$dest") ..."
    curl ${CURL_OPTS} -o "$dest" "$url"
}

echo "==> Downloading reference files ..."
download "${BASE_REF}/genome.fasta"              "${DATA_DIR}/reference/genome.fasta"
download "${BASE_REF}/genes_with_empty_tid.gtf.gz" "${DATA_DIR}/reference/genes_with_empty_tid.gtf.gz"
download "${BASE_REF}/transcriptome.fasta"       "${DATA_DIR}/reference/transcriptome.fasta"

echo "==> Downloading FASTQ files ..."
for sample in SRR6357070 SRR6357072 SRR6357076; do
    download "${BASE_FQ}/${sample}_1.fastq.gz" "${DATA_DIR}/fastq/${sample}_1.fastq.gz"
    download "${BASE_FQ}/${sample}_2.fastq.gz" "${DATA_DIR}/fastq/${sample}_2.fastq.gz"
done

echo ""
echo "==> All files downloaded to: ${DATA_DIR}"
echo ""
echo "Now run the pipeline with local data:"
echo "  nextflow run main.nf -profile test_known_local,conda --outdir test_results_known"
echo "  nextflow run main.nf -profile test_novel_local,conda --outdir test_results_novel"
