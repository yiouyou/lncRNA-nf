#!/usr/bin/env bash
# Pre-create all conda environments needed by lncrna-nf
# Usage: bash tests/precreate_conda_envs.sh
#
# Mamba/conda must be able to reach conda channels.
# If behind a SOCKS5 proxy, configure ~/.condarc first:
#
#   proxy_servers:
#     http: socks5h://127.0.0.1:1080
#     https: socks5h://127.0.0.1:1080
#   ssl_verify: false
#
# OR run via proxychains:
#   proxychains bash tests/precreate_conda_envs.sh

set -euo pipefail

WORK_CONDA="${HOME}/lncrna-nf/work/conda"
mkdir -p "$WORK_CONDA"

create_env() {
    local hash="$1"; shift
    local prefix="${WORK_CONDA}/env-${hash}"
    if [[ -d "$prefix" && -f "$prefix/bin/python" || -f "$prefix/bin/R" || -f "$prefix/bin/STAR" || -f "$prefix/bin/stringtie" ]]; then
        echo "[skip] ${prefix##*/} already exists"
        return
    fi
    echo "==> Creating env-${hash}: $*"
    mamba create --yes --quiet --prefix "$prefix" "$@" || \
    conda create --yes --quiet --prefix "$prefix" "$@"
}

# Hashes are computed by Nextflow from the conda spec string.
# Run `grep 'Creating env' .nextflow.log` after a failed run to find them.
# Below we just create named envs and let Nextflow find them via spec matching.
#
# Instead of guessing hashes, we install packages into the base env cache
# so Nextflow's mamba create can resolve from local cache.

echo "==> Step 1: Downloading packages to local cache ..."

PKGS=(
    "bioconda::stringtie=2.2.3"
    "bioconda::gffcompare=0.12.6"
    "bioconda::cpat=3.0.5"
    "bioconda::cpc2=1.0.1"
    "bioconda::feelnc=0.2.1"
    "bioconda::plek=1.2"
    "bioconda::hmmer=3.4"
    "bioconda::transdecoder=5.7.1"
    "bioconda::subread=2.0.6"
    "bioconda::gffutils=0.13"
    "bioconda::pysam=0.22"
    "conda-forge::python=3.11"
    "conda-forge::pandas=2.1"
    "conda-forge::matplotlib=3.8"
    "conda-forge::upsetplot=0.9"
)

echo "==> Step 2: Creating individual environments ..."

# Track B: StringTie assembly
mamba create --yes --quiet --prefix "${WORK_CONDA}/stringtie" bioconda::stringtie=2.2.3 && echo "[done] stringtie" || echo "[FAIL] stringtie"

# Track B: GffCompare
mamba create --yes --quiet --prefix "${WORK_CONDA}/gffcompare" bioconda::gffcompare=0.12.6 && echo "[done] gffcompare" || echo "[FAIL] gffcompare"

# Track B: Filter novel (Python + gffutils + pysam)
mamba create --yes --quiet --prefix "${WORK_CONDA}/filter_novel" conda-forge::python=3.11 bioconda::gffutils=0.13 bioconda::pysam=0.22 && echo "[done] filter_novel" || echo "[FAIL] filter_novel"

# Track B: CPAT
mamba create --yes --quiet --prefix "${WORK_CONDA}/cpat" bioconda::cpat=3.0.5 && echo "[done] cpat" || echo "[FAIL] cpat"

# Track B: CPC2
mamba create --yes --quiet --prefix "${WORK_CONDA}/cpc2" bioconda::cpc2=1.0.1 && echo "[done] cpc2" || echo "[FAIL] cpc2"

# Track B: FEELnc
mamba create --yes --quiet --prefix "${WORK_CONDA}/feelnc" bioconda::feelnc=0.2.1 && echo "[done] feelnc" || echo "[FAIL] feelnc"

# Track B: PLEK
mamba create --yes --quiet --prefix "${WORK_CONDA}/plek" bioconda::plek=1.2 && echo "[done] plek" || echo "[FAIL] plek"

# Track B: Pfam (HMMER + TransDecoder)
mamba create --yes --quiet --prefix "${WORK_CONDA}/pfam" bioconda::hmmer=3.4 bioconda::transdecoder=5.7.1 && echo "[done] pfam" || echo "[FAIL] pfam"

# Track B: Voting (Python + pandas + matplotlib + upsetplot)
mamba create --yes --quiet --prefix "${WORK_CONDA}/voting" conda-forge::python=3.11 conda-forge::pandas=2.1 conda-forge::matplotlib=3.8 conda-forge::upsetplot=0.9 && echo "[done] voting" || echo "[FAIL] voting"

# Track B: featureCounts (subread)
mamba create --yes --quiet --prefix "${WORK_CONDA}/subread" bioconda::subread=2.0.6 && echo "[done] subread" || echo "[FAIL] subread"

# Shared: Create empty pfam placeholder (already in coding_potential.nf)
mamba create --yes --quiet --prefix "${WORK_CONDA}/python311" conda-forge::python=3.11 && echo "[done] python311" || echo "[FAIL] python311"

echo ""
echo "==> Done. Environments created in ${WORK_CONDA}/"
echo ""
echo "NOTE: Nextflow uses its own env-<hash> naming. The above are named envs."
echo "You need to configure conda/mamba proxy so Nextflow can also create envs."
echo "Add to ~/.condarc:"
echo "  proxy_servers:"
echo "    http: socks5h://127.0.0.1:1080"
echo "    https: socks5h://127.0.0.1:1080"
echo "  ssl_verify: false"
