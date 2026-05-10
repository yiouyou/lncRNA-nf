#!/usr/bin/env bash
#
# Step4 smoke test: Track B (novel) with the FULL coding-potential pipeline.
# Specifically reproduces the failure seen in lncRNA流程测试结果报告_20260509:
#   skip_coding_potential = false  →  CPAT / CPC2 / FEELnc / PLEK / Pfam → voting
#
# This is the test that should pass after Commit 1 fixes.
#
# Usage:
#   bash tests/test_step4_full.sh [conda|docker|singularity]
#   PFAM_DB=/path/Pfam-A.hmm CPAT_HEXAMER=/path/Plant_Hexamer.tsv \
#   CPAT_MODEL=/path/Plant_logitModel.RData bash tests/test_step4_full.sh conda
#
set -euo pipefail

PROFILE=${1:-conda}
SCRIPT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUTDIR="$SCRIPT_DIR/test_results_step4"

echo "============================================"
echo "  Step4 Smoke Test (Track B, full coding-potential)"
echo "  Profile: $PROFILE"
echo "  Outdir:  $OUTDIR"
echo "============================================"

if ! command -v nextflow >/dev/null 2>&1; then
    echo "ERROR: nextflow not found." >&2
    exit 1
fi

chmod +x "$SCRIPT_DIR"/bin/* 2>/dev/null || true
rm -rf "$OUTDIR"

# Optional CPAT / Pfam paths via env vars (defaults: rely on test profile + skip_pfam flow)
EXTRA_ARGS=()
[ -n "${PFAM_DB:-}" ]      && EXTRA_ARGS+=(--pfam_db      "$PFAM_DB")
[ -n "${CPAT_HEXAMER:-}" ] && EXTRA_ARGS+=(--cpat_hexamer "$CPAT_HEXAMER")
[ -n "${CPAT_MODEL:-}" ]   && EXTRA_ARGS+=(--cpat_model   "$CPAT_MODEL")
[ -n "${CPAT_CUTOFF:-}" ]  && EXTRA_ARGS+=(--cpat_cutoff  "$CPAT_CUTOFF")

cd "$SCRIPT_DIR"

nextflow run main.nf \
    -profile "test_novel_local,${PROFILE}" \
    --outdir "$OUTDIR" \
    --skip_coding_potential false \
    "${EXTRA_ARGS[@]}" \
    -resume 2>&1 | tee "$OUTDIR.log"

EXIT=${PIPESTATUS[0]}

if [ $EXIT -ne 0 ]; then
    echo ""
    echo "  ✗ Step4 FAILED (exit $EXIT). See $OUTDIR.log and .nextflow.log"
    exit $EXIT
fi

# Assert key Step4 outputs exist
REQUIRED_FILES=(
    "$OUTDIR/coding_potential/voting/voting_results.tsv"
    "$OUTDIR/coding_potential/voting/voting_summary.tsv"
    "$OUTDIR/coding_potential/voting/confirmed_lncrna_ids.txt"
)
MISSING=0
for f in "${REQUIRED_FILES[@]}"; do
    if [ ! -f "$f" ]; then
        echo "  MISSING: $f"
        MISSING=$((MISSING + 1))
    fi
done

if [ $MISSING -gt 0 ]; then
    echo "  ✗ Step4 produced no voting outputs ($MISSING files missing)"
    exit 1
fi

echo ""
echo "  ✓ Step4 PASSED — all coding-potential outputs present"
echo "  Voting summary:"
cat "$OUTDIR/coding_potential/voting/voting_summary.tsv" || true
