#!/usr/bin/env bash
set -euo pipefail

# lncrna-nf 端到端测试脚本
# Usage: bash tests/run_test.sh [known|novel|both] [docker|conda|singularity]

MODE=${1:-both}
PROFILE=${2:-conda}
SCRIPT_DIR="$(cd "$(dirname "$0")/.." && pwd)"

echo "============================================"
echo "  lncrna-nf End-to-End Test"
echo "  Mode:    $MODE"
echo "  Profile: $PROFILE"
echo "  Dir:     $SCRIPT_DIR"
echo "============================================"
echo ""

# Ensure bin scripts are executable
chmod +x "$SCRIPT_DIR"/bin/* 2>/dev/null || true

# Check nextflow
if ! command -v nextflow &>/dev/null; then
    echo "ERROR: nextflow not found. Install with: curl -s https://get.nextflow.io | bash"
    exit 1
fi

run_test() {
    local test_mode=$1
    local test_profile="test_${test_mode},${PROFILE}"
    local outdir="$SCRIPT_DIR/test_results_${test_mode}"

    echo ""
    echo "──────────────────────────────────────────"
    echo "  Running Track ${test_mode^^}"
    echo "  Profile: $test_profile"
    echo "  Output:  $outdir"
    echo "──────────────────────────────────────────"
    echo ""

    # Clean previous results
    rm -rf "$outdir" 2>/dev/null || true

    cd "$SCRIPT_DIR"

    nextflow run main.nf \
        -profile "$test_profile" \
        --outdir "$outdir" \
        -resume \
        -with-report "$outdir/pipeline_info/execution_report.html" \
        -with-timeline "$outdir/pipeline_info/execution_timeline.html" \
        -with-trace "$outdir/pipeline_info/execution_trace.txt" \
        2>&1 | tee "$outdir.log"

    local exit_code=${PIPESTATUS[0]}

    echo ""
    if [ $exit_code -eq 0 ]; then
        echo "  ✓ Track ${test_mode^^} PASSED"
        echo ""
        echo "  Output files:"
        find "$outdir" -type f -name "*.tsv" -o -name "*.pdf" -o -name "*.html" 2>/dev/null | head -20
    else
        echo "  ✗ Track ${test_mode^^} FAILED (exit code: $exit_code)"
        echo ""
        echo "  Check logs:"
        echo "    $outdir.log"
        echo "    .nextflow.log"
        echo ""
        echo "  Common fixes:"
        echo "    - Memory: --max_memory 4.GB"
        echo "    - Permissions: chmod +x bin/*"
        echo "    - Network: check GitHub access"
        echo "    - Conda: conda clean --all && retry"
    fi

    return $exit_code
}

total_pass=0
total_fail=0

if [ "$MODE" = "known" ] || [ "$MODE" = "both" ]; then
    if run_test known; then
        ((total_pass++))
    else
        ((total_fail++))
    fi
fi

if [ "$MODE" = "novel" ] || [ "$MODE" = "both" ]; then
    if run_test novel; then
        ((total_pass++))
    else
        ((total_fail++))
    fi
fi

echo ""
echo "============================================"
echo "  Test Summary: $total_pass passed, $total_fail failed"
echo "============================================"

if [ $total_fail -gt 0 ]; then
    exit 1
fi
