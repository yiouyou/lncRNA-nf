#!/usr/bin/env bash
set -euo pipefail

# lncrna-nf 环境自查脚本
# 在 WSL2/Linux 中运行: bash tests/check_setup.sh

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m'

pass=0
fail=0
warn=0

check_cmd() {
    local cmd=$1
    local label=${2:-$cmd}
    if command -v "$cmd" &>/dev/null; then
        local ver
        ver=$($cmd --version 2>&1 | head -1 || echo "unknown")
        echo -e "  ${GREEN}✓${NC} $label: $ver"
        ((pass++))
    else
        echo -e "  ${RED}✗${NC} $label: NOT FOUND"
        ((fail++))
    fi
}

check_optional() {
    local cmd=$1
    local label=${2:-$cmd}
    if command -v "$cmd" &>/dev/null; then
        echo -e "  ${GREEN}✓${NC} $label: found"
        ((pass++))
    else
        echo -e "  ${YELLOW}○${NC} $label: not found (optional)"
        ((warn++))
    fi
}

echo "============================================"
echo "  lncrna-nf Environment Check"
echo "============================================"
echo ""

# 1. 系统信息
echo "── System ──"
echo "  OS: $(uname -s -r)"
echo "  RAM: $(free -h 2>/dev/null | awk '/Mem:/{print $2}' || echo 'unknown')"
echo "  CPUs: $(nproc 2>/dev/null || echo 'unknown')"
echo "  Disk: $(df -h . 2>/dev/null | tail -1 | awk '{print $4 " free"}' || echo 'unknown')"
echo ""

# 2. 必须软件
echo "── Required Software ──"
check_cmd java "Java"
check_cmd nextflow "Nextflow"
echo ""

# 3. 容器化 (至少一个)
echo "── Container Runtime (need at least one) ──"
has_container=0
if command -v docker &>/dev/null; then
    echo -e "  ${GREEN}✓${NC} Docker: $(docker --version 2>&1 | head -1)"
    # 检查 Docker 是否可运行
    if docker info &>/dev/null; then
        echo -e "    ${GREEN}✓${NC} Docker daemon is running"
    else
        echo -e "    ${YELLOW}!${NC} Docker daemon not running (try: sudo systemctl start docker)"
    fi
    has_container=1
else
    echo -e "  ${YELLOW}○${NC} Docker: not found"
fi

if command -v singularity &>/dev/null; then
    echo -e "  ${GREEN}✓${NC} Singularity: $(singularity --version 2>&1)"
    has_container=1
else
    echo -e "  ${YELLOW}○${NC} Singularity: not found"
fi

if command -v conda &>/dev/null || command -v mamba &>/dev/null; then
    local conda_cmd=$(command -v mamba || command -v conda)
    echo -e "  ${GREEN}✓${NC} Conda/Mamba: $($conda_cmd --version 2>&1 | head -1)"
    has_container=1
else
    echo -e "  ${YELLOW}○${NC} Conda/Mamba: not found"
fi

if [ $has_container -eq 0 ]; then
    echo -e "  ${RED}✗${NC} No container runtime found! Install Docker, Singularity, or Conda."
    ((fail++))
else
    ((pass++))
fi
echo ""

# 4. 项目文件完整性
echo "── Pipeline Files ──"
SCRIPT_DIR="$(cd "$(dirname "$0")/.." && pwd)"

check_file() {
    local f=$1
    if [ -f "$SCRIPT_DIR/$f" ]; then
        echo -e "  ${GREEN}✓${NC} $f"
        ((pass++))
    else
        echo -e "  ${RED}✗${NC} $f MISSING"
        ((fail++))
    fi
}

check_file "main.nf"
check_file "nextflow.config"
check_file "workflows/known_lncrna.nf"
check_file "workflows/novel_lncrna.nf"
check_file "conf/base.config"
check_file "conf/modules.config"
check_file "conf/test_known.config"
check_file "conf/test_novel.config"
check_file "tests/test_samplesheet_known.csv"
check_file "tests/test_samplesheet_novel.csv"
echo ""

# 5. 脚本可执行权限
echo "── Script Permissions ──"
for script in "$SCRIPT_DIR"/bin/*; do
    if [ -x "$script" ]; then
        echo -e "  ${GREEN}✓${NC} $(basename $script): executable"
        ((pass++))
    else
        echo -e "  ${RED}✗${NC} $(basename $script): NOT executable → run: chmod +x bin/*"
        ((fail++))
    fi
done
echo ""

# 6. 网络连通性 (测试数据需要从 GitHub 下载)
echo "── Network ──"
if curl -s --head --connect-timeout 5 https://raw.githubusercontent.com >/dev/null 2>&1; then
    echo -e "  ${GREEN}✓${NC} GitHub raw.githubusercontent.com: reachable"
    ((pass++))
else
    echo -e "  ${RED}✗${NC} Cannot reach GitHub — test data download will fail"
    ((fail++))
fi
echo ""

# 7. WSL2 特殊检查
echo "── WSL2 Check ──"
if grep -qi microsoft /proc/version 2>/dev/null; then
    echo -e "  ${YELLOW}!${NC} Running in WSL2"
    # 检查是否在 Windows 盘上
    if [[ "$SCRIPT_DIR" == /mnt/* ]]; then
        echo -e "  ${RED}✗${NC} Pipeline is on Windows filesystem (/mnt/)!"
        echo -e "    Performance will be VERY SLOW. Copy to WSL2 native filesystem:"
        echo -e "    cp -r $SCRIPT_DIR ~/lncrna-nf"
        ((fail++))
    else
        echo -e "  ${GREEN}✓${NC} Pipeline is on WSL2 native filesystem"
        ((pass++))
    fi
    # 检查 .wslconfig
    if [ -f /mnt/c/Users/*/\.wslconfig 2>/dev/null ]; then
        echo -e "  ${GREEN}✓${NC} .wslconfig found"
    else
        echo -e "  ${YELLOW}!${NC} No .wslconfig found — WSL2 defaults to 50% RAM"
        echo -e "    Create C:\\Users\\Administrator\\.wslconfig with:"
        echo -e "    [wsl2]"
        echo -e "    memory=18GB"
        echo -e "    (Adjust based on total RAM. Test only needs ~4GB, human STAR needs 32GB+)"
        ((warn++))
    fi
else
    echo -e "  ${GREEN}✓${NC} Native Linux (not WSL2)"
fi
echo ""

# Summary
echo "============================================"
echo -e "  Results: ${GREEN}${pass} passed${NC}, ${RED}${fail} failed${NC}, ${YELLOW}${warn} warnings${NC}"
if [ $fail -gt 0 ]; then
    echo -e "  ${RED}FIX FAILURES BEFORE RUNNING PIPELINE${NC}"
    exit 1
else
    echo -e "  ${GREEN}Ready to test!${NC}"
    echo ""
    echo "  Next steps:"
    echo "    bash tests/run_test.sh known   # Test Track A"
    echo "    bash tests/run_test.sh novel   # Test Track B"
    exit 0
fi
