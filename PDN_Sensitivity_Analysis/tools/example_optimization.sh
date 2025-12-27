#!/bin/bash
# PDN 参数优化示例脚本

set -e

# 设置路径
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TESTCASE="testcase1"
GOLDEN="${BASE_DIR}/benchmarks/${TESTCASE}/golden/ibmpg1.solution"
SAVE_DIR="${BASE_DIR}/benchmarks/${TESTCASE}/best_artifacts"

# 检查文件是否存在
if [ ! -f "$GOLDEN" ]; then
    echo "Error: Golden file not found: $GOLDEN"
    exit 1
fi

# 检查构建目录
if [ ! -f "${BASE_DIR}/build/pdn_load_example" ]; then
    echo "Error: pdn_load_example not found. Please build the project first:"
    echo "  cd ${BASE_DIR}"
    echo "  cmake -S . -B build"
    echo "  cmake --build build"
    exit 1
fi

echo "=== PDN 参数优化示例 ==="
echo "Testcase: $TESTCASE"
echo "Golden: $GOLDEN"
echo ""

# 运行优化（快速测试，少量试验）
echo "Running optimization with Optuna (20 trials)..."
python3 "${BASE_DIR}/tools/optimize_pdn_params.py" \
    --testcase "$TESTCASE" \
    --golden "$GOLDEN" \
    --method optuna \
    --n-trials 20 \
    --loss-type mse \
    --loss-mode binned_v \
    --output "${BASE_DIR}/benchmarks/${TESTCASE}/best_params.json" \
    --save-best-dir "$SAVE_DIR"

echo ""
echo "Optimization complete! Results saved to:"
echo "  ${BASE_DIR}/benchmarks/${TESTCASE}/best_params.json"
