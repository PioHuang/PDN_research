#!/bin/bash
# PDN 参数优化运行脚本

set -e

echo "=== PDN 参数优化工具 ==="
echo ""

# 检查是否在 conda 环境中
if [ -z "$CONDA_DEFAULT_ENV" ]; then
    echo "提示: 建议在 conda 环境中运行"
    echo "可以使用: conda activate base"
    echo ""
fi

# 检查依赖
echo "检查 Python 依赖..."
python3 -c "import numpy" 2>/dev/null || { echo "错误: numpy 未安装"; exit 1; }
python3 -c "import scipy" 2>/dev/null || { echo "警告: scipy 未安装，将使用 scipy 方法时需要"; }
python3 -c "import optuna" 2>/dev/null || { echo "警告: optuna 未安装，将使用 optuna 方法时需要"; }

# 设置路径
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TESTCASE="${1:-testcase1}"
GOLDEN="${BASE_DIR}/benchmarks/${TESTCASE}/golden/ibmpg1.solution"
METHOD="${2:-optuna}"
TRIALS="${3:-10}"
OUTPUT="${4:-${BASE_DIR}/benchmarks/${TESTCASE}/best_params.json}"
SAVE_DIR="${5:-}"

# 检查文件
if [ ! -f "$GOLDEN" ]; then
    echo "错误: Golden 文件不存在: $GOLDEN"
    exit 1
fi

if [ ! -f "${BASE_DIR}/build/pdn_load_example" ]; then
    echo "错误: pdn_load_example 不存在，请先构建项目:"
    echo "  cd ${BASE_DIR}"
    echo "  cmake -S . -B build"
    echo "  cmake --build build"
    exit 1
fi

# 如果 optuna 不可用，改用 scipy
if [ "$METHOD" = "optuna" ]; then
    python3 -c "import optuna" 2>/dev/null || {
        echo "警告: optuna 不可用，改用 scipy 方法"
        METHOD="scipy"
    }
fi

echo "运行参数:"
echo "  测试用例: $TESTCASE"
echo "  Golden 文件: $GOLDEN"
echo "  优化方法: $METHOD"
echo "  试验次数: $TRIALS"
echo "  输出文件: $OUTPUT"
if [ -n "$SAVE_DIR" ]; then
    echo "  保存最佳参数到: $SAVE_DIR"
fi
echo ""

# 运行优化
python3 "${BASE_DIR}/tools/optimize_pdn_params.py" \
    --testcase "$TESTCASE" \
    --golden "$GOLDEN" \
    --method "$METHOD" \
    --n-trials "$TRIALS" \
    --loss-type mse \
    --loss-mode binned_v \
    --output "$OUTPUT" \
    ${SAVE_DIR:+--save-best-dir "$SAVE_DIR"}

echo ""
echo "优化完成！结果保存在: $OUTPUT"
