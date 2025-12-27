# 如何运行优化脚本

## 快速开始

### 方法 1: 使用 Optuna（推荐，需要先安装）

```bash
cd PDN_Sensitivity_Analysis

# 安装依赖（如果还没安装）
pip install numpy scipy optuna matplotlib

# 运行优化（快速测试，10 次试验）
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 10 \
  --loss-type mse \
  --loss-mode binned_v \
  --save-best-dir benchmarks/testcase1/best_artifacts \
  --output benchmarks/testcase1/best_params.json
```

### 方法 2: 使用 scipy（如果 optuna 安装有问题）

```bash
cd PDN_Sensitivity_Analysis

# 运行优化（使用 scipy 方法）
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method scipy \
  --n-trials 20 \
  --loss-type mse \
  --output benchmarks/testcase1/best_params.json
```

### 方法 3: 使用 conda 环境（推荐用于管理依赖）

```bash
# 创建 conda 环境（如果还没有）
conda create -n pdn_opt python=3.10
conda activate pdn_opt

# 安装依赖
conda install numpy scipy matplotlib
pip install optuna

# 运行优化
cd PDN_Sensitivity_Analysis
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 10 \
  --output benchmarks/testcase1/best_params.json
```

## 完整命令说明

```bash
python3 tools/optimize_pdn_params.py \
  --testcase <测试用例名称> \
  --golden <golden文件路径> \
  --method <优化方法> \
  --n-trials <试验次数> \
  --loss-type <损失函数类型> \
  --output <输出文件路径>
```

### 参数详解

- `--testcase`: 测试用例目录名称（如 `testcase1`）
- `--golden`: Golden solution 文件路径（如 `benchmarks/testcase1/golden/ibmpg1.solution`）
- `--method`: 优化方法
  - `optuna`: 贝叶斯优化（推荐，但需要安装 optuna）
  - `scipy`: 传统优化方法（需要 scipy）
  - `differential_evolution`: 全局优化（需要 scipy）
- `--n-trials`: 优化试验次数
  - 快速测试: 10-20 次
  - 正常优化: 50-100 次
  - 完整优化: 200+ 次
- `--loss-type`: 损失函数类型
  - `mse`: 均方误差（推荐）
  - `mae`: 平均绝对误差
  - `rmse`: 均方根误差
  - `max_error`: 最大误差
- `--loss-mode`: 损失计算方式
  - `auto`: 先尝试节点名匹配，不匹配时自动 bin
  - `node`: 仅节点名匹配
  - `binned_v`: bin 后比较 VDD/GND（ibmpg*.solution 推荐）
  - `binned_ir`: bin 后比较 IR drop
- `--save-best-dir`: 保存最佳参数对应的输入文件与输出结果目录
- `--output`: 结果保存路径（可选）
  - 如果指定，结果会保存到 JSON 文件
  - 如果不指定，结果只打印在终端

## 运行示例

### 示例 1: 快速测试（10 次试验）

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 10 \
  --output benchmarks/testcase1/quick_test.json
```

### 示例 2: 正常优化（50 次试验）

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 50 \
  --loss-type rmse \
  --output benchmarks/testcase1/best_params.json
```

### 示例 3: 使用 scipy 方法

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method scipy \
  --n-trials 30 \
  --output benchmarks/testcase1/scipy_result.json
```

## 查看结果

优化完成后，结果会保存在指定的 JSON 文件中：

```bash
# 查看结果
cat benchmarks/testcase1/best_params.json

# 或格式化输出
python3 -m json.tool benchmarks/testcase1/best_params.json
```

## 常见问题解决

### 问题 1: ModuleNotFoundError: No module named 'optuna'

**解决方案 A**: 安装 optuna
```bash
pip install optuna
```

**解决方案 B**: 使用 scipy 方法（不需要 optuna）
```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method scipy \
  --n-trials 20 \
  --output benchmarks/testcase1/best_params.json
```

### 问题 2: ModuleNotFoundError: No module named 'scipy'

**解决**: 安装 scipy
```bash
pip install scipy
```

### 问题 3: 系统 Python 不允许安装包

**解决**: 使用 conda 环境或虚拟环境
```bash
# 使用 conda
conda create -n pdn_opt python=3.10
conda activate pdn_opt
pip install numpy scipy optuna matplotlib

# 或使用 venv
python3 -m venv venv
source venv/bin/activate  # macOS/Linux
pip install numpy scipy optuna matplotlib
```

## 运行时间估算

- **10 次试验**: 约 10-20 分钟
- **20 次试验**: 约 20-40 分钟
- **50 次试验**: 约 1-2 小时
- **100 次试验**: 约 2-4 小时

**建议**: 先用少量试验（10-20 次）测试，确认一切正常后再增加试验次数。
