# PDN 参数优化工具使用说明

## 概述

`optimize_pdn_params.py` 是一个自动化工具，用于调整 PDN 分析中的输入参数，使输出结果与 golden solution 尽可能接近。

## 功能特点

- 支持多种可调参数：
  - `PDN_padR`: Pad 电阻
  - `vdd`: 供电电压
  - `layer0_resistivity`, `layer1_resistivity`: 金属层电阻率
  - `ptrace_scale`: 功耗缩放因子
  - `PDN_grid_intv`: Grid 间隔（整数参数）

- 支持多种优化算法：
  - **Optuna** (推荐): 贝叶斯优化，适合高维参数空间
  - **scipy.optimize**: 传统优化方法（L-BFGS-B, Nelder-Mead 等）
  - **differential_evolution**: 差分进化算法，全局优化

- 支持多种损失函数：
  - `mse`: 均方误差（Mean Squared Error）
  - `mae`: 平均绝对误差（Mean Absolute Error）
  - `rmse`: 均方根误差（Root Mean Squared Error）
  - `max_error`: 最大误差

## 安装依赖

```bash
# 安装 Python 依赖
pip install numpy scipy optuna matplotlib
```

## 使用方法

### 基本用法

```bash
cd PDN_Sensitivity_Analysis

# 使用 Optuna 优化（推荐）
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 100 \
  --loss-type mse \
  --output best_params.json
```

### 参数说明

- `--testcase`: 测试用例目录名称（如 `testcase1`）
- `--golden`: Golden solution 文件路径
- `--build-dir`: 构建目录（默认: `build`）
- `--method`: 优化方法 (`optuna`, `scipy`, `differential_evolution`)
- `--n-trials`: 优化试验次数（默认: 50）
- `--loss-type`: 损失函数类型 (`mse`, `mae`, `rmse`, `max_error`)
- `--loss-mode`: 损失计算方式
  - `auto`: 先尝试节点名直接匹配，不匹配时自动改用 binning
  - `node`: 仅用节点名匹配（需要 golden 节点名与输出一致）
  - `binned_v`: 将 golden 坐标电压 bin 到 grid 后对 VDD/GND 比较（推荐 ibmpg*.solution）
  - `binned_ir`: bin 后比较 IR drop（用当前 vdd 计算）
- `--save-best-dir`: 保存最佳参数对应的输入文件与输出结果目录
- `--output`: 输出最佳参数到 JSON 文件

### 示例

#### 1. 快速测试（少量试验）

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 20 \
  --loss-mode binned_v \
  --output quick_test.json
```

#### 2. 完整优化（更多试验）

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 200 \
  --loss-type rmse \
  --output full_optimization.json
```

#### 3. 使用 scipy 优化

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method scipy \
  --n-trials 50 \
  --output scipy_result.json
```

## 自定义参数边界

如果需要调整可调参数及其边界，可以编辑 `optimize_pdn_params.py` 中的 `param_bounds` 字典：

```python
param_bounds = {
    "PDN_padR": (0.01, 1.0),  # Pad 电阻 (Ohm)
    "vdd": (1.5, 2.0),  # 供电电压 (V)
    "layer0_resistivity": (1e-8, 5e-8),  # Layer 0 金属电阻率
    "layer1_resistivity": (1e-8, 5e-8),  # Layer 1 金属电阻率
    "ptrace_scale": (0.5, 2.0),  # 功耗缩放因子
    "PDN_grid_intv": (1, 5),  # Grid 间隔（整数）
}
```

## 输出格式

优化完成后，如果指定了 `--output`，会生成一个 JSON 文件：

```json
{
  "best_params": {
    "PDN_padR": 0.25,
    "vdd": 1.8,
    "layer0_resistivity": 1.68e-8,
    "ptrace_scale": 1.0
  },
  "best_loss": 0.000123,
  "loss_type": "mse"
}
```

## 工作流程

1. **加载 Golden**: 解析 golden solution 文件，提取节点电压
2. **参数初始化**: 根据边界设置初始参数
3. **迭代优化**:
   - 根据当前参数更新输入文件（pdn.config, mlcf, ptrace）
   - 运行 PDN 分析
   - 解析输出节点电压
   - 计算与 golden 的损失
   - 根据优化算法更新参数
4. **输出结果**: 保存最佳参数和损失值

## 注意事项

1. **确保项目已构建**: 运行前需要先构建项目：
   ```bash
   cmake -S . -B build
   cmake --build build
   ```

2. **Golden 文件格式**: Golden 文件应为 `node_name voltage` 格式，例如：
   ```
   n2_8116_1098  2.48775e-01
   n0_19554_12297  2.09290e-01
   ```

3. **节点名称匹配**: 输出节点名称格式为 `n{layer}_{col}_{row}`，需要与 golden 中的格式一致。
   - 若 golden 是 `ibmpg*.solution` 这种坐标节点格式，建议使用 `--loss-mode binned_v`（或默认 `auto`）。

4. **计算时间**: 每次迭代都需要运行完整的 PDN 分析，可能需要较长时间。建议先用少量试验测试。

5. **参数边界**: 设置合理的参数边界很重要，避免优化到不合理的参数值。

## 故障排除

### 问题：找不到 pdn_load_example

**解决**: 确保项目已构建：
```bash
cd PDN_Sensitivity_Analysis
cmake -S . -B build
cmake --build build
```

### 问题：节点名称不匹配

**解决**: 检查 golden 文件和输出文件的节点命名格式是否一致。可能需要调整 `parse_output_nodes_csv` 函数中的节点名称构建逻辑。

### 问题：优化结果不理想

**解决**: 
- 增加试验次数 (`--n-trials`)
- 尝试不同的优化方法
- 调整参数边界
- 检查 golden 文件是否完整

## 扩展功能

### 添加新的可调参数

1. 在 `param_bounds` 中添加参数及其边界
2. 在 `objective` 方法中添加参数更新逻辑
3. 根据需要修改 `update_pdn_config`、`update_mlcf` 等函数

### 自定义损失函数

在 `compute_loss` 函数中添加新的损失函数类型，例如加权 MSE：

```python
elif loss_type == "weighted_mse":
    weights = np.array([...])  # 根据节点重要性设置权重
    return np.mean(weights * errors ** 2)
```

## 参考

- [Optuna 文档](https://optuna.org/)
- [scipy.optimize 文档](https://docs.scipy.org/doc/scipy/reference/optimize.html)
