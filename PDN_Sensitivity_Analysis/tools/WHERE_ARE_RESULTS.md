# 优化结果保存位置说明

## 结果保存位置

调整完的参数数值会保存在以下位置：

### 1. JSON 文件（如果指定了 `--output` 参数）

**默认位置**（根据示例脚本）：
```
benchmarks/testcase1/best_params.json
```

**JSON 文件格式**：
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

### 2. 终端输出

优化过程中和完成后，结果也会打印在终端：
```
最佳参数:
  PDN_padR: 0.25
  vdd: 1.8
  layer0_resistivity: 1.68e-8
  ptrace_scale: 1.0

最佳损失 (mse): 1.23e-04

结果已保存到: benchmarks/testcase1/best_params.json
```

## 如何指定输出位置

### 方法 1: 使用命令行参数

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 50 \
  --save-best-dir benchmarks/testcase1/best_artifacts \
  --output benchmarks/testcase1/my_best_params.json  # 指定输出路径
```

### 方法 2: 修改示例脚本

编辑 `tools/example_optimization.sh`，修改 `--output` 参数：

```bash
--output "${BASE_DIR}/benchmarks/${TESTCASE}/my_custom_name.json"
```

### 方法 3: 不保存文件（仅终端输出）

如果不指定 `--output` 参数，结果只会打印在终端，不会保存到文件：

```bash
python3 tools/optimize_pdn_params.py \
  --testcase testcase1 \
  --golden benchmarks/testcase1/golden/ibmpg1.solution \
  --method optuna \
  --n-trials 50
  # 注意：没有 --output 参数
```

## 查看已保存的结果

### 查看 JSON 文件内容

```bash
# 使用 cat
cat benchmarks/testcase1/best_params.json

# 使用 Python 格式化输出
python3 -m json.tool benchmarks/testcase1/best_params.json
```

### 在 Python 中读取结果

```python
import json

with open('benchmarks/testcase1/best_params.json', 'r') as f:
    result = json.load(f)

print("最佳参数:")
for param, value in result['best_params'].items():
    print(f"  {param}: {value}")

print(f"\n最佳损失 ({result['loss_type']}): {result['best_loss']}")
```

## 应用优化后的参数

优化完成后，你可以手动将这些参数应用到配置文件中，或使用 `--save-best-dir` 自动保存已套用的输入文件与输出结果：

```
benchmarks/testcase1/best_artifacts/
  pdn.config
  gen.mlcf
  gen.ptrace
  gen.flp
  gen.padloc
  out/...
  best_params.json
```

若不使用 `--save-best-dir`，则需手动更新：

1. **更新 pdn.config**：
   ```bash
   # 使用脚本中的 update_pdn_config 函数，或手动编辑
   # 例如：-PDN_padR      0.25
   ```

2. **更新 gen.mlcf**：
   ```bash
   # 更新金属层电阻率
   # 例如：layer0_resistivity = 1.68e-8
   ```

3. **更新 gen.ptrace**：
   ```bash
   # 应用 ptrace_scale 缩放因子
   ```

## 注意事项

- 如果运行多次优化，新的结果会**覆盖**之前的 JSON 文件（如果使用相同的输出路径）
- 建议为每次优化使用不同的文件名，例如：
  - `best_params_trial1.json`
  - `best_params_trial2.json`
  - `best_params_final.json`
