#!/usr/bin/env python3
"""
PDN 参数优化工具

通过调整输入参数（pdn.config, mlcf, ptrace 等），使输出结果与 golden 文件尽可能接近。
使用优化算法（如 scipy.optimize 或 optuna）来找到最佳参数组合。
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Any
import numpy as np

try:
    from scipy.optimize import minimize, differential_evolution
    SCIPY_AVAILABLE = True
except ImportError:
    SCIPY_AVAILABLE = False
    print("Warning: scipy not available. Install with: pip install scipy")

try:
    import optuna
    OPTUNA_AVAILABLE = True
except ImportError:
    OPTUNA_AVAILABLE = False
    print("Warning: optuna not available. Install with: pip install optuna")


NODE_RE = re.compile(r"^n(?P<net>\d+)_(?P<x>\d+)_(?P<y>\d+)$")


def parse_golden_solution(golden_path: Path) -> Dict[str, float]:
    """
    解析 golden solution 文件，返回 node_name -> voltage 的映射。
    
    Args:
        golden_path: golden solution 文件路径
        
    Returns:
        Dict[node_name, voltage]
    """
    golden = {}
    with golden_path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            node_name = parts[0].strip()
            try:
                voltage = float(parts[1])
                golden[node_name] = voltage
            except ValueError:
                continue
    return golden


def parse_golden_points(golden_path: Path) -> Dict[int, List[Tuple[int, int, float]]]:
    """
    解析 golden solution，返回 net -> [(x, y, voltage), ...]。
    """
    nets: Dict[int, List[Tuple[int, int, float]]] = {}
    with golden_path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            node_name = parts[0].strip()
            try:
                voltage = float(parts[1])
            except ValueError:
                continue
            m = NODE_RE.match(node_name)
            if not m:
                continue
            net = int(m.group("net"))
            x = int(m.group("x"))
            y = int(m.group("y"))
            nets.setdefault(net, []).append((x, y, voltage))
    return nets


def parse_output_nodes_csv(nodes_csv_path: Path) -> Dict[str, float]:
    """
    从 pdn_with_loads_branches_nodes.csv 解析节点电压。
    
    格式: layer,row,col,pgNet,nodeId,voltage,currentLoad,isPad
    
    返回: Dict["n{net}_{col}_{row}", voltage]
    注意: 
    - CSV 中的 row 已经是 VoltSpot 格式（bottom-origin）
    - golden 格式: n{net}_{x}_{y}，其中 net 对应不同的 rail
    - 需要将 pgNet (VDD/GND) 映射到 net 编号
    - 通常: n0/n2 = GND, n1/n3 = VDD (根据 layer)
    """
    nodes = {}
    with nodes_csv_path.open("r") as f:
        next(f)  # 跳过 header
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 6:
                continue
            try:
                layer = int(parts[0])
                row = int(parts[1])  # 已经是 VoltSpot 格式
                col = int(parts[2])
                pg_net = parts[3].strip()
                voltage = float(parts[5])
                
                # 将 pgNet 和 layer 映射到 net 编号
                # 通常规则: layer 0 -> net 0/1, layer 1 -> net 2/3
                # GND -> 偶数 net, VDD -> 奇数 net
                if pg_net == "GND":
                    net = layer * 2
                elif pg_net == "VDD":
                    net = layer * 2 + 1
                else:
                    continue
                
                # 构建 node 名称: n{net}_{col}_{row}
                # 注意：golden 使用 x,y，对应 col,row
                node_name = f"n{net}_{col}_{row}"
                nodes[node_name] = voltage
            except (ValueError, IndexError):
                continue
    return nodes


def parse_output_nodes_grid(nodes_csv_path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    从 pdn_with_loads_branches_nodes.csv 解析 VDD/GND grid 电压数组。

    返回:
        (vdd_grid, gnd_grid), shape = (rows, cols), 缺失处为 NaN
    """
    entries = []
    max_row = -1
    max_col = -1
    with nodes_csv_path.open("r") as f:
        next(f)  # header
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 6:
                continue
            try:
                row = int(parts[1])
                col = int(parts[2])
                pg_net = parts[3].strip()
                voltage = float(parts[5])
            except (ValueError, IndexError):
                continue
            entries.append((row, col, pg_net, voltage))
            if row > max_row:
                max_row = row
            if col > max_col:
                max_col = col

    if max_row < 0 or max_col < 0:
        return np.empty((0, 0)), np.empty((0, 0))

    rows = max_row + 1
    cols = max_col + 1
    vdd = np.full((rows, cols), np.nan, dtype=float)
    gnd = np.full((rows, cols), np.nan, dtype=float)

    for row, col, pg_net, voltage in entries:
        if pg_net == "VDD":
            vdd[row, col] = voltage
        elif pg_net == "GND":
            gnd[row, col] = voltage

    return vdd, gnd


def parse_flp_chip_size(flp_path: Path) -> Tuple[float, float]:
    """
    从 FLP 文件计算 chip 宽/高（m）。
    """
    max_x = 0.0
    max_y = 0.0
    with flp_path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            try:
                width = float(parts[1])
                height = float(parts[2])
                left = float(parts[3])
                bottom = float(parts[4])
            except ValueError:
                continue
            max_x = max(max_x, left + width)
            max_y = max(max_y, bottom + height)
    return max_x, max_y


def bin_golden_to_grid(
    nets: Dict[int, List[Tuple[int, int, float]]],
    rows: int,
    cols: int,
    chip_width_m: Optional[float] = None,
    chip_height_m: Optional[float] = None
) -> Tuple[np.ndarray, np.ndarray]:
    """
    将 golden 的坐标电压 bin 到指定 grid 大小，输出 (vdd_grid, gnd_grid)。
    """
    vdd_pts: List[Tuple[int, int, float]] = []
    gnd_pts: List[Tuple[int, int, float]] = []
    for net_id, pts in nets.items():
        if net_id % 2 == 1:
            vdd_pts.extend(pts)
        else:
            gnd_pts.extend(pts)

    if not vdd_pts or not gnd_pts:
        return np.empty((0, 0)), np.empty((0, 0))

    all_pts = vdd_pts + gnd_pts
    xs_all = np.array([p[0] for p in all_pts], dtype=float)
    ys_all = np.array([p[1] for p in all_pts], dtype=float)
    x_min, x_max = float(xs_all.min()), float(xs_all.max())
    y_min, y_max = float(ys_all.min()), float(ys_all.max())

    def _map_points(pts: List[Tuple[int, int, float]]):
        xs = np.array([p[0] for p in pts], dtype=float)
        ys = np.array([p[1] for p in pts], dtype=float)
        vs = np.array([p[2] for p in pts], dtype=float)
        if chip_width_m and chip_height_m and x_max > x_min and y_max > y_min:
            xs = (xs - x_min) * (chip_width_m / (x_max - x_min))
            ys = (ys - y_min) * (chip_height_m / (y_max - y_min))
            x_range = (0.0, chip_width_m)
            y_range = (0.0, chip_height_m)
        else:
            x_range = (x_min, x_max)
            y_range = (y_min, y_max)
        return xs, ys, vs, x_range, y_range

    def _bin_points(xs: np.ndarray, ys: np.ndarray, vs: np.ndarray,
                    x_range: Tuple[float, float], y_range: Tuple[float, float]) -> np.ndarray:
        sum_grid, _, _ = np.histogram2d(
            xs, ys, bins=[cols, rows], range=[x_range, y_range], weights=vs
        )
        cnt_grid, _, _ = np.histogram2d(
            xs, ys, bins=[cols, rows], range=[x_range, y_range]
        )
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.divide(sum_grid, cnt_grid, out=np.full_like(sum_grid, np.nan), where=cnt_grid > 0)
        return mean.T  # (rows, cols)

    xs, ys, vs, x_range, y_range = _map_points(vdd_pts)
    vdd_grid = _bin_points(xs, ys, vs, x_range, y_range)

    xs, ys, vs, x_range, y_range = _map_points(gnd_pts)
    gnd_grid = _bin_points(xs, ys, vs, x_range, y_range)

    return vdd_grid, gnd_grid


def compute_loss_from_errors(errors: np.ndarray, loss_type: str) -> float:
    if errors.size == 0:
        return float("inf")
    if loss_type == "mse":
        return float(np.mean(errors ** 2))
    if loss_type == "mae":
        return float(np.mean(errors))
    if loss_type == "rmse":
        return float(np.sqrt(np.mean(errors ** 2)))
    if loss_type == "max_error":
        return float(np.max(errors))
    raise ValueError(f"Unknown loss type: {loss_type}")


def compute_loss_binned(
    golden_vdd: np.ndarray,
    golden_gnd: np.ndarray,
    output_vdd: np.ndarray,
    output_gnd: np.ndarray,
    loss_type: str = "mse"
) -> Tuple[float, int]:
    """
    计算 binned grid 的损失（VDD + GND）。
    """
    errors_list = []
    for g, o in ((golden_vdd, output_vdd), (golden_gnd, output_gnd)):
        if g.size == 0 or o.size == 0:
            continue
        mask = np.isfinite(g) & np.isfinite(o)
        if np.any(mask):
            errors_list.append(np.abs(g[mask] - o[mask]))

    if not errors_list:
        return float("inf"), 0

    errors = np.concatenate(errors_list)
    loss = compute_loss_from_errors(errors, loss_type)
    return loss, int(errors.size)


def compute_loss_grid(
    golden_grid: np.ndarray,
    output_grid: np.ndarray,
    loss_type: str = "mse"
) -> Tuple[float, int]:
    """
    计算单张 grid 的损失。
    """
    if golden_grid.size == 0 or output_grid.size == 0:
        return float("inf"), 0
    mask = np.isfinite(golden_grid) & np.isfinite(output_grid)
    if not np.any(mask):
        return float("inf"), 0
    errors = np.abs(golden_grid[mask] - output_grid[mask])
    loss = compute_loss_from_errors(errors, loss_type)
    return loss, int(errors.size)


def normalize_params(params: Dict[str, Any]) -> Dict[str, Any]:
    """
    将 numpy 标量转换为 Python 基础类型，便于 JSON 序列化。
    """
    out: Dict[str, Any] = {}
    for key, value in params.items():
        if isinstance(value, np.generic):
            out[key] = value.item()
        else:
            out[key] = value
    return out


def update_pdn_config(config_path: Path, params: Dict[str, Any], output_path: Path):
    """
    更新 pdn.config 文件中的参数。
    
    Args:
        config_path: 原始配置文件路径
        params: 要更新的参数字典，例如 {"PDN_padR": 0.25, "vdd": 1.8}
        output_path: 输出文件路径
    """
    with config_path.open("r") as f:
        content = f.read()
    
    # 更新每个参数
    for key, value in params.items():
        # 匹配格式: -PDN_padR      0.25 或 -vdd                   1.8
        pattern = rf"(-{re.escape(key)}\s+)([\d.eE+-]+)"
        replacement = rf"\g<1>{value}"
        content = re.sub(pattern, replacement, content)
    
    with output_path.open("w") as f:
        f.write(content)


def update_mlcf(mlcf_path: Path, params: Dict[str, Any], output_path: Path):
    """
    更新 mlcf 文件中的参数。
    
    Args:
        mlcf_path: 原始 mlcf 文件路径
        params: 要更新的参数字典，例如 {"layer0_resistivity": 1.68e-8}
        output_path: 输出文件路径
    """
    with mlcf_path.open("r") as f:
        lines = f.readlines()
    
    # mlcf 格式：
    # <Layer Number>
    # <metal pitch>
    # <metal width>
    # <metal thickness>
    # <metal Resistivity>
    # <Direction>
    
    output_lines = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("#") or not line:
            output_lines.append(lines[i])
            i += 1
            continue
        
        # 尝试解析 layer number
        try:
            layer = int(line)
            output_lines.append(lines[i])
            i += 1
            
            # 读取该层的参数
            if i < len(lines):
                pitch_line = lines[i].strip()
                if not pitch_line.startswith("#"):
                    output_lines.append(lines[i])
                    i += 1
            
            if i < len(lines):
                width_line = lines[i].strip()
                if not width_line.startswith("#"):
                    output_lines.append(lines[i])
                    i += 1
            
            if i < len(lines):
                thickness_line = lines[i].strip()
                if not thickness_line.startswith("#"):
                    output_lines.append(lines[i])
                    i += 1
            
            if i < len(lines):
                resistivity_line = lines[i].strip()
                if not resistivity_line.startswith("#"):
                    # 检查是否需要更新这个层的 resistivity
                    param_key = f"layer{layer}_resistivity"
                    if param_key in params:
                        output_lines.append(f"{params[param_key]}\n")
                    else:
                        output_lines.append(lines[i])
                    i += 1
            
            if i < len(lines):
                direction_line = lines[i].strip()
                if not direction_line.startswith("#"):
                    output_lines.append(lines[i])
                    i += 1
        except ValueError:
            output_lines.append(lines[i])
            i += 1
    
    with output_path.open("w") as f:
        f.writelines(output_lines)


def scale_ptrace(ptrace_path: Path, scale_factor: float, output_path: Path):
    """
    缩放 ptrace 文件中的功耗值。
    
    Args:
        ptrace_path: 原始 ptrace 文件路径
        scale_factor: 缩放因子
        output_path: 输出文件路径
    """
    with ptrace_path.open("r") as f:
        lines = f.readlines()
    
    output_lines = []
    for line in lines:
        if line.strip().startswith("#") or not line.strip():
            output_lines.append(line)
            continue
        
        # 分割功耗值
        parts = line.strip().split()
        scaled_parts = []
        for part in parts:
            try:
                value = float(part)
                scaled_parts.append(str(value * scale_factor))
            except ValueError:
                scaled_parts.append(part)
        output_lines.append("\t".join(scaled_parts) + "\n")
    
    with output_path.open("w") as f:
        f.writelines(output_lines)


def run_pdn_analysis(
    testcase_dir: Path,
    build_dir: Path,
    flp: str,
    config: str,
    ptrace: str,
    padloc: str,
    mlcf: str,
    outdir: str,
    vdd: float = 1.8,
    gnd: float = 0.0
) -> bool:
    """
    运行 PDN 分析。
    
    Returns:
        True if successful, False otherwise
    """
    exe_path = build_dir / "pdn_load_example"
    if not exe_path.exists():
        print(f"Error: {exe_path} not found. Please build the project first.")
        return False
    
    cmd = [
        str(exe_path),
        "--flp", str(testcase_dir / flp),
        "--config", str(testcase_dir / config),
        "--ptrace", str(testcase_dir / ptrace),
        "--padloc", str(testcase_dir / padloc),
        "--mlcf", str(testcase_dir / mlcf),
        "--outdir", str(testcase_dir / outdir),
        "--vdd", str(vdd),
        "--gnd", str(gnd)
    ]
    
    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=300  # 5 分钟超时
        )
        if result.returncode != 0:
            print(f"Error running PDN analysis:")
            print(result.stderr)
            return False
        return True
    except subprocess.TimeoutExpired:
        print("Error: PDN analysis timed out")
        return False
    except Exception as e:
        print(f"Error running PDN analysis: {e}")
        return False


def compute_loss(
    golden: Dict[str, float],
    output: Dict[str, float],
    loss_type: str = "mse",
    verbose: bool = False
) -> Tuple[float, int]:
    """
    计算与 golden 的差距（损失函数）。
    
    Args:
        golden: golden 节点电压字典
        output: 输出节点电压字典
        loss_type: 损失函数类型 ("mse", "mae", "rmse", "max_error")
        verbose: 是否输出详细信息
        
    Returns:
        (损失值, 匹配的节点数量)
    """
    # 找到共同的节点
    common_nodes = set(golden.keys()) & set(output.keys())
    if not common_nodes:
        if verbose:
            print(f"Warning: No common nodes found. Golden: {len(golden)}, Output: {len(output)}")
        return float('inf'), 0
    
    errors = []
    for node in common_nodes:
        error = abs(golden[node] - output[node])
        errors.append(error)
    
    if not errors:
        return float('inf'), 0
    
    errors = np.array(errors, dtype=float)
    loss = compute_loss_from_errors(errors, loss_type)
    
    if verbose:
        print(f"Matched {len(common_nodes)}/{len(golden)} nodes, "
              f"mean error: {np.mean(errors):.6e}, "
              f"max error: {np.max(errors):.6e}")
    
    return loss, len(common_nodes)


class PDNOptimizer:
    """PDN 参数优化器"""
    
    def __init__(
        self,
        testcase_dir: Path,
        build_dir: Path,
        golden_path: Path,
        param_bounds: Dict[str, Tuple[float, float]],
        loss_type: str = "mse",
        loss_mode: str = "auto"
    ):
        self.testcase_dir = testcase_dir
        self.build_dir = build_dir
        self.golden_path = golden_path
        self.param_bounds = param_bounds
        self.loss_type = loss_type
        self.loss_mode = loss_mode
        
        # 加载 golden
        self.golden = parse_golden_solution(golden_path)
        self.golden_points = parse_golden_points(golden_path)
        print(f"Loaded {len(self.golden)} nodes from golden file")
        
        # 显示 golden 中的 net 分布
        net_counts = {}
        for node_name in self.golden.keys():
            m = NODE_RE.match(node_name)
            if m:
                net = int(m.group("net"))
                net_counts[net] = net_counts.get(net, 0) + 1
        print(f"Golden net distribution: {net_counts}")
        if self.golden_points:
            print(f"Golden nets parsed for binning: {sorted(self.golden_points.keys())}")
        
        # 参数名称列表（按顺序）
        self.param_names = list(param_bounds.keys())
        
        # 工作目录
        self.work_dir = None

        # chip size (for golden coord mapping)
        self.chip_width_m = None
        self.chip_height_m = None
        flp_path = self.testcase_dir / "gen.flp"
        if flp_path.exists():
            try:
                self.chip_width_m, self.chip_height_m = parse_flp_chip_size(flp_path)
            except Exception as e:
                print(f"Warning: failed to parse FLP chip size: {e}")

    def _prepare_inputs_in_dir(self, params: Dict[str, Any], target_dir: Path):
        target_dir.mkdir(parents=True, exist_ok=True)

        # 复制必要文件
        shutil.copy(self.testcase_dir / "gen.flp", target_dir / "gen.flp")
        shutil.copy(self.testcase_dir / "gen.padloc", target_dir / "gen.padloc")

        # 更新配置文件
        config_updates = {}
        if "PDN_padR" in params:
            config_updates["PDN_padR"] = params["PDN_padR"]
        if "vdd" in params:
            config_updates["vdd"] = params["vdd"]
        if "PDN_grid_intv" in params:
            config_updates["PDN_grid_intv"] = int(params["PDN_grid_intv"])

        update_pdn_config(self.testcase_dir / "pdn.config", config_updates, target_dir / "pdn.config")

        # 更新 mlcf
        mlcf_updates = {}
        if "layer0_resistivity" in params:
            mlcf_updates["layer0_resistivity"] = params["layer0_resistivity"]
        if "layer1_resistivity" in params:
            mlcf_updates["layer1_resistivity"] = params["layer1_resistivity"]

        if mlcf_updates:
            update_mlcf(self.testcase_dir / "gen.mlcf", mlcf_updates, target_dir / "gen.mlcf")
        else:
            shutil.copy(self.testcase_dir / "gen.mlcf", target_dir / "gen.mlcf")

        # 缩放 ptrace
        ptrace_scale = params.get("ptrace_scale", 1.0)
        scale_ptrace(self.testcase_dir / "gen.ptrace", ptrace_scale, target_dir / "gen.ptrace")

    def save_best_artifacts(self, params: Dict[str, Any], save_dir: Path, best_loss: Optional[float] = None):
        """
        将最佳参数对应的输入文件与输出结果保存到指定目录。
        """
        save_dir = Path(save_dir)
        clean_params = normalize_params(params)
        self._prepare_inputs_in_dir(clean_params, save_dir)

        vdd = clean_params.get("vdd", 1.8)
        success = run_pdn_analysis(
            save_dir,
            self.build_dir,
            "gen.flp",
            "pdn.config",
            "gen.ptrace",
            "gen.padloc",
            "gen.mlcf",
            "out",
            vdd=vdd
        )
        if not success:
            print(f"Warning: failed to run PDN analysis for save-best at: {save_dir}")

        meta = {
            "best_params": clean_params,
            "best_loss": best_loss,
            "loss_type": self.loss_type,
            "loss_mode": self.loss_mode
        }
        with (save_dir / "best_params.json").open("w") as f:
            json.dump(meta, f, indent=2)
    
    def objective(self, params: np.ndarray) -> float:
        """
        目标函数：给定参数，运行 PDN 分析并计算损失。
        
        Args:
            params: 参数数组，按 param_names 的顺序
            
        Returns:
            损失值
        """
        # 创建临时工作目录
        if self.work_dir is None:
            self.work_dir = Path(tempfile.mkdtemp(prefix="pdn_opt_"))
        
        # 将参数数组转换为字典
        param_dict = dict(zip(self.param_names, params))
        
        # 更新输入文件
        config_path = self.testcase_dir / "pdn.config"
        ptrace_path = self.testcase_dir / "gen.ptrace"
        mlcf_path = self.testcase_dir / "gen.mlcf"
        
        work_config = self.work_dir / "pdn.config"
        work_ptrace = self.work_dir / "gen.ptrace"
        work_mlcf = self.work_dir / "gen.mlcf"
        
        # 复制其他必要文件
        shutil.copy(self.testcase_dir / "gen.flp", self.work_dir / "gen.flp")
        shutil.copy(self.testcase_dir / "gen.padloc", self.work_dir / "gen.padloc")
        
        # 更新配置文件
        config_updates = {}
        if "PDN_padR" in param_dict:
            config_updates["PDN_padR"] = param_dict["PDN_padR"]
        if "vdd" in param_dict:
            config_updates["vdd"] = param_dict["vdd"]
        if "PDN_grid_intv" in param_dict:
            config_updates["PDN_grid_intv"] = int(param_dict["PDN_grid_intv"])
        
        update_pdn_config(config_path, config_updates, work_config)
        
        # 更新 mlcf
        mlcf_updates = {}
        if "layer0_resistivity" in param_dict:
            mlcf_updates["layer0_resistivity"] = param_dict["layer0_resistivity"]
        if "layer1_resistivity" in param_dict:
            mlcf_updates["layer1_resistivity"] = param_dict["layer1_resistivity"]
        
        if mlcf_updates:
            update_mlcf(mlcf_path, mlcf_updates, work_mlcf)
        else:
            shutil.copy(mlcf_path, work_mlcf)
        
        # 缩放 ptrace
        ptrace_scale = param_dict.get("ptrace_scale", 1.0)
        scale_ptrace(ptrace_path, ptrace_scale, work_ptrace)
        
        # 运行 PDN 分析
        vdd = param_dict.get("vdd", 1.8)
        success = run_pdn_analysis(
            self.work_dir,
            self.build_dir,
            "gen.flp",
            "pdn.config",
            "gen.ptrace",
            "gen.padloc",
            "gen.mlcf",
            "out",
            vdd=vdd
        )
        
        if not success:
            return float('inf')
        
        # 读取输出
        nodes_csv = self.work_dir / "out" / "pdn_with_loads_branches_nodes.csv"
        if not nodes_csv.exists():
            return float('inf')
        
        output_nodes = parse_output_nodes_csv(nodes_csv)
        
        loss = float("inf")
        n_matched = 0
        mode_used = None

        if self.loss_mode in ("node", "auto"):
            loss, n_matched = compute_loss(
                self.golden, output_nodes, self.loss_type, verbose=False
            )
            if self.loss_mode == "node" or (self.loss_mode == "auto" and n_matched > 0 and np.isfinite(loss)):
                mode_used = "node"

        if mode_used is None:
            output_vdd, output_gnd = parse_output_nodes_grid(nodes_csv)
            if output_vdd.size == 0 or output_gnd.size == 0:
                loss = float("inf")
                n_matched = 0
                mode_used = "binned_v"
            else:
                rows, cols = output_vdd.shape
                golden_vdd, golden_gnd = bin_golden_to_grid(
                    self.golden_points,
                    rows,
                    cols,
                    self.chip_width_m,
                    self.chip_height_m
                )
                if self.loss_mode == "binned_ir":
                    vdd_ideal = param_dict.get("vdd", 1.8)
                    output_ir = 100.0 * (1.0 - (output_vdd - output_gnd) / vdd_ideal)
                    golden_ir = 100.0 * (1.0 - (golden_vdd - golden_gnd) / vdd_ideal)
                    loss, n_matched = compute_loss_grid(
                        golden_ir, output_ir, self.loss_type
                    )
                    mode_used = "binned_ir"
                else:
                    loss, n_matched = compute_loss_binned(
                        golden_vdd, golden_gnd, output_vdd, output_gnd, self.loss_type
                    )
                    mode_used = "binned_v"
        
        print(f"Params: {param_dict}, Loss: {loss:.6e} ({mode_used}), Matched: {n_matched}")
        return loss
    
    def optimize_scipy(self, method: str = "L-BFGS-B", max_iter: int = 50):
        """
        使用 scipy.optimize 进行优化。
        
        Args:
            method: 优化方法 ("L-BFGS-B", "Nelder-Mead", "Powell" 等)
            max_iter: 最大迭代次数
            
        Returns:
            优化结果
        """
        if not SCIPY_AVAILABLE:
            raise RuntimeError("scipy is required for this optimization method")
        
        # 初始参数（使用边界中点）
        x0 = np.array([
            (self.param_bounds[name][0] + self.param_bounds[name][1]) / 2
            for name in self.param_names
        ])
        
        # 边界
        bounds = [self.param_bounds[name] for name in self.param_names]
        
        result = minimize(
            self.objective,
            x0,
            method=method,
            bounds=bounds,
            options={"maxiter": max_iter}
        )
        
        return result
    
    def optimize_optuna(self, n_trials: int = 100):
        """
        使用 optuna 进行优化（贝叶斯优化）。
        
        Args:
            n_trials: 试验次数
            
        Returns:
            最佳参数和损失
        """
        if not OPTUNA_AVAILABLE:
            raise RuntimeError("optuna is required for this optimization method")
        
        def objective_trial(trial):
            params = []
            for name in self.param_names:
                low, high = self.param_bounds[name]
                value = trial.suggest_float(name, low, high)
                params.append(value)
            return self.objective(np.array(params))
        
        study = optuna.create_study(direction="minimize")
        study.optimize(objective_trial, n_trials=n_trials)
        
        best_params = {name: study.best_params[name] for name in self.param_names}
        best_loss = study.best_value
        
        return best_params, best_loss
    
    def cleanup(self):
        """清理临时文件"""
        if self.work_dir and self.work_dir.exists():
            shutil.rmtree(self.work_dir)


def main():
    parser = argparse.ArgumentParser(
        description="优化 PDN 参数以匹配 golden solution"
    )
    parser.add_argument("--testcase", required=True, help="测试用例目录（如 testcase1）")
    parser.add_argument("--golden", required=True, help="Golden solution 文件路径")
    parser.add_argument("--build-dir", default="build", help="构建目录（默认: build）")
    parser.add_argument("--method", choices=["scipy", "optuna", "differential_evolution"],
                       default="optuna", help="优化方法")
    parser.add_argument("--n-trials", type=int, default=50, help="优化试验次数")
    parser.add_argument("--loss-type", choices=["mse", "mae", "rmse", "max_error"],
                       default="mse", help="损失函数类型")
    parser.add_argument("--loss-mode", choices=["auto", "node", "binned_v", "binned_ir"],
                       default="auto", help="损失计算方式")
    parser.add_argument("--output", help="输出最佳参数到 JSON 文件")
    parser.add_argument("--save-best-dir", help="保存最佳参数对应的输入文件与输出结果")
    
    args = parser.parse_args()
    
    # 路径设置
    base_dir = Path(__file__).parent.parent
    testcase_dir = base_dir / "benchmarks" / args.testcase
    build_dir = base_dir / args.build_dir
    golden_path = Path(args.golden)
    
    if not testcase_dir.exists():
        print(f"Error: Testcase directory not found: {testcase_dir}")
        sys.exit(1)
    
    if not golden_path.exists():
        print(f"Error: Golden file not found: {golden_path}")
        sys.exit(1)
    
    # 定义可调参数及其边界
    # 可以根据需要调整这些参数
    param_bounds = {
        "PDN_padR": (0.01, 1.0),  # Pad 电阻 (Ohm)
        "vdd": (1.5, 2.0),  # 供电电压 (V)
        "layer0_resistivity": (1e-8, 5e-8),  # Layer 0 金属电阻率 (Ohm·m)
        "ptrace_scale": (0.5, 2.0),  # 功耗缩放因子
    }
    
    # 创建优化器
    optimizer = PDNOptimizer(
        testcase_dir,
        build_dir,
        golden_path,
        param_bounds,
        args.loss_type,
        args.loss_mode
    )
    
    try:
        if args.method == "optuna":
            print(f"Using Optuna optimization ({args.n_trials} trials)...")
            best_params, best_loss = optimizer.optimize_optuna(args.n_trials)
            if args.save_best_dir:
                optimizer.save_best_artifacts(best_params, Path(args.save_best_dir), best_loss)
            best_params_clean = normalize_params(best_params)
            print(f"\n最佳参数:")
            for name, value in best_params_clean.items():
                print(f"  {name}: {value}")
            print(f"\n最佳损失 ({args.loss_type}): {best_loss:.6e}")
            
            if args.output:
                output_data = {
                    "best_params": best_params_clean,
                    "best_loss": best_loss,
                    "loss_type": args.loss_type
                }
                with open(args.output, "w") as f:
                    json.dump(output_data, f, indent=2)
                print(f"\n结果已保存到: {args.output}")
        
        elif args.method == "scipy":
            print(f"Using scipy.optimize (L-BFGS-B)...")
            result = optimizer.optimize_scipy(max_iter=args.n_trials)
            best_params = dict(zip(optimizer.param_names, result.x))
            best_loss = result.fun
            if args.save_best_dir:
                optimizer.save_best_artifacts(best_params, Path(args.save_best_dir), best_loss)
            best_params_clean = normalize_params(best_params)
            print(f"\n最佳参数:")
            for name, value in best_params_clean.items():
                print(f"  {name}: {value}")
            print(f"\n最佳损失 ({args.loss_type}): {best_loss:.6e}")
            print(f"优化状态: {result.message}")
            
            if args.output:
                output_data = {
                    "best_params": best_params_clean,
                    "best_loss": best_loss,
                    "loss_type": args.loss_type,
                    "success": result.success
                }
                with open(args.output, "w") as f:
                    json.dump(output_data, f, indent=2)
                print(f"\n结果已保存到: {args.output}")
        
        elif args.method == "differential_evolution":
            if not SCIPY_AVAILABLE:
                print("Error: scipy is required for differential_evolution")
                sys.exit(1)
            
            print(f"Using differential evolution...")
            bounds = [optimizer.param_bounds[name] for name in optimizer.param_names]
            result = differential_evolution(
                optimizer.objective,
                bounds,
                maxiter=args.n_trials // len(optimizer.param_names),
                seed=42
            )
            best_params = dict(zip(optimizer.param_names, result.x))
            best_loss = result.fun
            if args.save_best_dir:
                optimizer.save_best_artifacts(best_params, Path(args.save_best_dir), best_loss)
            best_params_clean = normalize_params(best_params)
            print(f"\n最佳参数:")
            for name, value in best_params_clean.items():
                print(f"  {name}: {value}")
            print(f"\n最佳损失 ({args.loss_type}): {best_loss:.6e}")
            
            if args.output:
                output_data = {
                    "best_params": best_params_clean,
                    "best_loss": best_loss,
                    "loss_type": args.loss_type
                }
                with open(args.output, "w") as f:
                    json.dump(output_data, f, indent=2)
                print(f"\n结果已保存到: {args.output}")
    
    finally:
        optimizer.cleanup()


if __name__ == "__main__":
    main()
