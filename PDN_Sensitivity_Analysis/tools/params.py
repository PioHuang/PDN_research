#!/usr/bin/env python3
"""
Infer (best-effort) DC IR-drop parameters from an IBM-style SPICE PDN netlist.

What we can reliably infer from SPICE:
- Pad series resistance (from rr* elements: n{2,3}_x_y <-> _X_n{2,3}_x_y)
- VDD/GND pad locations and pad grid pitch in "SPICE coordinate units"
- If a floorplan (.flp) is given, infer a coordinate->meter scale and thus pad pitch in meters
- Per-net effective wire resistance per meter (R/L) from same-net resistors R* (axis-aligned segments)

Limits / caveats:
- mlcf parameters (pitch/width/thickness/rho) are underdetermined physically; we only infer an
  effective R/L and (optionally) propose "rho" values that match that R/L given width*thickness.
- The IBM SPICE often models via connections as 0V sources (V... a b 0.0). We detect/report them.

Usage example:
  python3 tools/infer_dc_params_from_spice.py \
    --spice benchmarks/testcase1/ibmpg1.spice \
    --flp   benchmarks/testcase1/gen.flp \
    --mlcf  benchmarks/testcase1/gen.mlcf
"""

from __future__ import annotations

import argparse
import math
import re
import statistics
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


NODE_RE = re.compile(r"^(?:_X_)?n(?P<net>\d+)_(?P<x>\d+)_(?P<y>\d+)$")


@dataclass(frozen=True)
class ChipSize:
    w_m: float
    h_m: float


@dataclass(frozen=True)
class MlcfLayer:
    layer_id: int
    pitch_m: float
    width_m: float
    thick_m: float
    rho_ohm_m: float
    direction: int  # 0/1


def _median_positive_diffs(sorted_vals: Sequence[int]) -> Optional[float]:
    if len(sorted_vals) < 2:
        return None
    diffs = [sorted_vals[i + 1] - sorted_vals[i] for i in range(len(sorted_vals) - 1)]
    diffs = [d for d in diffs if d > 0]
    if not diffs:
        return None
    # Use the median of the smallest 20% diffs to reduce influence of macro jumps.
    diffs.sort()
    k = max(1, int(math.ceil(len(diffs) * 0.2)))
    return float(statistics.median(diffs[:k]))


def parse_flp_chip_size(flp_path: str) -> ChipSize:
    xmax = 0.0
    ymax = 0.0
    with open(flp_path, "r") as f:
        for raw in f:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            toks = line.split()
            if len(toks) < 5:
                raise ValueError(f"Invalid flp line (need 5 columns): {raw.rstrip()}")
            w = float(toks[1])
            h = float(toks[2])
            x = float(toks[3])
            y = float(toks[4])
            xmax = max(xmax, x + w)
            ymax = max(ymax, y + h)
    if xmax <= 0 or ymax <= 0:
        raise ValueError(f"Non-positive chip size from flp: {flp_path}")
    return ChipSize(w_m=xmax, h_m=ymax)


def parse_mlcf(mlcf_path: str) -> List[MlcfLayer]:
    tokens: List[str] = []
    with open(mlcf_path, "r") as f:
        for raw in f:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            tokens.extend(line.split())
    if len(tokens) % 6 != 0:
        raise ValueError(f"Invalid mlcf token count (expected multiple of 6): {mlcf_path}")
    n = len(tokens) // 6
    layers: List[MlcfLayer] = []
    for i in range(n):
        base = i * 6
        layers.append(
            MlcfLayer(
                layer_id=int(tokens[base + 0]),
                pitch_m=float(tokens[base + 1]),
                width_m=float(tokens[base + 2]),
                thick_m=float(tokens[base + 3]),
                rho_ohm_m=float(tokens[base + 4]),
                direction=int(tokens[base + 5]),
            )
        )
    layers.sort(key=lambda x: x.layer_id)
    return layers


def _parse_node(token: str) -> Optional[Tuple[int, int, int, bool]]:
    """
    Returns (net_id, x, y, is_pad_node) for node tokens matching:
      n<net>_<x>_<y> or _X_n<net>_<x>_<y>
    """
    m = NODE_RE.match(token)
    if not m:
        return None
    net = int(m.group("net"))
    x = int(m.group("x"))
    y = int(m.group("y"))
    is_pad = token.startswith("_X_")
    return (net, x, y, is_pad)


@dataclass
class SpiceStats:
    # coordinate bounds per net
    bounds: Dict[int, Tuple[int, int, int, int]]  # net -> (minx,maxx,miny,maxy)
    # pad series resistors (n<net> <->_X_n<net>) values
    pad_series_r: Dict[int, List[float]]  # net -> list of ohms
    # pad voltage sources to ground: net -> list of (x,y,voltage)
    pad_vsrc_to_gnd: Dict[int, List[Tuple[int, int, float]]]
    # 0V "via" sources: list of (net_a, net_b, x,y) if coordinate matches
    via_0v: List[Tuple[int, int, int, int]]
    # same-net resistors: net -> list of (dx,dy,R)
    seg_r: Dict[int, List[Tuple[int, int, float]]]


def scan_spice(spice_path: str) -> SpiceStats:
    bounds: Dict[int, Tuple[int, int, int, int]] = {}
    pad_series_r: Dict[int, List[float]] = {}
    pad_vsrc_to_gnd: Dict[int, List[Tuple[int, int, float]]] = {}
    via_0v: List[Tuple[int, int, int, int]] = []
    seg_r: Dict[int, List[Tuple[int, int, float]]] = {}

    def upd_bounds(net: int, x: int, y: int) -> None:
        if net not in bounds:
            bounds[net] = (x, x, y, y)
            return
        minx, maxx, miny, maxy = bounds[net]
        bounds[net] = (min(minx, x), max(maxx, x), min(miny, y), max(maxy, y))

    with open(spice_path, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("*"):
                continue
            # quick tokenization: SPICE format is whitespace separated
            toks = line.split()
            if len(toks) < 4:
                continue
            kind = toks[0][0].lower()

            # Voltage sources: Vname n+ n- value
            if kind == "v" and len(toks) >= 4:
                n1 = _parse_node(toks[1])
                n2 = _parse_node(toks[2])
                if toks[3].lower().endswith("v"):
                    # ignore (rare) '1.8V' style
                    val = float(toks[3][:-1])
                else:
                    try:
                        val = float(toks[3])
                    except ValueError:
                        continue

                if n1:
                    upd_bounds(n1[0], n1[1], n1[2])
                if n2:
                    upd_bounds(n2[0], n2[1], n2[2])

                # pad sources: _X_n* to 0 (ground)
                if n1 and toks[2] == "0" and toks[1].startswith("_X_"):
                    net, x, y, _ = n1
                    pad_vsrc_to_gnd.setdefault(net, []).append((x, y, val))
                # 0V "via": nA nB 0.0 (connect two nets at same (x,y))
                if n1 and n2 and abs(val) == 0.0:
                    net_a, xa, ya, _ = n1
                    net_b, xb, yb, _ = n2
                    if xa == xb and ya == yb:
                        via_0v.append((net_a, net_b, xa, ya))
                continue

            # Resistors: Rname n1 n2 value
            if kind == "r" and len(toks) >= 4:
                n1 = _parse_node(toks[1])
                n2 = _parse_node(toks[2])
                try:
                    rval = float(toks[3])
                except ValueError:
                    continue
                if n1:
                    upd_bounds(n1[0], n1[1], n1[2])
                if n2:
                    upd_bounds(n2[0], n2[1], n2[2])

                # pad series: nK_x_y <-> _X_nK_x_y
                if n1 and n2:
                    net1, x1, y1, is_pad1 = n1
                    net2, x2, y2, is_pad2 = n2
                    if net1 == net2 and x1 == x2 and y1 == y2 and (is_pad1 ^ is_pad2):
                        pad_series_r.setdefault(net1, []).append(rval)
                    # same-net segment resistor (wire)
                    if net1 == net2 and (x1 != x2 or y1 != y2):
                        dx = abs(x2 - x1)
                        dy = abs(y2 - y1)
                        seg_r.setdefault(net1, []).append((dx, dy, rval))
                continue

            # For DC inference we skip other elements (I sources etc.)

    return SpiceStats(
        bounds=bounds,
        pad_series_r=pad_series_r,
        pad_vsrc_to_gnd=pad_vsrc_to_gnd,
        via_0v=via_0v,
        seg_r=seg_r,
    )


def _format_num(x: float) -> str:
    return f"{x:.6g}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spice", required=True)
    ap.add_argument("--flp", default="")
    ap.add_argument("--mlcf", default="")
    ap.add_argument("--vdd", type=float, default=1.8, help="VDD pad voltage used in SPICE (for reporting only)")
    args = ap.parse_args()

    chip: Optional[ChipSize] = None
    if args.flp:
        chip = parse_flp_chip_size(args.flp)

    layers: List[MlcfLayer] = []
    if args.mlcf:
        layers = parse_mlcf(args.mlcf)

    st = scan_spice(args.spice)

    nets_sorted = sorted(st.bounds.keys())
    print("== SPICE DC inference summary ==")
    print(f"spice: {args.spice}")
    if chip:
        print(f"chip (from flp): width={chip.w_m} m, height={chip.h_m} m")
    else:
        print("chip (from flp): (not provided)")
    print("")

    # Global coordinate span
    gminx = min(st.bounds[n][0] for n in nets_sorted)
    gmaxx = max(st.bounds[n][1] for n in nets_sorted)
    gminy = min(st.bounds[n][2] for n in nets_sorted)
    gmaxy = max(st.bounds[n][3] for n in nets_sorted)
    spanx = gmaxx - gminx
    spany = gmaxy - gminy
    print(f"global coord span: x=[{gminx},{gmaxx}] (span {spanx}), y=[{gminy},{gmaxy}] (span {spany})")

    sx = sy = None
    if chip and spanx > 0 and spany > 0:
        sx = chip.w_m / float(spanx)
        sy = chip.h_m / float(spany)
        print(f"coord->meter scale: sx={sx} m/coord, sy={sy} m/coord")
    print("")

    # Pad series R
    if st.pad_series_r:
        print("== Pad series resistors (nK <-> _X_nK) ==")
        for net in sorted(st.pad_series_r.keys()):
            vals = st.pad_series_r[net]
            vals_sorted = sorted(vals)
            med = statistics.median(vals_sorted)
            uniq = sorted(set(round(v, 12) for v in vals_sorted))
            print(f"net n{net}: count={len(vals_sorted)} median={_format_num(med)} ohm unique={uniq[:6]}{' ...' if len(uniq)>6 else ''}")
        print("")

    # Pad voltage sources to ground (locations + pitch)
    if st.pad_vsrc_to_gnd:
        print("== Pad voltage sources to ground (_X_nK_x_y -> 0) ==")
        all_pad_xs: List[int] = []
        all_pad_ys: List[int] = []
        for net in sorted(st.pad_vsrc_to_gnd.keys()):
            pts = st.pad_vsrc_to_gnd[net]
            xs = sorted({x for (x, _, _) in pts})
            ys = sorted({y for (_, y, _) in pts})
            dvx = _median_positive_diffs(xs)
            dvy = _median_positive_diffs(ys)
            # classify pads by voltage
            vset = sorted({round(v, 6) for (_, _, v) in pts})
            print(f"net n{net}: pads={len(pts)} unique_x={len(xs)} unique_y={len(ys)} vset={vset}")
            if dvx is not None:
                msg = f"  pitch_x (coord) ~ {dvx}"
                if sx is not None:
                    msg += f", ~ {dvx * sx} m"
                print(msg)
            if dvy is not None:
                msg = f"  pitch_y (coord) ~ {dvy}"
                if sy is not None:
                    msg += f", ~ {dvy * sy} m"
                print(msg)

            all_pad_xs.extend(xs)
            all_pad_ys.extend(ys)

        # In checkerboard P/G schemes, VDD-to-VDD spacing is 2x pad seat pitch.
        # So also infer the "pad seat pitch" from the union of pad coordinates across nets.
        all_pad_xs_u = sorted(set(all_pad_xs))
        all_pad_ys_u = sorted(set(all_pad_ys))
        dvx_all = _median_positive_diffs(all_pad_xs_u)
        dvy_all = _median_positive_diffs(all_pad_ys_u)
        print("  [union over all pad nets]")
        if dvx_all is not None:
            msg = f"  pad_seat_pitch_x (coord) ~ {dvx_all}"
            if sx is not None:
                msg += f", ~ {dvx_all * sx} m"
            print(msg)
        if dvy_all is not None:
            msg = f"  pad_seat_pitch_y (coord) ~ {dvy_all}"
            if sy is not None:
                msg += f", ~ {dvy_all * sy} m"
            print(msg)
        print("")

    # Via 0V sources (layer stitching)
    if st.via_0v:
        pairs = {}
        for a, b, _, _ in st.via_0v:
            key = tuple(sorted((a, b)))
            pairs[key] = pairs.get(key, 0) + 1
        print("== 0V sources used as 'vias' (net stitching) ==")
        for (a, b), c in sorted(pairs.items()):
            print(f"n{a}<->n{b}: count={c}")
        print("")

    # Effective R/L per net for axis-aligned segments
    print("== Effective wire R/L (same-net resistors, axis-aligned only) ==")
    if not st.seg_r:
        print("(no same-net resistors found)")
    else:
        for net in sorted(st.seg_r.keys()):
            segs = st.seg_r[net]
            # filter axis aligned
            hx = [(dx, r) for (dx, dy, r) in segs if dx > 0 and dy == 0]
            vy = [(dy, r) for (dx, dy, r) in segs if dy > 0 and dx == 0]
            print(f"net n{net}: segs={len(segs)} horiz={len(hx)} vert={len(vy)}")

            def report_axis(axis_name: str, items: List[Tuple[int, float]], scale: Optional[float]) -> None:
                if not items:
                    return
                deltas = sorted({d for (d, _) in items if d > 0})
                d0 = deltas[0]
                # use "unit-ish" segments: within 10% of min delta
                unit = [(d, r) for (d, r) in items if abs(d - d0) <= max(1, int(round(0.1 * d0)))]
                r_over_d = [r / float(d) for (d, r) in unit if d > 0]
                if not r_over_d:
                    return
                med_r_over_d = statistics.median(r_over_d)
                msg = f"  {axis_name}: min_delta={d0} (coord), unit_count={len(unit)}, median(R/d)={_format_num(med_r_over_d)} ohm/coord"
                if scale is not None:
                    msg += f", median(R/L)={_format_num(med_r_over_d / scale)} ohm/m"
                print(msg)

            report_axis("horiz", hx, sx)
            report_axis("vert ", vy, sy)
        print("")

    # Propose mlcf rho scaling if mlcf provided
    if layers and (sx is not None) and (sy is not None):
        print("== Suggestion: update mlcf rho to match SPICE median R/L (effective) ==")
        print("This assumes your mlcf width/thickness are correct, and only scales rho to match the SPICE effective R/L.")
        # Map SPICE nets to mlcf layers by direction dominance (heuristic).
        # Determine per-net median(R/L) for horiz/vert unit segments.
        net_rl: Dict[int, Dict[str, float]] = {}
        net_counts: Dict[int, Dict[str, int]] = {}
        for net in sorted(st.seg_r.keys()):
            segs = st.seg_r[net]
            hx = [(dx, r) for (dx, dy, r) in segs if dx > 0 and dy == 0]
            vy = [(dy, r) for (dx, dy, r) in segs if dy > 0 and dx == 0]
            net_counts[net] = {"h": len(hx), "v": len(vy)}

            def med_rl(items: List[Tuple[int, float]], scale: float) -> Optional[float]:
                if not items:
                    return None
                deltas = sorted({d for (d, _) in items if d > 0})
                d0 = deltas[0]
                unit = [(d, r) for (d, r) in items if abs(d - d0) <= max(1, int(round(0.1 * d0)))]
                r_over_d = [r / float(d) for (d, r) in unit if d > 0]
                if not r_over_d:
                    return None
                return statistics.median(r_over_d) / scale  # ohm/m

            h = med_rl(hx, sx)
            v = med_rl(vy, sy)
            if h is not None or v is not None:
                net_rl[net] = {}
                if h is not None:
                    net_rl[net]["h"] = h
                if v is not None:
                    net_rl[net]["v"] = v

        # For each layer direction, pick a representative net by *direction dominance* first,
        # then pick the net with the most segments in that dominant direction (more stable stats).
        def pick_rep(direction: int) -> Optional[Tuple[int, float]]:
            cand: List[Tuple[int, float, int]] = []  # (net, rl, count)
            for net, hv in net_rl.items():
                hcnt = net_counts.get(net, {}).get("h", 0)
                vcnt = net_counts.get(net, {}).get("v", 0)
                if direction == 0:
                    if "h" not in hv:
                        continue
                    if hcnt <= 10 * vcnt:
                        continue
                    cand.append((net, hv["h"], hcnt))
                else:
                    if "v" not in hv:
                        continue
                    if vcnt <= 10 * hcnt:
                        continue
                    cand.append((net, hv["v"], vcnt))
            if not cand:
                return None
            cand.sort(key=lambda t: t[2], reverse=True)
            net, rl, _ = cand[0]
            return (net, rl)

        rep_x = pick_rep(0)
        rep_y = pick_rep(1)
        if rep_x:
            print(f"Representative for X-direction (from SPICE): net n{rep_x[0]} median(R/L) ~ {rep_x[1]} ohm/m")
        if rep_y:
            print(f"Representative for Y-direction (from SPICE): net n{rep_y[0]} median(R/L) ~ {rep_y[1]} ohm/m")

        for layer in layers:
            area = layer.width_m * layer.thick_m
            if area <= 0:
                continue
            target_rl = None
            if layer.direction == 0 and rep_x:
                target_rl = rep_x[1]
            if layer.direction == 1 and rep_y:
                target_rl = rep_y[1]
            if target_rl is None:
                continue
            rho_suggest = target_rl * area
            scale = rho_suggest / layer.rho_ohm_m if layer.rho_ohm_m > 0 else float("nan")
            print(
                f"layer {layer.layer_id} dir={layer.direction}: "
                f"current rho={layer.rho_ohm_m} -> suggest rho~{rho_suggest} (scale {scale})"
            )
        print("")

    print("== Suggested pdn.config (DC-relevant, from SPICE) ==")
    # PDN_padR: choose median of any pad series resistor net if exists
    padr_vals = []
    for vals in st.pad_series_r.values():
        padr_vals.extend(vals)
    if padr_vals:
        padr = statistics.median(sorted(padr_vals))
        print(f"-PDN_padR {_format_num(padr)}")
    else:
        print("# -PDN_padR (not found)")

    # PDN_padpitch: use pad seat pitch (union over pad nets), not VDD-to-VDD pitch.
    if st.pad_vsrc_to_gnd:
        all_x = sorted({x for pts in st.pad_vsrc_to_gnd.values() for (x, _, _) in pts})
        all_y = sorted({y for pts in st.pad_vsrc_to_gnd.values() for (_, y, _) in pts})
        dvx = _median_positive_diffs(all_x)
        dvy = _median_positive_diffs(all_y)
        if dvx and sx:
            print(f"-PDN_padpitch {_format_num(dvx * sx)}  # inferred pad seat pitch (union over pad nets)")
        elif dvy and sy:
            print(f"-PDN_padpitch {_format_num(dvy * sy)}  # inferred pad seat pitch (union over pad nets)")
        else:
            print("# -PDN_padpitch (need --flp to convert coord pitch to meters)")
    else:
        print("# -PDN_padpitch (no pad V sources found)")


if __name__ == "__main__":
    main()


