#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Convert our 'rich' trigger SF JSON to correctionlib-ready JSON.

Input format: the dict you produce per histogram, keyed by category
(e.g. "DoubleEle_pass": {...}) with:
- axes.x.edges, axes.y.edges
- maps.nominal.sf  -> 2D matrix (nx-1 x ny-1)
- maps.variations.*.sf (optional) -> 2D matrices for each variation

Output format: a list of correctionlib corrections, each:
{
  "name": "<auto>",
  "version": <int>,
  "inputs": [{"name": "...", "type": "real"}, {"name": "...", "type": "real"}, {"name":"variation","type":"string"}],
  "output": {"name":"out","type":"real"},
  "data": { "nodetype":"category", "input":"variation", "content": { "nominal": { "nodetype":"multibinning", ... }, ... } }
}
"""

import json
import math
from pathlib import Path
from typing import Dict, Any, List, Iterable, Tuple

# -------- helpers --------

CHANNEL_PREFIXES = ("DoubleEle", "EleMu", "DoubleMu")

# correctionlib accepts nested lists OR a flat list.
# We'll emit a FLAT list with X-bin varying slow and Y-bin varying fast:
# for ix in [0..nx-2]:
#   for iy in [0..ny-2]:
#       flat.append(matrix[ix][iy])
def flatten_xy(matrix_2d: List[List[float]]) -> List[float]:
    flat = []
    for ix in range(len(matrix_2d)):
        row = matrix_2d[ix]
        for iy in range(len(row)):
            flat.append(row[iy])
    return flat

def sanitize_content(matrix_2d: List[List[float]], zero_to_one: bool=False, nan_to_one: bool=True) -> List[float]:
    flat = flatten_xy(matrix_2d)
    out = []
    for v in flat:
        if isinstance(v, (int, float)):
            if math.isnan(v) and nan_to_one:
                out.append(1.0)
            elif v == 0.0 and zero_to_one:
                out.append(1.0)
            else:
                out.append(float(v))
        else:
            out.append(1.0 if nan_to_one else v)
    return out

def pick_variations(maps_block: Dict[str, Any]) -> List[str]:
    # order purely cosmetic; include any present keys
    pref_order = [
        "nominal",
        "statDown", "statUp",
        "eraDown", "eraUp",
        "metDown", "metUp",
        "njetsDown", "njetsUp",
        "npvDown", "npvUp",
        "corrDown", "corrUp",
        "totalDown", "totalUp",
    ]
    present = []
    # nominal lives under maps.nominal, others under maps.variations
    present.append("nominal")
    if "variations" in maps_block:
        keys = set(maps_block["variations"].keys())
        for k in pref_order:
            if k != "nominal" and k in keys:
                present.append(k)
        # include any extra user-defined variations (stable order)
        extras = sorted(k for k in keys if k not in set(present))
        present.extend(extras)
    return present

# --- replace build_multibinning with this version ---
def build_multibinning(
    x_edges: List[float],
    y_edges: List[float],
    content_2d: List[List[float]],
    *,
    x_input_name: str,
    y_input_name: str,
    flow: str = "error",
    zero_to_one: bool = False,
) -> Dict[str, Any]:
    return {
        "nodetype": "multibinning",
        # MUST match the correction's input names so evaluation works:
        "inputs": [x_input_name, y_input_name],
        "edges": [list(map(float, x_edges)), list(map(float, y_edges))],
        "content": sanitize_content(content_2d, zero_to_one=zero_to_one),
        "flow": flow,  # "error" or "clamp"
    }
def category_node(variation_to_node: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "nodetype": "category",
        "input": "variation",
        "content": variation_to_node,
    }

def looks_like_target_category(name: str) -> bool:
    return name.endswith("_pass") and name.startswith(CHANNEL_PREFIXES)

# -------- core conversion --------

def convert_one_category(
    cat_name: str,
    block: Dict[str, Any],
    *,
    name_prefix: str = "SF",
    version: int = 1,
    flow: str = "error",
    zero_to_one: bool = False,
) -> Dict[str, Any]:
    axes = block["axes"]
    x_edges = axes["x"]["edges"]
    y_edges = axes["y"]["edges"]
    x_input_name = axes["x"].get("name", "x")
    y_input_name = axes["y"].get("name", "y")

    maps = block["maps"]
    variations = pick_variations(maps)

    # build the per-variation nodes
    var_map: Dict[str, Any] = {}

    # nominal
    if "nominal" in variations:
        var_map["nominal"] = build_multibinning(
            x_edges,
            y_edges,
            maps["nominal"]["sf"],
            x_input_name=x_input_name,
            y_input_name=y_input_name,
            flow=flow,
            zero_to_one=zero_to_one,
        )

    # other variations
    var_block = maps.get("variations", {})
    for var in variations:
        if var == "nominal":
            continue
        if var in var_block and "sf" in var_block[var]:
            var_map[var] = build_multibinning(
                x_edges,
                y_edges,
                var_block[var]["sf"],
                x_input_name=x_input_name,
                y_input_name=y_input_name,
                flow=flow,
                zero_to_one=zero_to_one,
            )

    # compose a readable correction name
    histname = block.get("histname", "hist")
    year = str(block.get("year", "year"))
    shortchan = (
        cat_name.split("_", 1)[0]
        .replace("DoubleEle", "ee")
        .replace("DoubleMu", "mumu")
        .replace("EleMu", "emu")
    )
    corr_name = f"{name_prefix}_{shortchan}_{histname}"

    correction = {
        "name": corr_name,
        "version": int(version),
        "description": f"Auto-converted from rich JSON for {cat_name}",
        "inputs": [
            {"name": x_input_name, "type": "real"},
            {"name": y_input_name, "type": "real"},
            {"name": "variation", "type": "string"},
        ],
        "output": {"name": "out", "type": "real"},
        "data": {
            "nodetype": "category",
            "input": "variation",
            "content": var_map,
        },
    }
    return correction


def convert_rich_to_correctionlib(rich: Dict[str, Any],
                                  *,
                                  name_prefix: str = "SF",
                                  version: int = 1,
                                  flow: str = "error",
                                  zero_to_one: bool = False) -> List[Dict[str, Any]]:
    out = []
    for cat, block in rich.items():
        if not isinstance(block, dict):
            continue
        if looks_like_target_category(cat):
            out.append(
                convert_one_category(
                    cat, block,
                    name_prefix=name_prefix,
                    version=version,
                    flow=flow,
                    zero_to_one=zero_to_one,
                )
            )
    return out

# -------- CLI --------

def main():
    import argparse
    ap = argparse.ArgumentParser(description="Convert rich SF JSON to correctionlib JSON")
    ap.add_argument("input", type=Path, help="rich JSON file (your current format)")
    ap.add_argument("output", type=Path, help="output correctionlib JSON (array of corrections)")
    ap.add_argument("--name-prefix", default="SF", help="prefix for correction names")
    ap.add_argument("--version", type=int, default=1, help="correction version integer")
    ap.add_argument("--flow", choices=["error", "clamp"], default="error", help="out-of-range behavior")
    ap.add_argument("--zero-to-one", action="store_true",
                    help="replace 0.0 contents with 1.0 (optional)")
    args = ap.parse_args()

    rich = json.loads(Path(args.input).read_text())
    corrections = convert_rich_to_correctionlib(
        rich,
        name_prefix=args.name_prefix,
        version=args.version,
        flow=args.flow,
        zero_to_one=args.zero_to_one,
    )

    # correctionlib "payload" is typically an array of corrections
    args.output.write_text(json.dumps({"schema_version": 2, "corrections": corrections}, indent=2))
    print(f"Wrote {len(corrections)} correction(s) to {args.output}")

if __name__ == "__main__":
    main()

