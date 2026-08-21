#!/usr/bin/env python3
# make_trigger_sf.py
import json, math, sys
from pathlib import Path
from typing import Dict, Any, List

CHANNELS = {
    "DoubleEle_pass": "ee",
    "EleMu_pass": "emu",
    "DoubleMu_pass": "mumu",
}
FLAV_ORDER = ["ee", "emu", "mumu"]  # → 0,1,2

# ---------- helpers ----------
def _flatten_xy(matrix_2d: List[List[float]]) -> List[float]:
    flat = []
    for ix in range(len(matrix_2d)):
        row = matrix_2d[ix]
        for iy in range(len(row)):
            flat.append(row[iy])
    return flat

def _sanitize_content(matrix_2d: List[List[float]], zero_to_one=False) -> List[float]:
    out = []
    for v in _flatten_xy(matrix_2d):
        if isinstance(v, (int, float)):
            if (isinstance(v, float) and math.isnan(v)) or (zero_to_one and v == 0.0):
                out.append(1.0)
            else:
                out.append(float(v))
        else:
            out.append(1.0)
    return out

def _build_multibinning(x_name, y_name, x_edges, y_edges, content_2d, flow="clamp"):
    return {
        "nodetype": "multibinning",
        "inputs": [x_name, y_name],
        "edges": [x_edges, y_edges],
        "content": _sanitize_content(content_2d),
        "flow": flow,
    }

def _category_variation(var_to_node: Dict[str, Any]) -> Dict[str, Any]:
    # correctionlib schema v2 requires a "category" node's content to be a LIST of
    # {"key": ..., "value": ...} objects, not a plain dict keyed by variation name.
    # A raw dict here produces a JSON file that looks right but fails to even load
    # in correctionlib (schema validation error on "content").
    content = [{"key": k, "value": v} for k, v in var_to_node.items()]
    return {"nodetype": "category", "input": "variation", "content": content}

def _pick_variations(maps_block: Dict[str, Any]) -> List[str]:
    order = ["nominal","statDown","statUp","eraDown","eraUp",
             "metDown","metUp","njetsDown","njetsUp","npvDown","npvUp",
             "corrDown","corrUp","totalDown","totalUp"]
    present = ["nominal"]
    if "variations" in maps_block:
        keys = set(maps_block["variations"])
        for k in order:
            if k != "nominal" and k in keys:
                present.append(k)
        for k in sorted(keys - set(present)):
            present.append(k)
    return present

def _convert_block_to_category_node(block: Dict[str, Any],
                                    x_in="pt_leading", y_in="pt_trailing", flow="clamp") -> Dict[str, Any]:
    axes = block["axes"]
    x_edges = axes["x"]["edges"]
    y_edges = axes["y"]["edges"]
    # rename inputs to nicer names for end users
    x_name = x_in
    y_name = y_in
    maps = block["maps"]
    variations = _pick_variations(maps)

    var_map = {}
    if "nominal" in variations:
        var_map["nominal"] = _build_multibinning(x_name, y_name, x_edges, y_edges, maps["nominal"]["sf"], flow)
    vblk = maps.get("variations", {})
    for v in variations:
        if v == "nominal":
            continue
        if v in vblk and "sf" in vblk[v]:
            var_map[v] = _build_multibinning(x_name, y_name, x_edges, y_edges, vblk[v]["sf"], flow)
    return _category_variation(var_map)

def _assert_same_edges(category_nodes: List[Dict[str,Any]]) -> None:
    def _edges_from_cat(cat_node):
        assert cat_node["nodetype"] == "category"
        # content is now a list of {"key": ..., "value": ...} (correctionlib schema v2),
        # not a dict -- see _category_variation.
        first = cat_node["content"][0]["value"]
        return first["edges"]
    e0 = _edges_from_cat(category_nodes[0])
    for i, n in enumerate(category_nodes[1:], start=1):
        if _edges_from_cat(n) != e0:
            raise RuntimeError(f"edge mismatch between flavors 0 and {i}")

# ---------- IO ----------
def _load_rich_blocks(files: List[Path]) -> Dict[str, Dict[str,Any]]:
    """Accept either:
       - one file containing all three categories under top-level keys, or
       - three files each containing exactly one of those categories.
       Returns dict keyed by 'DoubleEle_pass', 'EleMu_pass', 'DoubleMu_pass' → block.
    """
    out: Dict[str, Dict[str,Any]] = {}
    for p in files:
        data = json.loads(p.read_text())
        # if looks like multi-cat file
        found_any = False
        for cat_key in CHANNELS:
            if cat_key in data and isinstance(data[cat_key], dict):
                out[cat_key] = data[cat_key]
                found_any = True
        if found_any:
            continue
        # else assume this file *is* the single block
        # detect which channel it is
        for cat_key in CHANNELS:
            if isinstance(data, dict) and data.get("category") == cat_key:
                out[cat_key] = data
                found_any = True
                break
        if not found_any:
            raise RuntimeError(f"Cannot identify channel in {p}")
    # sanity
    missing = [k for k in CHANNELS if k not in out]
    if missing:
        raise RuntimeError(f"Missing channels in input: {missing}")
    return out

# ---------- main build ----------
def build_single_flavor_binned_correction(rich_files: List[Path],
                                          hist_label: str,
                                          out_name: str) -> Dict[str,Any]:
    blocks = _load_rich_blocks(rich_files)
    # convert each to variation-category node
    cat_nodes: Dict[str, Any] = {}
    for cat_key, flav in CHANNELS.items():
        cat_nodes[flav] = _convert_block_to_category_node(blocks[cat_key],
                                                          x_in="pt_leading", y_in="pt_trailing", flow="clamp")
    # check binning compatibility
    _assert_same_edges([cat_nodes["ee"], cat_nodes["emu"], cat_nodes["mumu"]])

    # pull input names from any leaf (content is a list of {"key","value"}, see _category_variation)
    any_leaf = cat_nodes["ee"]["content"][0]["value"]
    x_name, y_name = any_leaf["inputs"]

    combined = {
        "name": out_name,  # e.g. sf_trigger_DL_2023_preBPix
        "version": 1,
        "description": f"DL trigger SF; flavor-routed (0=ee,1=emu,2=mumu); hist={hist_label}",
        "inputs": [
            {"name": "lep_flav", "type": "int"},
            {"name": x_name, "type": "real"},
            {"name": y_name, "type": "real"},
            {"name": "variation", "type": "string"},
        ],
        "output": {"name": "out", "type": "real"},
        "data": {
            "nodetype": "binning",
            "input": "lep_flav",
            "edges": [-0.5, 0.5, 1.5, 2.5],   # 0,1,2
            "content": [cat_nodes["ee"], cat_nodes["emu"], cat_nodes["mumu"]],
            "flow": "error",
        },
    }
    return combined

def main():
    import argparse
    ap = argparse.ArgumentParser(description="Make a single flavor-binned correctionlib JSON from rich JSON(s)")
    ap.add_argument("inputs", nargs="+", type=Path,
                    help="Either ONE rich JSON containing all three categories, or THREE files (ee,emu,mumu)")
    ap.add_argument("-o", "--output", type=Path, required=True,
                    help="Output correctionlib JSON (schema_version 2)")
    ap.add_argument("--name", default="sf_trigger_DL_2023_preBPix",
                    help="Name of the combined correction (default: sf_trigger_DL_2023_preBPix)")
    ap.add_argument("--hist-label", default="lepton_pt_both_2023_preBPix",
                    help="Free-text for description")
    args = ap.parse_args()

    corr = build_single_flavor_binned_correction(args.inputs, args.hist_label, args.name)
    payload = {"schema_version": 2, "corrections": [corr]}
    args.output.write_text(json.dumps(payload, indent=2))
    print(f"Wrote 1 correction to {args.output}")

if __name__ == "__main__":
    main()