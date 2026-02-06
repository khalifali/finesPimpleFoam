#!/usr/bin/env python3
"""
Extract yz-averaged profiles along x for multiple OpenFOAM scalar fields.

Usage:
  python extract_profiles_avg.py 0.1317

Output:
  profiles/avgs_<time>.tsv

Columns:
  x,
  avg_porosity, std_porosity,
  avg_permeability, std_permeability,
  avg_C, std_C,
  avg_Cmobile, std_Cmobile,
  avg_Cdeposited, std_Cdeposited
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, List

import numpy as np

# -------------------------------------------------
# Configuration
# -------------------------------------------------

FIELDS = [
    "porosity",
    "permeability",
    "C",
    "Cmobile",
    "Cdeposited",
]

OUTPUT_DIR = "profiles"
FLOAT_FMT = "{:.6f}"

# -------------------------------------------------
# OpenFOAM parsing utilities
# -------------------------------------------------

_BLOCK_COMMENT_RE = re.compile(r"/\*.*?\*/", re.DOTALL)
_LINE_COMMENT_RE = re.compile(r"//.*?$", re.MULTILINE)


def strip_comments(text: str) -> str:
    text = _BLOCK_COMMENT_RE.sub("", text)
    text = _LINE_COMMENT_RE.sub("", text)
    return text


def extract_foam_list(text: str, start_pos: int = 0):
    text = strip_comments(text)

    m = re.search(r"\b(\d+)\s*\(", text[start_pos:])
    if not m:
        raise ValueError("OpenFOAM list header not found")

    n = int(m.group(1))
    i = start_pos + m.end(0) - 1

    depth = 0
    for j in range(i, len(text)):
        if text[j] == "(":
            depth += 1
        elif text[j] == ")":
            depth -= 1
            if depth == 0:
                body = text[i + 1 : j]
                return n, body

    raise ValueError("Unbalanced parentheses in OpenFOAM list")


def parse_points(path: Path) -> np.ndarray:
    n, body = extract_foam_list(path.read_text())
    pts = re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)", body)
    if len(pts) < n:
        raise ValueError("Failed to parse points")
    return np.array(pts[:n], float)


def parse_faces(path: Path) -> List[List[int]]:
    n, body = extract_foam_list(path.read_text())
    faces = []
    matches = re.findall(r"(\d+)\s*\(\s*([0-9\s]+)\)", body)
    for k in range(n):
        cnt, idxs = matches[k]
        faces.append([int(v) for v in idxs.split()[: int(cnt)]])
    return faces


def parse_int_list(path: Path) -> List[int]:
    n, body = extract_foam_list(path.read_text())
    vals = re.findall(r"[-+]?\d+", body)
    return [int(v) for v in vals[:n]]


def parse_boundary_startfaces(path: Path) -> int:
    txt = strip_comments(path.read_text())
    sf = [int(v) for v in re.findall(r"startFace\s+(\d+)\s*;", txt)]
    return min(sf)


def parse_internal_field(path: Path, n_cells: int) -> np.ndarray:
    txt = strip_comments(path.read_text())

    mu = re.search(r"internalField\s+uniform\s+([-+0-9.eE]+)", txt)
    if mu:
        return np.full(n_cells, float(mu.group(1)))

    mn = re.search(r"internalField\s+nonuniform\s+List<[^>]+>", txt)
    if not mn:
        raise ValueError("internalField not found")

    n, body = extract_foam_list(txt, mn.end())
    vals = re.findall(r"[-+0-9.eE]+", body)

    if n != n_cells:
        raise ValueError(f"Field size {n} != nCells {n_cells}")

    return np.array(vals[:n], float)


# -------------------------------------------------
# Mesh handling
# -------------------------------------------------

def compute_cell_centers(case: Path) -> np.ndarray:
    poly = case / "constant" / "polyMesh"

    points = parse_points(poly / "points")
    faces = parse_faces(poly / "faces")
    owner = parse_int_list(poly / "owner")
    neigh = parse_int_list(poly / "neighbour")

    n_internal = parse_boundary_startfaces(poly / "boundary")
    n_cells = max(max(owner), max(neigh)) + 1

    cell_pts = [set() for _ in range(n_cells)]

    for i, f in enumerate(faces):
        cell_pts[owner[i]].update(f)
        if i < n_internal:
            cell_pts[neigh[i]].update(f)

    centers = np.zeros((n_cells, 3))
    for c in range(n_cells):
        centers[c] = points[list(cell_pts[c])].mean(axis=0)

    return centers


# -------------------------------------------------
# Averaging logic
# -------------------------------------------------

def group_by_x(x: np.ndarray, tol: float):
    order = np.argsort(x)
    groups = []
    start = 0
    for i in range(1, len(x)):
        if abs(x[order[i]] - x[order[start]]) > tol:
            groups.append(order[start:i])
            start = i
    groups.append(order[start:])
    return groups


def avg_std_by_x(centers, field, tol):
    x = centers[:, 0]
    groups = group_by_x(x, tol)

    x_out = []
    mean_out = []
    std_out = []

    for g in groups:
        x_out.append(x[g].mean())
        mean_out.append(field[g].mean())
        std_out.append(field[g].std(ddof=0))

    return np.array(x_out), np.array(mean_out), np.array(std_out)


# -------------------------------------------------
# Main
# -------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("time", help="Time directory")
    ap.add_argument("--case", default=".")
    args = ap.parse_args()

    case = Path(args.case).resolve()
    time = args.time
    tdir = case / time

    centers = compute_cell_centers(case)
    n_cells = centers.shape[0]

    x = centers[:, 0]
    tol = max(1e-12, 1e-9 * (x.max() - x.min()))

    profiles: Dict[str, Dict[str, np.ndarray]] = {}

    for fld in FIELDS:
        fpath = tdir / fld
        if not fpath.exists():
            print(f"WARNING: field '{fld}' not found at time {time}")
            profiles[fld] = None
            continue

        data = parse_internal_field(fpath, n_cells)
        xx, m, s = avg_std_by_x(centers, data, tol)
        profiles[fld] = {"mean": m, "std": s}

    outdir = case / OUTPUT_DIR
    outdir.mkdir(exist_ok=True)

    outfile = outdir / f"avgs_{time}.tsv"
    with outfile.open("w") as f:
        header = ["x"]
        for fld in FIELDS:
            header += [f"avg_{fld}", f"std_{fld}"]
        f.write("\t".join(header) + "\n")

        for i in range(len(xx)):
            row = [FLOAT_FMT.format(xx[i])]
            for fld in FIELDS:
                if profiles[fld] is None:
                    row += ["nan", "nan"]
                else:
                    row += [
                        FLOAT_FMT.format(profiles[fld]["mean"][i]),
                        FLOAT_FMT.format(profiles[fld]["std"][i]),
                    ]
            f.write("\t".join(row) + "\n")

    print(f"Wrote {outfile}")


if __name__ == "__main__":
    main()
