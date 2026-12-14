

import argparse
import csv
import json
import math
import os
import socket
import sqlite3
import sys
import threading
import time
import urllib.parse
import webbrowser
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any, Dict, List, Optional, Tuple

try:
    from flask import Flask, Response, jsonify, request
except ImportError:
    Flask = None

app = Flask(__name__) if Flask else None

COULOMB_CONSTANT = 332.0637  # (kcal * Angstrom) / (mol * e^2)
DB_PATH = os.environ.get(
    "MM_DB_PATH",
    os.path.join(os.path.expanduser("~"), "mm_energy_history.db"),
)


# =====================================================================
#  1. SQLITE DATABASE LAYER
# =====================================================================
def db() -> sqlite3.Connection:
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def init_db() -> None:
    with db() as conn:
        conn.execute(
            """CREATE TABLE IF NOT EXISTS history (
                   id            INTEGER PRIMARY KEY AUTOINCREMENT,
                   molecule_id   TEXT,
                   molecule_name TEXT,
                   formula       TEXT,
                   atom_count    INTEGER DEFAULT 3,
                   e_stretch     REAL,
                   e_bend        REAL,
                   e_torsion     REAL,
                   e_vdw         REAL,
                   e_elec        REAL,
                   e_total       REAL,
                   level         TEXT,
                   verdict       TEXT,
                   zmatrix_text  TEXT,
                   checked_at    TEXT
               )"""
        )


# =====================================================================
#  2. FORCE FIELD PARAMETERS & MACROMOLECULE GENERATORS
# =====================================================================
ATOM_PARAMS: Dict[str, Dict[str, Any]] = {
    "H":  {"name": "Hydrogen",   "mass": 1.008,  "epsilon": 0.030, "sigma": 2.50, "q_default": 0.15,  "chi": 2.20, "cov": 0.31},
    "B":  {"name": "Boron",      "mass": 10.810, "epsilon": 0.095, "sigma": 3.58, "q_default": 0.30,  "chi": 2.04, "cov": 0.84},
    "C":  {"name": "Carbon",     "mass": 12.011, "epsilon": 0.105, "sigma": 3.55, "q_default": -0.12, "chi": 2.55, "cov": 0.76},
    "N":  {"name": "Nitrogen",   "mass": 14.007, "epsilon": 0.170, "sigma": 3.25, "q_default": -0.60, "chi": 3.04, "cov": 0.71},
    "O":  {"name": "Oxygen",     "mass": 15.999, "epsilon": 0.152, "sigma": 3.15, "q_default": -0.51, "chi": 3.44, "cov": 0.66},
    "F":  {"name": "Fluorine",   "mass": 18.998, "epsilon": 0.061, "sigma": 2.95, "q_default": -0.35, "chi": 3.98, "cov": 0.57},
    "Si": {"name": "Silicon",    "mass": 28.085, "epsilon": 0.310, "sigma": 3.80, "q_default": 0.40,  "chi": 1.90, "cov": 1.11},
    "P":  {"name": "Phosphorus", "mass": 30.974, "epsilon": 0.200, "sigma": 3.74, "q_default": 0.25,  "chi": 2.19, "cov": 1.07},
    "S":  {"name": "Sulfur",     "mass": 32.060, "epsilon": 0.250, "sigma": 3.55, "q_default": -0.36, "chi": 2.58, "cov": 1.05},
    "Cl": {"name": "Chlorine",   "mass": 35.450, "epsilon": 0.265, "sigma": 3.40, "q_default": -0.25, "chi": 3.16, "cov": 1.02},
    "Br": {"name": "Bromine",    "mass": 79.904, "epsilon": 0.320, "sigma": 3.55, "q_default": -0.20, "chi": 2.96, "cov": 1.20},
    "I":  {"name": "Iodine",     "mass": 126.90, "epsilon": 0.400, "sigma": 3.70, "q_default": -0.15, "chi": 2.66, "cov": 1.39},
}

BOND_PARAMS: Dict[str, Tuple[float, float]] = {
    "H-H": (510.0, 0.74),
    "H-O": (553.0, 0.97),
    "H-O_H2O2": (545.0, 0.95),
    "O-O": (380.0, 1.47),
    "H-N": (434.0, 1.01),
    "C-O_CO2": (1140.0, 1.16),
    "C-O": (970.0, 1.21),
    "C-H": (340.0, 1.09),
    "C-H_HCHO": (340.0, 1.10),
    "C-C": (310.0, 1.53),
    "C-N": (337.0, 1.47),
    "N-N": (350.0, 1.45),
    "H-S": (275.0, 1.34),
    "C-S": (250.0, 1.81),
    "H-P": (260.0, 1.42),
    "F-H": (695.0, 0.92),
    "Cl-H": (370.0, 1.27),
    "C-F": (367.0, 1.38),
    "C-Cl": (265.0, 1.78),
    "Br-C": (230.0, 1.94),
}

ANGLE_PARAMS: Dict[str, Tuple[float, float]] = {
    "H-O-H": (100.0, 104.5),
    "O-O-H": (85.0, 94.8),
    "H-O-O": (85.0, 94.8),
    "H-N-H": (75.0, 107.0),
    "O-C-O": (115.0, 180.0),
    "H-C-O": (70.0, 121.8),
    "O-C-H": (70.0, 121.8),
    "H-C-H": (50.0, 109.5),
    "H-C-H_HCHO": (50.0, 116.4),
    "C-O-H": (55.0, 108.5),
    "H-O-C": (55.0, 108.5),
    "H-C-C": (50.0, 109.5),
    "C-C-H": (50.0, 109.5),
    "C-C-C": (63.0, 111.5),
    "C-N-C": (70.0, 121.0),
    "N-C-C": (70.0, 111.0),
    "C-C-N": (70.0, 111.0),
    "O-C-N": (80.0, 122.5),
    "N-C-O": (80.0, 122.5),
    "H-S-H": (65.0, 92.1),
    "H-P-H": (62.0, 93.5),
}

TORSION_PARAMS: Dict[str, Tuple[float, int, float]] = {
    "H2O2": (2.80, 2, 51.0),
    "H-O-O-H": (2.80, 2, 51.0),
    "HCHO": (4.50, 2, 180.0),
    "NH3": (1.60, 3, 180.0),
    "H-C-C-H": (2.90, 3, 0.0),
    "C-C-C-C": (3.40, 3, 0.0),
    "H-C-O-H": (1.40, 3, 0.0),
}


def generate_alkane_zmatrix(n_carbons: int, backbone_dihedral: float = 180.0) -> str:
    n = max(2, min(220, int(n_carbons)))
    lines = ["C", "C 1 1.5300"]
    if n >= 3:
        lines.append("C 2 1.5300 1 111.50")
    for c in range(4, n + 1):
        lines.append(f"C {c - 1} 1.5300 {c - 2} 111.50 {c - 3} {backbone_dihedral:.2f}")

    if n >= 3:
        lines.append("H 1 1.0900 2 109.50 3 180.00")
        lines.append("H 1 1.0900 2 109.50 3 60.00")
        lines.append("H 1 1.0900 2 109.50 3 -60.00")
    else:
        h1 = len(lines) + 1
        lines.append("H 1 1.0900 2 109.50")
        lines.append(f"H 1 1.0900 2 109.50 {h1} 120.00")
        lines.append(f"H 1 1.0900 2 109.50 {h1} -120.00")

    for c in range(2, n):
        lines.append(f"H {c} 1.0900 {c - 1} 109.50 {c + 1} 121.50")
        lines.append(f"H {c} 1.0900 {c - 1} 109.50 {c + 1} -121.50")

    if n >= 3:
        lines.append(f"H {n} 1.0900 {n - 1} 109.50 {n - 2} 180.00")
        lines.append(f"H {n} 1.0900 {n - 1} 109.50 {n - 2} 60.00")
        lines.append(f"H {n} 1.0900 {n - 1} 109.50 {n - 2} -60.00")
    else:
        lines.append("H 2 1.0900 1 109.50 3 180.00")
        lines.append("H 2 1.0900 1 109.50 3 60.00")
        lines.append("H 2 1.0900 1 109.50 3 -60.00")
    return "\n".join(lines)


def generate_polyalanine_helix_zmatrix(n_residues: int) -> str:
    res_count = max(2, min(65, int(n_residues)))
    lines: List[str] = []
    n_bb = 3 * res_count
    phi_deg, psi_deg, omega_deg = -57.8, -47.0, 180.0

    for r in range(res_count):
        n_idx = 3 * r + 1
        ca_idx = 3 * r + 2
        if r == 0:
            lines.append("N")
            lines.append("C 1 1.4580")
            lines.append("C 2 1.5250 1 111.00")
        else:
            prev_n, prev_ca, prev_c = 3 * (r - 1) + 1, 3 * (r - 1) + 2, 3 * (r - 1) + 3
            lines.append(f"N {prev_c} 1.3290 {prev_ca} 116.20 {prev_n} {psi_deg:.2f}")
            lines.append(f"C {n_idx} 1.4580 {prev_c} 121.70 {prev_ca} {omega_deg:.2f}")
            lines.append(f"C {ca_idx} 1.5250 {n_idx} 111.00 {prev_c} {phi_deg:.2f}")

    for r in range(res_count):
        n_idx, ca_idx, c_idx = 3 * r + 1, 3 * r + 2, 3 * r + 3
        if r == 0:
            lines.append(f"H {n_idx} 1.0100 {ca_idx} 109.50 {c_idx} 180.00")
            lines.append(f"H {n_idx} 1.0100 {ca_idx} 109.50 {c_idx} 60.00")
        else:
            prev_c = 3 * (r - 1) + 3
            lines.append(f"H {n_idx} 1.0100 {prev_c} 120.00 {ca_idx} 180.00")

        lines.append(f"H {ca_idx} 1.0900 {n_idx} 109.50 {c_idx} 120.00")
        cb_idx = len(lines) + 1
        lines.append(f"C {ca_idx} 1.5300 {n_idx} 110.50 {c_idx} -120.00")
        lines.append(f"H {cb_idx} 1.0900 {ca_idx} 109.50 {n_idx} 180.00")
        lines.append(f"H {cb_idx} 1.0900 {ca_idx} 109.50 {n_idx} 60.00")
        lines.append(f"H {cb_idx} 1.0900 {ca_idx} 109.50 {n_idx} -60.00")

        next_ref = 3 * (r + 1) + 1 if r < res_count - 1 else n_idx
        lines.append(f"O {c_idx} 1.2310 {ca_idx} 120.80 {next_ref} {0.0 if r == res_count - 1 else 180.0:.2f}")

    last_c, last_ca, last_n = n_bb, n_bb - 1, n_bb - 2
    oh_idx = len(lines) + 1
    lines.append(f"O {last_c} 1.3500 {last_ca} 112.00 {last_n} 180.00")
    lines.append(f"H {oh_idx} 0.9700 {last_c} 108.50 {last_ca} 180.00")
    return "\n".join(lines)


def generate_peg_zmatrix(n_units: int) -> str:
    units = max(2, min(90, int(n_units)))
    lines = ["O", "C 1 1.4300", "C 2 1.5200 1 109.50"]
    backbone_els = ["O", "C", "C"]
    for _ in range(1, units):
        prev_c2 = len(lines)
        prev_c1 = prev_c2 - 1
        prev_o = prev_c2 - 2
        o_idx = len(lines) + 1
        lines.append(f"O {prev_c2} 1.4300 {prev_c1} 109.50 {prev_o} 180.00")
        backbone_els.append("O")
        c1_idx = len(lines) + 1
        lines.append(f"C {o_idx} 1.4300 {prev_c2} 112.00 {prev_c1} 180.00")
        backbone_els.append("C")
        lines.append(f"C {c1_idx} 1.5200 {o_idx} 109.50 {prev_c2} 70.00")
        backbone_els.append("C")

    last_c = len(lines)
    end_o = len(lines) + 1
    lines.append(f"O {last_c} 1.4300 {last_c - 1} 109.50 {last_c - 2} 180.00")
    backbone_els.append("O")

    lines.append("H 1 0.9700 2 108.50 3 180.00")
    for b in range(2, end_o):
        if backbone_els[b - 1] == "C":
            lines.append(f"H {b} 1.0900 {b - 1} 109.50 {b + 1} 121.50")
            lines.append(f"H {b} 1.0900 {b - 1} 109.50 {b + 1} -121.50")
    lines.append(f"H {end_o} 0.9700 {end_o - 1} 108.50 {end_o - 2} 180.00")
    return "\n".join(lines)


def generate_ptfe_zmatrix(n_carbons: int) -> str:
    n = max(2, min(200, int(n_carbons)))
    lines = ["C", "C 1 1.5400"]
    if n >= 3:
        lines.append("C 2 1.5400 1 114.60")
    for c in range(4, n + 1):
        lines.append(f"C {c - 1} 1.5400 {c - 2} 114.60 {c - 3} 166.00")
    lines.append("F 1 1.3800 2 109.50 3 180.00")
    lines.append("F 1 1.3800 2 109.50 3 60.00")
    lines.append("F 1 1.3800 2 109.50 3 -60.00")
    for c in range(2, n):
        lines.append(f"F {c} 1.3800 {c - 1} 109.50 {c + 1} 121.50")
        lines.append(f"F {c} 1.3800 {c - 1} 109.50 {c + 1} -121.50")
    lines.append(f"F {n} 1.3800 {n - 1} 109.50 {n - 2} 180.00")
    lines.append(f"F {n} 1.3800 {n - 1} 109.50 {n - 2} 60.00")
    lines.append(f"F {n} 1.3800 {n - 1} 109.50 {n - 2} -60.00")
    return "\n".join(lines)


PRESET_MOLECULES: Dict[str, Dict[str, Any]] = {
    "H2O2": {
        "name": "Hydrogen Peroxide (H2O2)",
        "charges": [-0.42, -0.42, 0.42, 0.42],
        "zmatrix": "O\nO 1 1.47\nH 1 0.95 2 94.8\nH 2 0.95 1 94.8 3 111.5",
    },
    "H2O": {
        "name": "Water (H2O)",
        "charges": [-0.834, 0.417, 0.417],
        "zmatrix": "O\nH 1 0.97\nH 1 0.97 2 104.5",
    },
    "NH3": {
        "name": "Ammonia (NH3)",
        "charges": [-0.84, 0.28, 0.28, 0.28],
        "zmatrix": "N\nH 1 1.01\nH 1 1.01 2 107.0\nH 1 1.01 2 107.0 3 120.0",
    },
    "CO2": {
        "name": "Carbon Dioxide (CO2)",
        "charges": [0.70, -0.35, -0.35],
        "zmatrix": "C\nO 1 1.16\nO 1 1.16 2 180.0",
    },
    "HCHO": {
        "name": "Formaldehyde (HCHO)",
        "charges": [0.45, -0.45, 0.00, 0.00],
        "zmatrix": "C\nO 1 1.21\nH 1 1.10 2 121.8\nH 1 1.10 2 121.8 3 180.0",
    },
    "H2": {
        "name": "Hydrogen (H2)",
        "charges": [0.0, 0.0],
        "zmatrix": "H\nH 1 0.74",
    },
    "CH4": {
        "name": "Methane (CH4)",
        "charges": [-0.48, 0.12, 0.12, 0.12, 0.12],
        "zmatrix": "C\nH 1 1.09\nH 1 1.09 2 109.47\nH 1 1.09 2 109.47 3 120.0\nH 1 1.09 2 109.47 3 -120.0",
    },
    "C2H6": {
        "name": "Ethane (C2H6)",
        "charges": [-0.36, -0.36, 0.12, 0.12, 0.12, 0.12, 0.12, 0.12],
        "zmatrix": "C\nC 1 1.53\nH 1 1.09 2 109.5\nH 1 1.09 2 109.5 3 120.0\nH 1 1.09 2 109.5 3 -120.0\nH 2 1.09 1 109.5 3 60.0\nH 2 1.09 1 109.5 3 180.0\nH 2 1.09 1 109.5 3 -60.0",
    },
}

MACROMOLECULE_PRESETS: Dict[str, Dict[str, Any]] = {
    "C40H82": {
        "name": "Polyethylene Alkane n-C40H82 (122 Atoms)",
        "zmatrix": generate_alkane_zmatrix(40, 180.0),
    },
    "ALA15": {
        "name": "Polyalanine alpha-Helix (Ala)15 (153 Atoms)",
        "zmatrix": generate_polyalanine_helix_zmatrix(15),
    },
    "PEG30": {
        "name": "Polyethylene Glycol PEG-30 (213 Atoms)",
        "zmatrix": generate_peg_zmatrix(30),
    },
    "C100H202": {
        "name": "Polyethylene Chain n-C100H202 (302 Atoms)",
        "zmatrix": generate_alkane_zmatrix(100, 180.0),
    },
    "ALA35": {
        "name": "Polyalanine alpha-Helix (Ala)35 (353 Atoms)",
        "zmatrix": generate_polyalanine_helix_zmatrix(35),
    },
    "C160H322": {
        "name": "Ultra-Long Polyethylene n-C160H322 (482 Atoms)",
        "zmatrix": generate_alkane_zmatrix(160, 180.0),
    },
}


# =====================================================================
#  3. Z-MATRIX (NeRF) & 5-TERM FORCE FIELD ENGINE
# =====================================================================
def vec_sub(a: List[float], b: List[float]) -> List[float]:
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def vec_dot(a: List[float], b: List[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vec_cross(a: List[float], b: List[float]) -> List[float]:
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def vec_norm(a: List[float]) -> float:
    return math.sqrt(vec_dot(a, a))


def vec_normalize(a: List[float]) -> List[float]:
    length = vec_norm(a)
    if length < 1e-12:
        return [0.0, 0.0, 0.0]
    return [a[0] / length, a[1] / length, a[2] / length]


def estimate_partial_charges(rows: List[Dict[str, Any]]) -> List[float]:
    charges = [0.0] * len(rows)
    for i in range(1, len(rows)):
        b_idx = (rows[i].get("bond_atom") or 1) - 1
        if 0 <= b_idx < len(rows):
            el_a = rows[b_idx]["element"]
            el_b = rows[i]["element"]
            chi_a = ATOM_PARAMS.get(el_a, ATOM_PARAMS["C"])["chi"]
            chi_b = ATOM_PARAMS.get(el_b, ATOM_PARAMS["C"])["chi"]
            dq = 0.18 * (chi_b - chi_a)
            charges[b_idx] += dq
            charges[i] -= dq
    return [round(c, 4) for c in charges]


def compute_hill_formula(rows: List[Dict[str, Any]]) -> str:
    counts: Dict[str, int] = {}
    for r in rows:
        el = r["element"]
        counts[el] = counts.get(el, 0) + 1
    els = list(counts.keys())
    ordered: List[str] = []
    if "C" in counts:
        ordered.append("C")
        if "H" in counts:
            ordered.append("H")
        for e in sorted(x for x in els if x not in ("C", "H")):
            ordered.append(e)
    else:
        ordered = sorted(els)
    return "".join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in ordered)


def parse_zmatrix(zmatrix_str: str, molecule_id: str = "CUSTOM") -> List[Dict[str, Any]]:
    raw_lines = [
        line.strip()
        for line in zmatrix_str.strip().splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    if len(raw_lines) < 2:
        raise ValueError("Z-matrix must contain at least 2 atoms.")

    preset = PRESET_MOLECULES.get(molecule_id)
    charges = preset["charges"] if preset else []

    rows: List[Dict[str, Any]] = []
    for idx, line in enumerate(raw_lines):
        tokens = line.replace(",", " ").split()
        element = tokens[0].capitalize()
        row: Dict[str, Any] = {
            "atom_index": idx + 1,
            "element": element,
            "charge": charges[idx] if idx < len(charges) else None,
        }
        if idx >= 1:
            row["bond_atom"] = int(tokens[1])
            row["bond_length"] = float(tokens[2])
        if idx >= 2:
            row["angle_atom"] = int(tokens[3])
            row["bond_angle"] = float(tokens[4])
        if idx >= 3:
            row["dihedral_atom"] = int(tokens[5]) if len(tokens) >= 6 else 1
            row["dihedral_angle"] = float(tokens[6]) if len(tokens) >= 7 else 180.0
        rows.append(row)

    if any(r["charge"] is None for r in rows):
        auto_q = estimate_partial_charges(rows)
        for idx, r in enumerate(rows):
            if r["charge"] is None:
                r["charge"] = auto_q[idx]
    return rows


def format_zmatrix_rows(rows: List[Dict[str, Any]]) -> str:
    lines: List[str] = []
    for i, r in enumerate(rows):
        if i == 0:
            lines.append(f"{r['element']}")
        elif i == 1:
            lines.append(f"{r['element']}  {r['bond_atom']}  {r['bond_length']:.4f}")
        elif i == 2:
            lines.append(f"{r['element']}  {r['bond_atom']}  {r['bond_length']:.4f}  {r['angle_atom']}  {r['bond_angle']:.2f}")
        else:
            lines.append(
                f"{r['element']}  {r['bond_atom']}  {r['bond_length']:.4f}  {r['angle_atom']}  {r['bond_angle']:.2f}  {r['dihedral_atom']}  {r['dihedral_angle']:.2f}"
            )
    return "\n".join(lines)


def zmatrix_to_cartesian(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    coords: List[Dict[str, Any]] = []
    for idx, row in enumerate(rows):
        el = row["element"]
        p = ATOM_PARAMS.get(el, ATOM_PARAMS["C"])
        q = row["charge"] if row.get("charge") is not None else p["q_default"]

        if idx == 0:
            xyz = [0.0, 0.0, 0.0]
        elif idx == 1:
            r = row["bond_length"]
            xyz = [0.0, 0.0, r]
        elif idx == 2:
            b_idx = row["bond_atom"] - 1
            a_idx = row["angle_atom"] - 1
            r = row["bond_length"]
            theta = math.radians(row["bond_angle"])

            pos_b = coords[b_idx]["xyz"]
            pos_a = coords[a_idx]["xyz"]
            v_ba = vec_normalize(vec_sub(pos_a, pos_b))

            ref = [1.0, 0.0, 0.0] if abs(v_ba[0]) < 0.9 else [0.0, 1.0, 0.0]
            perp = vec_normalize(vec_cross(v_ba, ref))
            xyz = [
                pos_b[0] + r * (math.cos(theta) * v_ba[0] + math.sin(theta) * perp[0]),
                pos_b[1] + r * (math.cos(theta) * v_ba[1] + math.sin(theta) * perp[1]),
                pos_b[2] + r * (math.cos(theta) * v_ba[2] + math.sin(theta) * perp[2]),
            ]
        else:
            b_idx = row["bond_atom"] - 1
            a_idx = row["angle_atom"] - 1
            d_idx = row["dihedral_atom"] - 1
            r = row["bond_length"]
            theta = math.radians(row["bond_angle"])
            phi = math.radians(row["dihedral_angle"])

            pos_c = coords[b_idx]["xyz"]
            pos_b = coords[a_idx]["xyz"]
            pos_a = coords[d_idx]["xyz"]

            u_bc = vec_normalize(vec_sub(pos_c, pos_b))
            u_ab = vec_normalize(vec_sub(pos_b, pos_a))
            n_vec = vec_cross(u_ab, u_bc)
            if vec_norm(n_vec) < 1e-8:
                fallback = [1.0, 0.0, 0.0] if abs(u_bc[0]) < 0.9 else [0.0, 1.0, 0.0]
                n_vec = vec_normalize(vec_cross(u_bc, fallback))
            else:
                n_vec = vec_normalize(n_vec)
            m_vec = vec_normalize(vec_cross(n_vec, u_bc))

            dx = -r * math.cos(theta)
            dy = r * math.sin(theta) * math.cos(phi)
            dz = r * math.sin(theta) * math.sin(phi)

            xyz = [
                pos_c[0] + dx * u_bc[0] + dy * m_vec[0] + dz * n_vec[0],
                pos_c[1] + dx * u_bc[1] + dy * m_vec[1] + dz * n_vec[1],
                pos_c[2] + dx * u_bc[2] + dy * m_vec[2] + dz * n_vec[2],
            ]

        coords.append({
            "atom_index": idx + 1,
            "element": el,
            "xyz": xyz,
            "charge": q,
            "epsilon": p["epsilon"],
            "sigma": p["sigma"],
        })
    return coords


def calc_bond_stretch(r: float, k_r: float, r0: float) -> float:
    return 0.5 * k_r * ((r - r0) ** 2)


def calc_angle_bend(theta_rad: float, k_theta: float, theta0_rad: float) -> float:
    return 0.5 * k_theta * ((theta_rad - theta0_rad) ** 2)


def calc_dihedral_torsion(phi_rad: float, v_n: float, n: int, delta_rad: float) -> float:
    return 0.5 * v_n * (1.0 + math.cos(n * phi_rad - delta_rad))


def calc_van_der_waals_lj(r: float, epsilon: float, sigma: float) -> float:
    safe_r = max(r, 0.35)
    sr6 = (sigma / safe_r) ** 6
    return 4.0 * epsilon * (sr6 * sr6 - sr6)


def calc_electrostatic_coulomb(r: float, q_i: float, q_j: float) -> float:
    safe_r = max(r, 0.35)
    return COULOMB_CONSTANT * (q_i * q_j) / safe_r


def get_bond_param(el1: str, el2: str, molecule_id: str = "CUSTOM", dist: float = 1.43) -> Tuple[float, float]:
    pair = "-".join(sorted([el1, el2]))
    if molecule_id == "H2O2" and pair == "H-O":
        return BOND_PARAMS["H-O_H2O2"]
    if molecule_id == "CO2" and pair == "C-O":
        return BOND_PARAMS["C-O_CO2"]
    if molecule_id == "HCHO" and pair == "C-H":
        return BOND_PARAMS["C-H_HCHO"]
    if pair == "C-O":
        if molecule_id == "HCHO" or dist < 1.30:
            return (970.0, 1.21)
        return (320.0, 1.43)
    if pair in BOND_PARAMS:
        return BOND_PARAMS[pair]
    r_a = ATOM_PARAMS.get(el1, ATOM_PARAMS["C"])["cov"]
    r_b = ATOM_PARAMS.get(el2, ATOM_PARAMS["C"])["cov"]
    return (350.0, round(r_a + r_b, 2))


def get_angle_param(el1: str, el_v: str, el3: str, molecule_id: str = "CUSTOM") -> Tuple[float, float]:
    if molecule_id == "HCHO" and el_v == "C" and el1 == "H" and el3 == "H":
        return ANGLE_PARAMS["H-C-H_HCHO"]
    key = f"{el1}-{el_v}-{el3}"
    if key in ANGLE_PARAMS:
        return ANGLE_PARAMS[key]
    if el_v in ("O", "S"):
        return (85.0, 104.5)
    if el_v == "N":
        return (75.0, 107.0)
    return (60.0, 109.5)


def get_torsion_param(el1: str, el2: str, el3: str, el4: str, molecule_id: str = "CUSTOM") -> Tuple[float, int, float]:
    if molecule_id in TORSION_PARAMS:
        return TORSION_PARAMS[molecule_id]
    seq = f"{el1}-{el2}-{el3}-{el4}"
    rev = f"{el4}-{el3}-{el2}-{el1}"
    if seq in TORSION_PARAMS:
        return TORSION_PARAMS[seq]
    if rev in TORSION_PARAMS:
        return TORSION_PARAMS[rev]
    return (1.50, 3, 0.0)


def evaluate_molecule(
    zmatrix_str: Optional[str] = None,
    molecule_id: str = "H2O2",
    molecule_name: Optional[str] = None,
    rows_input: Optional[List[Dict[str, Any]]] = None,
    fast_mode: bool = False,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    if rows_input is not None:
        rows = rows_input
    elif zmatrix_str is not None:
        rows = parse_zmatrix(zmatrix_str, molecule_id)
    elif molecule_id in PRESET_MOLECULES:
        rows = parse_zmatrix(PRESET_MOLECULES[molecule_id]["zmatrix"], molecule_id)
    elif molecule_id in MACROMOLECULE_PRESETS:
        rows = parse_zmatrix(MACROMOLECULE_PRESETS[molecule_id]["zmatrix"], molecule_id)
    else:
        raise ValueError("Provide a valid Z-matrix or select a preset molecule.")

    atoms = zmatrix_to_cartesian(rows)
    n_atoms = len(atoms)
    formula = compute_hill_formula(rows)

    adj: Dict[int, List[int]] = {i + 1: [] for i in range(n_atoms)}
    e_stretch = 0.0
    bonds_detail: List[Dict[str, Any]] = []

    for i in range(1, n_atoms):
        a1 = rows[i]["bond_atom"]
        a2 = i + 1
        adj[a1].append(a2)
        adj[a2].append(a1)

        p1, p2 = atoms[a1 - 1], atoms[a2 - 1]
        dx = p1["xyz"][0] - p2["xyz"][0]
        dy = p1["xyz"][1] - p2["xyz"][1]
        dz = p1["xyz"][2] - p2["xyz"][2]
        dist = math.sqrt(dx * dx + dy * dy + dz * dz)

        k_r, r0 = get_bond_param(p1["element"], p2["element"], molecule_id, dist)
        e_b = calc_bond_stretch(dist, k_r, r0)
        e_stretch += e_b
        if not fast_mode and len(bonds_detail) < 200:
            bonds_detail.append({
                "label": f"{p1['element']}{a1}-{p2['element']}{a2}",
                "r": round(dist, 4),
                "r0": r0,
                "k_r": k_r,
                "energy": round(e_b, 5),
            })

    e_bend = 0.0
    angles_detail: List[Dict[str, Any]] = []
    total_angles = 0
    for vertex in range(1, n_atoms + 1):
        nbrs = sorted(adj[vertex])
        if len(nbrs) < 2:
            continue
        pv = atoms[vertex - 1]
        vx, vy, vz = pv["xyz"]
        for idx1 in range(len(nbrs)):
            for idx2 in range(idx1 + 1, len(nbrs)):
                total_angles += 1
                a1, a3 = nbrs[idx1], nbrs[idx2]
                p1, p3 = atoms[a1 - 1], atoms[a3 - 1]
                v1 = vec_normalize([p1["xyz"][0] - vx, p1["xyz"][1] - vy, p1["xyz"][2] - vz])
                v2 = vec_normalize([p3["xyz"][0] - vx, p3["xyz"][1] - vy, p3["xyz"][2] - vz])
                cos_val = max(-1.0, min(1.0, vec_dot(v1, v2)))
                theta_rad = math.acos(cos_val)
                theta_deg = math.degrees(theta_rad)
                k_theta, theta0_deg = get_angle_param(p1["element"], pv["element"], p3["element"], molecule_id)
                e_a = calc_angle_bend(theta_rad, k_theta, math.radians(theta0_deg))
                e_bend += e_a
                if not fast_mode and len(angles_detail) < 200:
                    angles_detail.append({
                        "label": f"{p1['element']}{a1}-{pv['element']}{vertex}-{p3['element']}{a3}",
                        "theta": round(theta_deg, 2),
                        "theta0": theta0_deg,
                        "k_theta": k_theta,
                        "energy": round(e_a, 5),
                    })

    e_torsion = 0.0
    torsions_detail: List[Dict[str, Any]] = []
    total_torsions = 0
    for i in range(3, n_atoms):
        total_torsions += 1
        row = rows[i]
        a4 = i + 1
        a3 = row["bond_atom"]
        a2 = row["angle_atom"]
        a1 = row["dihedral_atom"]
        p1, p2, p3, p4 = atoms[a1 - 1], atoms[a2 - 1], atoms[a3 - 1], atoms[a4 - 1]
        phi_deg = row["dihedral_angle"]
        v_n, mult_n, delta_deg = get_torsion_param(
            p1["element"], p2["element"], p3["element"], p4["element"], molecule_id
        )
        e_t = calc_dihedral_torsion(math.radians(phi_deg), v_n, mult_n, math.radians(delta_deg))
        e_torsion += e_t
        if not fast_mode and len(torsions_detail) < 200:
            torsions_detail.append({
                "label": f"{p1['element']}{a1}-{p2['element']}{a2}-{p3['element']}{a3}-{p4['element']}{a4}",
                "phi": round(phi_deg, 2),
                "Vn": v_n,
                "n": mult_n,
                "energy": round(e_t, 5),
            })

    excluded: List[set] = [set() for _ in range(n_atoms + 1)]
    for u in range(1, n_atoms + 1):
        excluded[u].add(u)
        for v in adj[u]:
            excluded[u].add(v)
            for w in adj[v]:
                excluded[u].add(w)

    xs = [a["xyz"][0] for a in atoms]
    ys = [a["xyz"][1] for a in atoms]
    zs = [a["xyz"][2] for a in atoms]
    qs = [a["charge"] for a in atoms]
    eps_arr = [a["epsilon"] for a in atoms]
    sig_arr = [a["sigma"] for a in atoms]

    e_vdw = 0.0
    e_elec = 0.0
    nonbonded_detail: List[Dict[str, Any]] = []
    total_nonbonded = 0

    for i in range(n_atoms):
        xi, yi, zi = xs[i], ys[i], zs[i]
        qi, epsi, sigi = qs[i], eps_arr[i], sig_arr[i]
        excl_i = excluded[i + 1]
        for j in range(i + 1, n_atoms):
            if (j + 1) in excl_i:
                continue
            total_nonbonded += 1
            dx = xi - xs[j]
            dy = yi - ys[j]
            dz = zi - zs[j]
            dist = math.sqrt(dx * dx + dy * dy + dz * dz)
            safe_r = dist if dist >= 0.35 else 0.35

            eps_ij = math.sqrt(epsi * eps_arr[j])
            sig_ij = 0.5 * (sigi + sig_arr[j])
            sr = sig_ij / safe_r
            sr2 = sr * sr
            sr6 = sr2 * sr2 * sr2
            vdw_val = 4.0 * eps_ij * (sr6 * sr6 - sr6)
            elec_val = COULOMB_CONSTANT * (qi * qs[j]) / safe_r

            e_vdw += vdw_val
            e_elec += elec_val

            if not fast_mode and len(nonbonded_detail) < 120:
                nonbonded_detail.append({
                    "label": f"{atoms[i]['element']}{i+1}...{atoms[j]['element']}{j+1}",
                    "r": round(dist, 4),
                    "vdw": round(vdw_val, 5),
                    "elec": round(elec_val, 5),
                    "total": round(vdw_val + elec_val, 5),
                })

    e_total = e_stretch + e_bend + e_torsion + e_vdw + e_elec
    dt_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    resolved_name = (
        molecule_name
        or (PRESET_MOLECULES[molecule_id]["name"] if molecule_id in PRESET_MOLECULES else None)
        or (MACROMOLECULE_PRESETS[molecule_id]["name"] if molecule_id in MACROMOLECULE_PRESETS else None)
        or f"Custom Molecule ({formula})"
    )

    covalent_strain = e_stretch + e_bend
    strain_per_atom = covalent_strain / max(1, n_atoms)
    if strain_per_atom < 0.35 and e_vdw < 15.0:
        level = "good"
        verdict = "Equilibrium State"
    elif strain_per_atom < 2.5 and e_vdw < 80.0:
        level = "ok"
        verdict = "Moderate Strain"
    else:
        level = "bad"
        verdict = "High Steric Strain"

    xyz_lines = [str(n_atoms), f"{resolved_name} | E_total = {e_total:.4f} kcal/mol"]
    for a in atoms:
        x, y, z = a["xyz"]
        xyz_lines.append(f"{a['element']:2s}  {x:12.6f}  {y:12.6f}  {z:12.6f}")

    return {
        "molecule_id": molecule_id,
        "molecule_name": resolved_name,
        "formula": formula,
        "level": level,
        "verdict": verdict,
        "e_stretch": round(e_stretch, 6),
        "e_bend": round(e_bend, 6),
        "e_torsion": round(e_torsion, 6),
        "e_vdw": round(e_vdw, 6),
        "e_elec": round(e_elec, 6),
        "e_total": round(e_total, 6),
        "compute_time_ms": dt_ms,
        "total_counts": {
            "atoms": n_atoms,
            "bonds": n_atoms - 1,
            "angles": total_angles,
            "torsions": total_torsions,
            "non_bonded": total_nonbonded,
        },
        "atoms": atoms if not fast_mode else [],
        "bonds_detail": bonds_detail,
        "angles_detail": angles_detail,
        "torsions_detail": torsions_detail,
        "nonbonded_detail": nonbonded_detail,
        "zmatrix_text": format_zmatrix_rows(rows) if not fast_mode else "",
        "xyz_string": "\n".join(xyz_lines) if not fast_mode else "",
    }


def optimize_geometry_steepest_descent(
    zmatrix_str: str,
    molecule_id: str = "CUSTOM",
    molecule_name: Optional[str] = None,
    max_iterations: int = 45,
) -> Dict[str, Any]:
    initial_rows = parse_zmatrix(zmatrix_str, molecule_id)
    before_res = evaluate_molecule(
        rows_input=initial_rows, molecule_id=molecule_id, molecule_name=molecule_name
    )

    current_rows = [dict(r) for r in initial_rows]
    n_atoms = len(current_rows)
    fast_analytical = n_atoms > 25

    trajectory: List[Dict[str, Any]] = [{
        "iteration": 0,
        "e_total": round(before_res["e_total"], 5),
        "e_stretch": round(before_res["e_stretch"], 5),
        "e_bend": round(before_res["e_bend"], 5),
        "e_torsion": round(before_res["e_torsion"], 5),
        "grad_norm": 1.0,
    }]

    for step in range(1, max_iterations + 1):
        grad_sq = 0.0
        n_coords = 0

        if fast_analytical:
            for i in range(1, n_atoms):
                el_a = current_rows[current_rows[i]["bond_atom"] - 1]["element"]
                el_b = current_rows[i]["element"]
                r_cur = current_rows[i]["bond_length"]
                k_r, r0 = get_bond_param(el_a, el_b, molecule_id, r_cur)
                g_r = k_r * (r_cur - r0)
                grad_sq += g_r * g_r
                n_coords += 1
                step_r = max(-0.04, min(0.04, -0.0012 * g_r))
                current_rows[i]["bond_length"] = max(0.55, r_cur + step_r)

                if i >= 2:
                    el_c = current_rows[current_rows[i]["angle_atom"] - 1]["element"]
                    k_th, th0 = get_angle_param(el_b, el_a, el_c, molecule_id)
                    diff_deg = current_rows[i]["bond_angle"] - th0
                    g_th = 0.05 * k_th * diff_deg
                    grad_sq += g_th * g_th
                    n_coords += 1
                    step_th = max(-2.5, min(2.5, -0.22 * diff_deg))
                    current_rows[i]["bond_angle"] = max(40.0, min(179.5, current_rows[i]["bond_angle"] + step_th))
        else:
            eps_r, eps_a = 1e-4, 1e-2
            for i in range(1, n_atoms):
                orig_r = current_rows[i]["bond_length"]
                current_rows[i]["bond_length"] = orig_r + eps_r
                ep = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                current_rows[i]["bond_length"] = orig_r - eps_r
                em = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                current_rows[i]["bond_length"] = orig_r
                g_r = (ep - em) / (2 * eps_r)
                grad_sq += g_r * g_r
                n_coords += 1
                current_rows[i]["bond_length"] = max(0.55, orig_r + max(-0.03, min(0.03, -0.0008 * g_r)))

                if i >= 2:
                    orig_a = current_rows[i]["bond_angle"]
                    current_rows[i]["bond_angle"] = orig_a + eps_a
                    ep = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                    current_rows[i]["bond_angle"] = orig_a - eps_a
                    em = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                    current_rows[i]["bond_angle"] = orig_a
                    g_a = (ep - em) / (2 * eps_a)
                    grad_sq += g_a * g_a
                    n_coords += 1
                    current_rows[i]["bond_angle"] = max(35.0, min(179.9, orig_a + max(-2.5, min(2.5, -0.15 * g_a))))

                if i >= 3:
                    orig_d = current_rows[i]["dihedral_angle"]
                    current_rows[i]["dihedral_angle"] = orig_d + eps_a
                    ep = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                    current_rows[i]["dihedral_angle"] = orig_d - eps_a
                    em = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)["e_total"]
                    current_rows[i]["dihedral_angle"] = orig_d
                    g_d = (ep - em) / (2 * eps_a)
                    grad_sq += g_d * g_d
                    n_coords += 1
                    current_rows[i]["dihedral_angle"] = orig_d + max(-5.0, min(5.0, -0.8 * g_d))

        cur_eval = evaluate_molecule(rows_input=current_rows, molecule_id=molecule_id, fast_mode=True)
        rms_grad = math.sqrt(grad_sq / max(1, n_coords))
        trajectory.append({
            "iteration": step,
            "e_total": round(cur_eval["e_total"], 5),
            "e_stretch": round(cur_eval["e_stretch"], 5),
            "e_bend": round(cur_eval["e_bend"], 5),
            "e_torsion": round(cur_eval["e_torsion"], 5),
            "grad_norm": round(rms_grad, 5),
        })
        if rms_grad < 1e-3:
            break

    after_res = evaluate_molecule(
        rows_input=current_rows, molecule_id=molecule_id, molecule_name=molecule_name
    )

    coord_diffs = []
    for i in range(1, min(len(initial_rows), 45)):
        r_b = initial_rows[i]["bond_length"]
        r_a = current_rows[i]["bond_length"]
        a_b = initial_rows[i].get("bond_angle")
        a_a = current_rows[i].get("bond_angle")
        coord_diffs.append({
            "atom": f"{initial_rows[i]['element']}{i+1}",
            "r_before": round(r_b, 4),
            "r_after": round(r_a, 4),
            "a_before": round(a_b, 2) if a_b is not None else None,
            "a_after": round(a_a, 2) if a_a is not None else None,
        })

    return {
        "before": before_res,
        "after": after_res,
        "trajectory": trajectory,
        "coord_diffs": coord_diffs,
        "iterations": len(trajectory) - 1,
        "energy_drop": round(before_res["e_total"] - after_res["e_total"], 5),
    }


def scan_pes_curve(
    zmatrix_str: str,
    molecule_id: str = "H2O2",
    scan_type: str = "bond",
    atom_index: int = 2,
) -> Dict[str, Any]:
    base_rows = parse_zmatrix(zmatrix_str, molecule_id)
    n_atoms = len(base_rows)
    points: List[Dict[str, Any]] = []

    if scan_type == "vdw":
        el = base_rows[0]["element"]
        p = ATOM_PARAMS.get(el, ATOM_PARAMS["O"])
        eps, sig = p["epsilon"], p["sigma"]
        r_min = (2.0 ** (1.0 / 6.0)) * sig
        for i in range(45):
            r = round(0.82 * sig + (1.8 * sig) * (i / 44.0), 3)
            ev = max(-5.0, min(15.0, calc_van_der_waals_lj(r, eps, sig)))
            points.append({
                "coordinate": r,
                "e_total": round(ev, 5),
            })
        return {
            "scan_type": "vdw",
            "title": f"Lennard-Jones 12-6 Non-Bonded Potential ({el}...{el}, r_min = {r_min:.2f} A)",
            "x_label": "Interatomic Distance r (A)",
            "equilibrium": round(r_min, 3),
            "points": points,
        }

    if scan_type == "bond":
        target = min(max(2, atom_index), n_atoms) - 1
        r_eq = base_rows[target]["bond_length"]
        start_v, end_v, steps = max(0.55, r_eq - 0.40), r_eq + 0.55, 36
        title = f"Harmonic Bond Stretch PES Scan (Atom #{target+1} r0 = {r_eq:.3f} A)"
        x_label = "Bond Length r (A)"
        eq_val = r_eq
    elif scan_type == "angle" and n_atoms >= 3:
        target = min(max(3, atom_index), n_atoms) - 1
        th_eq = base_rows[target]["bond_angle"]
        start_v, end_v, steps = max(50.0, th_eq - 45.0), min(179.0, th_eq + 45.0), 36
        title = f"Valence Angle Bending PES Scan (Atom #{target+1} theta0 = {th_eq:.1f} deg)"
        x_label = "Valence Angle theta (Degrees)"
        eq_val = th_eq
    else:
        target = min(max(4, atom_index), n_atoms) - 1
        if n_atoms < 4:
            return scan_pes_curve(zmatrix_str, molecule_id, "bond", 2)
        start_v, end_v, steps = 0.0, 360.0, 37
        title = f"Dihedral Torsion PES Scan (Atom #{target+1} phi = 0 to 360 deg)"
        x_label = "Dihedral Angle phi (Degrees)"
        eq_val = base_rows[target].get("dihedral_angle", 180.0)

    min_pt = None
    for i in range(steps):
        val = start_v + (end_v - start_v) * (i / max(1, steps - 1))
        rows_copy = [dict(r) for r in base_rows]
        if scan_type == "bond":
            rows_copy[target]["bond_length"] = val
        elif scan_type == "angle" and n_atoms >= 3:
            rows_copy[target]["bond_angle"] = val
        elif n_atoms >= 4:
            rows_copy[target]["dihedral_angle"] = val
        res = evaluate_molecule(rows_input=rows_copy, molecule_id=molecule_id, fast_mode=True)
        pt = {
            "coordinate": round(val, 3),
            "e_total": round(res["e_total"], 4),
        }
        points.append(pt)
        if min_pt is None or pt["e_total"] < min_pt["e_total"]:
            min_pt = pt

    return {
        "scan_type": scan_type,
        "title": title,
        "x_label": x_label,
        "equilibrium": min_pt["coordinate"] if min_pt else round(eq_val, 3),
        "points": points,
    }


def save_to_history(calc: Dict[str, Any]) -> None:
    tc = calc.get("total_counts", {})
    with db() as conn:
        conn.execute(
            """INSERT INTO history (
                   molecule_id, molecule_name, formula, atom_count,
                   e_stretch, e_bend, e_torsion, e_vdw, e_elec, e_total,
                   level, verdict, zmatrix_text, checked_at
               ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            (
                calc["molecule_id"],
                calc["molecule_name"],
                calc.get("formula", ""),
                tc.get("atoms", 3),
                calc["e_stretch"],
                calc["e_bend"],
                calc["e_torsion"],
                calc["e_vdw"],
                calc["e_elec"],
                calc["e_total"],
                calc.get("level", "good"),
                calc.get("verdict", "Evaluated"),
                calc.get("zmatrix_text", ""),
                datetime.now().strftime("%d %b %Y, %H:%M"),
            ),
        )


def get_history_rows() -> List[Dict[str, Any]]:
    with db() as conn:
        rows = conn.execute("SELECT * FROM history ORDER BY id DESC LIMIT 200").fetchall()
    return [dict(r) for r in rows]


def get_stats_dict() -> Dict[str, Any]:
    with db() as conn:
        row = conn.execute(
            """SELECT COUNT(*) AS total,
                      COALESCE(SUM(level = 'good'), 0) AS good,
                      COALESCE(SUM(level = 'ok'), 0)   AS ok,
                      COALESCE(SUM(level = 'bad'), 0)  AS bad,
                      COALESCE(SUM(atom_count >= 100), 0) AS macro
               FROM history"""
        ).fetchone()
    return dict(row) if row else {"total": 0, "good": 0, "ok": 0, "bad": 0, "macro": 0}


def get_source_code_text() -> str:
    candidates = []
    try:
        candidates.append(os.path.abspath(__file__))
    except Exception:
        pass
    if hasattr(sys, "_MEIPASS"):
        candidates.append(os.path.join(sys._MEIPASS, "mm_calculator.py"))
    for path in candidates:
        if path and os.path.isfile(path) and path.endswith(".py"):
            try:
                with open(path, "r", encoding="utf-8") as f:
                    return f.read()
            except Exception:
                pass
    return "# MMForceField Studio standalone build\n"


def export_history_csv() -> Tuple[Optional[str], Optional[str]]:
    folder = os.path.join(os.path.expanduser("~"), "Downloads")
    if not os.path.isdir(folder):
        folder = os.path.expanduser("~")
    path = os.path.join(folder, "mm_energy_history.csv")
    with db() as conn:
        rows = conn.execute("SELECT * FROM history ORDER BY id").fetchall()
    if not rows:
        return None, "There is nothing to export yet. Calculate a molecule first."
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(rows[0].keys())
        writer.writerows([tuple(r) for r in rows])
    return path, None


# =====================================================================
#  4. REST API ROUTES (Flask + Fallback HTTP Handler)
# =====================================================================
if app is not None:
    @app.route("/")
    def home():
        return Response(PAGE, mimetype="text/html")

    @app.route("/api/source")
    def api_source():
        return Response(get_source_code_text(), mimetype="text/plain; charset=utf-8")

    @app.route("/api/presets")
    def api_presets():
        return jsonify(
            success=True,
            presets=PRESET_MOLECULES,
            macromolecules=MACROMOLECULE_PRESETS,
        )

    @app.route("/api/calculate", methods=["POST"])
    def api_calculate():
        body = request.get_json(silent=True) or {}
        try:
            calc = evaluate_molecule(
                zmatrix_str=body.get("zmatrix"),
                molecule_id=body.get("molecule_id", "CUSTOM"),
                molecule_name=body.get("molecule_name"),
            )
            if body.get("save", True):
                save_to_history(calc)
            return jsonify(success=True, calculation=calc)
        except Exception as exc:
            return jsonify(success=False, error=str(exc)), 400

    @app.route("/api/generate-macromolecule", methods=["POST"])
    def api_generate_macromolecule():
        body = request.get_json(silent=True) or {}
        try:
            fam = body.get("family", "alkane")
            units = int(body.get("units", 40))
            if fam == "polyalanine":
                zm = generate_polyalanine_helix_zmatrix(units)
                name = f"Polyalanine alpha-Helix (Ala){units}"
            elif fam == "peg":
                zm = generate_peg_zmatrix(units)
                name = f"Polyethylene Glycol PEG-{units}"
            elif fam == "ptfe":
                zm = generate_ptfe_zmatrix(units)
                name = f"PTFE Fluoropolymer C{units}F{2*units+2}"
            else:
                zm = generate_alkane_zmatrix(units)
                name = f"Polyethylene Alkane n-C{units}H{2*units+2}"
            calc = evaluate_molecule(zmatrix_str=zm, molecule_id="CUSTOM", molecule_name=name)
            if body.get("save", False):
                save_to_history(calc)
            return jsonify(success=True, calculation=calc)
        except Exception as exc:
            return jsonify(success=False, error=str(exc)), 400

    @app.route("/api/curve", methods=["POST"])
    def api_curve():
        body = request.get_json(silent=True) or {}
        try:
            curve = scan_pes_curve(
                zmatrix_str=body.get("zmatrix", PRESET_MOLECULES["H2O2"]["zmatrix"]),
                molecule_id=body.get("molecule_id", "H2O2"),
                scan_type=body.get("scan_type", "bond"),
                atom_index=int(body.get("atom_index", 2)),
            )
            return jsonify(success=True, curve=curve)
        except Exception as exc:
            return jsonify(success=False, error=str(exc)), 400

    @app.route("/api/optimize", methods=["POST"])
    def api_optimize():
        body = request.get_json(silent=True) or {}
        try:
            opt = optimize_geometry_steepest_descent(
                zmatrix_str=body.get("zmatrix", PRESET_MOLECULES["H2O2"]["zmatrix"]),
                molecule_id=body.get("molecule_id", "CUSTOM"),
                molecule_name=body.get("molecule_name"),
            )
            save_to_history(opt["after"])
            return jsonify(success=True, optimization=opt)
        except Exception as exc:
            return jsonify(success=False, error=str(exc)), 400

    @app.route("/api/history")
    def api_history():
        return jsonify(get_history_rows())

    @app.route("/api/stats")
    def api_stats():
        return jsonify(get_stats_dict())

    @app.route("/api/history/clear", methods=["POST"])
    def api_clear():
        with db() as conn:
            conn.execute("DELETE FROM history")
        return jsonify(ok=True)

    @app.route("/api/export", methods=["POST"])
    def api_export():
        path, err = export_history_csv()
        if err:
            return jsonify(error=err), 400
        return jsonify(path=path)


# =====================================================================
#  5. DISTINCTIVE SCIENTIFIC 3D STUDIO FRONTEND (Asymmetric Split Console)
# =====================================================================
PAGE = r"""<!DOCTYPE html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MMForceField Studio — 3D Molecular Mechanics & Macromolecule Console</title>
<script>
  (function(){
    var t = null;
    try { t = localStorage.getItem("mm_studio_theme"); } catch (e) {}
    if (t !== "light" && t !== "dark") t = "dark";
    document.documentElement.setAttribute("data-theme", t);
  })();
</script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js" async></script>
<style>
  :root[data-theme="dark"] {
    --bg: #070B12;
    --panel: #0E1522;
    --panel-alt: #131C2E;
    --ink: #F1F5F9;
    --muted: #94A3B8;
    --border: #1E293B;
    --accent: #06B6D4;
    --accent-hover: #0891B2;
    --accent-soft: rgba(6, 182, 212, 0.14);
    --emerald: #10B981;
    --amber: #F59E0B;
    --violet: #8B5CF6;
    --rose: #F43F5E;
    --blue: #3B82F6;
    --stage-bg: #05080F;
    color-scheme: dark;
  }
  :root[data-theme="light"] {
    --bg: #F4F6F9;
    --panel: #FFFFFF;
    --panel-alt: #F8FAFC;
    --ink: #0F172A;
    --muted: #64748B;
    --border: #E2E8F0;
    --accent: #0D9488;
    --accent-hover: #0F766E;
    --accent-soft: rgba(13, 148, 136, 0.10);
    --emerald: #059669;
    --amber: #D97706;
    --violet: #7C3AED;
    --rose: #E11D48;
    --blue: #2563EB;
    --stage-bg: #0B111E;
    color-scheme: light;
  }

  * { box-sizing: border-box; }
  body {
    margin: 0;
    background: var(--bg);
    color: var(--ink);
    font-family: "IBM Plex Sans", "Plus Jakarta Sans", -apple-system, BlinkMacSystemFont, sans-serif;
    font-size: 14px;
    line-height: 1.5;
    -webkit-font-smoothing: antialiased;
  }
  code, pre, .mono {
    font-family: "JetBrains Mono", "IBM Plex Mono", Consolas, monospace;
    font-variant-numeric: tabular-nums;
  }

  /* ===== THREE-ZONE SCIENTIFIC INSTRUMENT HEADER ===== */
  .studio-header {
    position: sticky; top: 0; z-index: 40;
    background: var(--panel);
    border-bottom: 1px solid var(--border);
    padding: 0 24px;
    height: 56px;
    display: flex; align-items: center; justify-content: space-between; gap: 32px;
  }
  .brand-wordmark {
    font-size: 1rem; font-weight: 700; letter-spacing: -0.02em; color: var(--ink);
    background: none; border: 0; padding: 0; cursor: pointer; white-space: nowrap;
  }
  .studio-nav {
    display: flex; align-items: center; gap: 24px;
  }
  .studio-nav button {
    background: none; border: 0; border-bottom: 2px solid transparent;
    color: var(--muted); font: inherit; font-size: 0.84rem; font-weight: 600;
    padding: 16px 2px; cursor: pointer; white-space: nowrap; transition: color 0.15s, border-color 0.15s;
  }
  .studio-nav button:hover { color: var(--ink); }
  .studio-nav button[aria-selected="true"] {
    color: var(--accent); border-bottom-color: var(--accent);
  }
  .header-cta {
    display: flex; align-items: center; gap: 10px;
  }
  .btn-accent {
    background: var(--accent); color: #fff; border: 0; border-radius: 6px;
    padding: 8px 16px; font: inherit; font-size: 0.8rem; font-weight: 600;
    cursor: pointer; white-space: nowrap; transition: background 0.15s;
  }
  .btn-accent:hover { background: var(--accent-hover); }
  .btn-outline {
    background: var(--panel-alt); color: var(--ink); border: 1px solid var(--border);
    border-radius: 6px; padding: 7px 12px; font: inherit; font-size: 0.78rem; font-weight: 600;
    cursor: pointer; white-space: nowrap; transition: border-color 0.15s, color 0.15s;
  }
  .btn-outline:hover { border-color: var(--accent); color: var(--accent); }

  /* ===== 6-CHANNEL DIGITAL TELEMETRY RIBBON ===== */
  .telemetry-ribbon {
    display: grid; grid-template-columns: repeat(6, 1fr);
    background: var(--panel); border-bottom: 1px solid var(--border);
  }
  @media (max-width: 1024px) { .telemetry-ribbon { grid-template-columns: repeat(3, 1fr); } }
  @media (max-width: 600px) { .telemetry-ribbon { grid-template-columns: repeat(2, 1fr); } }
  .tel-cell {
    padding: 12px 18px; border-right: 1px solid var(--border);
  }
  .tel-cell:last-child { border-right: 0; }
  .tel-label {
    font-size: 0.68rem; font-weight: 600; color: var(--muted); letter-spacing: 0.04em;
  }
  .tel-val {
    font-size: 1.25rem; font-weight: 700; margin-top: 2px; color: var(--ink);
  }
  .tel-unit {
    font-size: 0.7rem; font-weight: 500; color: var(--muted); margin-left: 4px;
  }
  .tel-sub {
    font-size: 0.7rem; color: var(--muted); margin-top: 2px;
  }

  /* ===== ASYMMETRIC SPLIT WORKSPACE CONSOLE ===== */
  .studio-shell {
    max-width: 1440px; margin: 0 auto; padding: 20px 24px 40px;
  }
  .console-grid {
    display: grid; grid-template-columns: 390px 1fr; gap: 20px; align-items: start;
  }
  @media (max-width: 1060px) { .console-grid { grid-template-columns: 1fr; } }

  .panel {
    background: var(--panel); border: 1px solid var(--border); border-radius: 8px;
    padding: 18px;
  }
  .panel-header {
    display: flex; align-items: baseline; justify-content: space-between; gap: 8px;
    padding-bottom: 12px; margin-bottom: 14px; border-bottom: 1px solid var(--border);
  }
  .panel-title { margin: 0; font-size: 0.92rem; font-weight: 700; color: var(--ink); }
  .panel-meta { font-size: 0.74rem; color: var(--muted); }

  /* ===== LEFT CONTROL DOCK ===== */
  .control-stack { display: flex; flex-direction: column; gap: 16px; }
  .field-label { display: block; font-size: 0.75rem; font-weight: 600; color: var(--muted); margin-bottom: 6px; }
  select, input[type=number], input[type=text], textarea {
    width: 100%; background: var(--panel-alt); color: var(--ink);
    border: 1px solid var(--border); border-radius: 6px; padding: 8px 10px;
    font: inherit; font-size: 0.82rem;
  }
  select:focus, input:focus, textarea:focus { outline: none; border-color: var(--accent); }
  textarea.zmatrix-editor {
    font-family: "JetBrains Mono", monospace; font-size: 0.76rem; line-height: 1.55;
    min-height: 230px; resize: vertical;
  }
  .synth-grid {
    display: grid; grid-template-columns: 1fr 90px; gap: 8px; align-items: end;
  }
  .btn-row { display: flex; gap: 8px; flex-wrap: wrap; }

  /* ===== RIGHT 3D VIEWPORT STAGE & HUD ===== */
  .stage-stack { display: flex; flex-direction: column; gap: 20px; }
  .viewport-frame {
    position: relative; height: 400px; width: 100%;
    background: var(--stage-bg); border: 1px solid var(--border); border-radius: 8px;
    overflow: hidden;
  }
  #viewer-3d, #fallback-canvas { width: 100%; height: 100%; display: block; }
  .hud-top-left {
    position: absolute; top: 12px; left: 14px; z-index: 10;
    pointer-events: none;
  }
  .hud-mol-title { font-size: 0.95rem; font-weight: 700; color: #F8FAFC; }
  .hud-mol-meta { font-size: 0.74rem; color: #94A3B8; margin-top: 2px; }
  .hud-bottom-bar {
    position: absolute; bottom: 12px; right: 14px; z-index: 10;
    display: flex; gap: 6px; flex-wrap: wrap;
  }
  .hud-btn {
    background: rgba(15, 23, 42, 0.82); color: #E2E8F0;
    border: 1px solid rgba(148, 163, 184, 0.25); border-radius: 5px;
    padding: 5px 10px; font-size: 0.72rem; font-weight: 600; cursor: pointer;
  }
  .hud-btn:hover, .hud-btn.active { border-color: var(--accent); color: #38BDF8; }

  /* ===== HORIZONTAL ENERGY SPECTRUM BAR & DECOMPOSITION TABLE ===== */
  .spectrum-bar {
    display: flex; height: 14px; width: 100%; border-radius: 4px;
    overflow: hidden; background: var(--panel-alt); margin: 10px 0 16px;
  }
  .spectrum-seg { height: 100%; transition: width 0.3s ease; }

  table { width: 100%; border-collapse: collapse; font-size: 0.78rem; }
  th, td { text-align: left; padding: 9px 12px; border-bottom: 1px solid var(--border); }
  th { font-size: 0.7rem; font-weight: 600; color: var(--muted); background: var(--panel-alt); }
  td.num, th.num { text-align: right; font-family: "JetBrains Mono", monospace; }

  .seg-tabs {
    display: inline-flex; background: var(--panel-alt); padding: 3px;
    border-radius: 6px; border: 1px solid var(--border); gap: 2px;
  }
  .seg-tabs button {
    background: transparent; border: 0; color: var(--muted);
    font: inherit; font-size: 0.74rem; font-weight: 600; padding: 5px 11px;
    border-radius: 4px; cursor: pointer;
  }
  .seg-tabs button.active { background: var(--panel); color: var(--ink); }

  .svg-plot-wrap {
    width: 100%; background: var(--panel-alt); border: 1px solid var(--border);
    border-radius: 6px; padding: 14px;
  }
  .svg-plot-wrap svg { width: 100%; height: auto; display: block; }

  .code-viewer {
    padding: 16px; border-radius: 6px; border: 1px solid var(--border);
    background: #05080F; color: #E2E8F0; font-size: 0.75rem;
    line-height: 1.55; overflow-x: auto; max-height: 440px; margin: 12px 0 0;
  }
  .error-banner {
    margin-top: 10px; padding: 10px 12px; border-radius: 6px;
    background: rgba(244, 63, 94, 0.12); border: 1px solid var(--rose);
    color: var(--rose); font-size: 0.78rem; font-weight: 600;
  }
  .toast {
    position: fixed; right: 24px; bottom: 24px;
    background: var(--panel); color: var(--ink); border: 1px solid var(--accent);
    padding: 10px 16px; border-radius: 6px; font-size: 0.78rem; font-weight: 600;
    display: none; z-index: 99;
  }
  [hidden] { display: none !important; }
</style>
</head>
<body>

<!-- THREE-ZONE SCIENTIFIC INSTRUMENT HEADER -->
<header class="studio-header">
  <button type="button" class="brand-wordmark" id="brand-home">MMForceField Studio</button>

  <nav class="studio-nav" role="tablist">
    <button role="tab" id="tab-check" aria-selected="true">3D Workbench</button>
    <button role="tab" id="tab-curve" aria-selected="false">PES Scans</button>
    <button role="tab" id="tab-optimize" aria-selected="false">Optimizer</button>
    <button role="tab" id="tab-history" aria-selected="false">Run Log</button>
    <button role="tab" id="tab-about" aria-selected="false">Python Source &amp; Theory</button>
  </nav>

  <div class="header-cta">
    <button type="button" class="btn-outline" id="theme-toggle">Light / Dark</button>
    <button type="button" class="btn-accent" id="header-calc-btn">Evaluate Energy</button>
  </div>
</header>

<!-- 6-CHANNEL DIGITAL TELEMETRY RIBBON -->
<div class="telemetry-ribbon">
  <div class="tel-cell">
    <div class="tel-label">TOTAL POTENTIAL (E_TOTAL)</div>
    <div class="tel-val mono"><span id="tel-total">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-state">Equilibrium State</div>
  </div>
  <div class="tel-cell">
    <div class="tel-label">BOND STRETCH (1&ndash;2)</div>
    <div class="tel-val mono" style="color:var(--blue)"><span id="tel-stretch">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-bonds-count">0 covalent bonds</div>
  </div>
  <div class="tel-cell">
    <div class="tel-label">ANGLE BEND (1&ndash;3)</div>
    <div class="tel-val mono" style="color:var(--accent)"><span id="tel-bend">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-angles-count">0 valence angles</div>
  </div>
  <div class="tel-cell">
    <div class="tel-label">DIHEDRAL TORSION (1&ndash;4)</div>
    <div class="tel-val mono" style="color:var(--amber)"><span id="tel-torsion">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-torsions-count">0 dihedrals</div>
  </div>
  <div class="tel-cell">
    <div class="tel-label">VAN DER WAALS (LJ 12&ndash;6)</div>
    <div class="tel-val mono" style="color:var(--violet)"><span id="tel-vdw">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-nb-count">0 non-bonded pairs</div>
  </div>
  <div class="tel-cell">
    <div class="tel-label">COULOMB ELECTROSTATICS</div>
    <div class="tel-val mono" style="color:var(--rose)"><span id="tel-elec">0.0000</span><span class="tel-unit">kcal/mol</span></div>
    <div class="tel-sub mono" id="tel-time">0.0 ms compute</div>
  </div>
</div>

<div class="studio-shell">
  <!-- =========================================================
       VIEW 1: ASYMMETRIC SPLIT 3D WORKBENCH
       ========================================================= -->
  <section id="page-check">
    <div class="console-grid">
      <!-- LEFT PARAMETER & COORDINATE DOCK -->
      <aside class="control-stack">
        <div class="panel">
          <div class="panel-header">
            <h2 class="panel-title">01. Molecular System Selection</h2>
            <span class="panel-meta">2 to 600+ Atoms</span>
          </div>
          <div style="margin-bottom:12px">
            <label class="field-label" for="preset-select">Standard &amp; Macromolecule Library</label>
            <select id="preset-select"></select>
          </div>

          <div style="padding-top:12px;border-top:1px solid var(--border)">
            <label class="field-label">Parametric Polymer Synthesizer (100&ndash;600+ Atoms)</label>
            <div class="synth-grid">
              <div>
                <select id="macro-family">
                  <option value="alkane">Polyethylene Chain (CnH2n+2)</option>
                  <option value="polyalanine">Polyalanine alpha-Helix ((Ala)n)</option>
                  <option value="peg">Polyethylene Glycol (PEG-n)</option>
                  <option value="ptfe">PTFE Fluoropolymer (CnF2n+2)</option>
                </select>
              </div>
              <div>
                <input type="number" id="macro-units" min="4" max="200" value="40" title="Repeat units">
              </div>
            </div>
            <button type="button" class="btn-outline" id="btn-synth" style="width:100%;margin-top:8px">
              Synthesize Macromolecule Z-Matrix
            </button>
          </div>
        </div>

        <div class="panel">
          <div class="panel-header">
            <h2 class="panel-title">02. Internal Coordinate Matrix</h2>
            <span class="panel-meta mono" id="atom-counter-badge">4 Atoms</span>
          </div>
          <textarea id="zmatrix-input" class="zmatrix-editor" spellcheck="false"></textarea>
          <div class="btn-row" style="margin-top:12px">
            <button type="button" class="btn-accent" id="btn-calc" style="flex:1">Calculate &amp; Log</button>
            <button type="button" class="btn-outline" id="btn-distort">Apply Strain</button>
            <button type="button" class="btn-outline" id="btn-quick-opt">Relax</button>
          </div>
          <div id="error" class="error-banner" hidden></div>
        </div>
      </aside>

      <!-- RIGHT 3D STAGE & ANALYTICAL TRAY -->
      <div class="stage-stack">
        <!-- 3D Molecular Viewport -->
        <div class="viewport-frame">
          <div class="hud-top-left">
            <div class="hud-mol-title" id="hud-name">Hydrogen Peroxide (H2O2)</div>
            <div class="hud-mol-meta mono" id="hud-meta">Formula: H2O2 &middot; 4 Atoms &middot; 1 Non-Bonded Pair</div>
          </div>
          <div id="viewer-3d"></div>
          <canvas id="fallback-canvas" hidden></canvas>
          <div class="hud-bottom-bar">
            <button type="button" class="hud-btn active" id="style-stick">Ball &amp; Stick</button>
            <button type="button" class="hud-btn" id="style-sphere">Spacefill vdW</button>
            <button type="button" class="hud-btn" id="style-line">Wireframe</button>
            <button type="button" class="hud-btn" id="copy-xyz">Copy .XYZ</button>
          </div>
        </div>

        <!-- Energy Partition & Mathematical Breakdown -->
        <div class="panel">
          <div class="panel-header">
            <h3 class="panel-title">Potential Energy Partition &amp; Force-Field Equations</h3>
            <span class="panel-meta mono">E_total = &Sigma; E_bonded + &Sigma; E_non-bonded</span>
          </div>
          <div class="spectrum-bar" id="spectrum-bar"></div>
          <table>
            <thead>
              <tr>
                <th>Force-Field Potential Term</th>
                <th>Analytical Expression</th>
                <th class="num">Interactions</th>
                <th class="num">Energy (kcal/mol)</th>
              </tr>
            </thead>
            <tbody id="term-breakdown-tbody"></tbody>
          </table>
        </div>

        <!-- Tabbed Pairwise & Internal Coordinate Inspector -->
        <div class="panel">
          <div class="panel-header">
            <h3 class="panel-title">Internal Coordinate &amp; Pairwise Interaction Inspector</h3>
            <div class="seg-tabs">
              <button type="button" class="active" data-insp="bonds">1&ndash;2 Bonds</button>
              <button type="button" data-insp="angles">1&ndash;3 Angles</button>
              <button type="button" data-insp="torsions">1&ndash;4 Torsions</button>
              <button type="button" data-insp="nonbonded">Non-Bonded Pairs</button>
            </div>
          </div>
          <div style="max-height:280px;overflow-y:auto">
            <table>
              <thead id="insp-thead"></thead>
              <tbody id="insp-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  </section>

  <!-- =========================================================
       VIEW 2: 1D POTENTIAL ENERGY SURFACE (PES) SCANNER
       ========================================================= -->
  <section id="page-curve" hidden>
    <div class="panel">
      <div class="panel-header">
        <div>
          <h2 class="panel-title" id="pes-title">1D Potential Energy Surface (PES) Coordinate Scan</h2>
          <div class="panel-meta">Sweeps an internal coordinate across its conformational range while evaluating E_total</div>
        </div>
        <div class="btn-row">
          <select id="scan-type" style="width:240px">
            <option value="bond">Bond Stretching (r)</option>
            <option value="angle">Valence Angle Bending (theta)</option>
            <option value="dihedral">Dihedral Torsion Rotation (phi)</option>
            <option value="vdw">Lennard-Jones 12-6 Pair Potential</option>
          </select>
          <button type="button" class="btn-accent" id="btn-scan">Run PES Scan</button>
        </div>
      </div>
      <div class="svg-plot-wrap" id="pes-svg-box"></div>
    </div>
  </section>

  <!-- =========================================================
       VIEW 3: STEEPEST DESCENT GEOMETRY OPTIMIZER
       ========================================================= -->
  <section id="page-optimize" hidden>
    <div class="panel">
      <div class="panel-header">
        <div>
          <h2 class="panel-title">Steepest Descent Geometry Optimization</h2>
          <div class="panel-meta">Iterative internal-coordinate relaxation along the negative force-field gradient (&minus;&nabla;E)</div>
        </div>
        <div class="btn-row">
          <button type="button" class="btn-outline" id="btn-opt-distort">Distort &amp; Relax</button>
          <button type="button" class="btn-accent" id="btn-opt-run">Optimize Current Geometry</button>
        </div>
      </div>

      <div id="opt-metrics" style="display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-bottom:16px"></div>
      <div class="svg-plot-wrap" id="opt-svg-box"></div>

      <div style="margin-top:20px">
        <h3 class="panel-title" style="margin-bottom:10px">Before vs. After Internal Coordinates</h3>
        <div style="max-height:300px;overflow-y:auto">
          <div id="opt-table-box"></div>
        </div>
      </div>
    </div>
  </section>

  <!-- =========================================================
       VIEW 4: SQLITE RUN LOG
       ========================================================= -->
  <section id="page-history" hidden>
    <div class="panel">
      <div class="panel-header">
        <div>
          <h2 class="panel-title">Persistent SQLite Calculation Log (~/mm_energy_history.db)</h2>
          <div class="panel-meta" id="history-summary-line">Click any row to reload its Z-matrix into the 3D Workbench</div>
        </div>
        <div class="btn-row">
          <input type="text" id="filter" placeholder="Filter by molecule or formula..." style="width:220px">
          <button type="button" class="btn-outline" id="export">Export CSV</button>
          <button type="button" class="btn-outline" id="clear"><span id="clear-txt">Clear Log</span></button>
        </div>
      </div>
      <div style="overflow-x:auto">
        <div id="history"></div>
      </div>
    </div>
  </section>

  <!-- =========================================================
       VIEW 5: PYTHON SOURCE & FORCE-FIELD THEORY
       ========================================================= -->
  <section id="page-about" hidden>
    <div class="control-stack">
      <div class="panel">
        <div class="panel-header">
          <h2 class="panel-title">About the Team</h2>
          <span class="panel-meta">Made by</span>
        </div>
        <div style="overflow-x:auto;border:1px solid var(--border);border-radius:6px">
          <table>
            <thead>
              <tr>
                <th style="width:80px">S.No</th>
                <th>Student Name</th>
                <th>USN Number</th>
              </tr>
            </thead>
            <tbody>
              <tr>
                <td class="mono">1</td>
                <td style="font-weight:600">Sameer Rain</td>
                <td class="mono" style="font-weight:600;color:var(--accent)">26BTRCN155</td>
              </tr>
              <tr>
                <td class="mono">2</td>
                <td style="font-weight:600">Suraj Kumar Shah</td>
                <td class="mono" style="font-weight:600;color:var(--accent)">26BTRCN178</td>
              </tr>
              <tr>
                <td class="mono">3</td>
                <td style="font-weight:600">Saatvik Kopparapu</td>
                <td class="mono" style="font-weight:600;color:var(--accent)">26BTRCN150</td>
              </tr>
              <tr>
                <td class="mono">4</td>
                <td style="font-weight:600">Ibrahim Ansari</td>
                <td class="mono" style="font-weight:600;color:var(--accent)">26BTRCN217</td>
              </tr>
            </tbody>
          </table>
        </div>
      </div>

      <div class="panel">
        <div class="panel-header">
          <h2 class="panel-title">Standalone Python Source (mm_calculator.py)</h2>
          <button type="button" class="btn-outline" id="copy-py">Copy .py Source</button>
        </div>
        <pre class="code-viewer" id="py-code-viewer">Loading mm_calculator.py...</pre>
      </div>
    </div>
  </section>
</div>

<div class="toast" id="toast"></div>

<script>
const $ = id => document.getElementById(id);
const TABS = ["check", "curve", "optimize", "history", "about"];

let presetsCache = {};
let currentMoleculeId = "H2O2";
let currentMoleculeName = "Hydrogen Peroxide (H2O2)";
let lastResult = null;
let current3DStyle = "stick";
let activeInspTab = "bonds";
let historyRows = [];
let pythonSourceCode = "";
let viewer3D = null;

function toast(msg){
  const t = $("toast"); t.textContent = msg; t.style.display = "block";
  clearTimeout(toast.timer); toast.timer = setTimeout(() => t.style.display = "none", 3000);
}
function isDark(){ return document.documentElement.getAttribute("data-theme") === "dark"; }

async function postJSON(url, body){
  const res = await fetch(url, {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(body || {})});
  let data = {}; try { data = await res.json(); } catch (e) {}
  return {ok: res.ok, data};
}

$("theme-toggle").onclick = () => {
  const next = isDark() ? "light" : "dark";
  document.documentElement.setAttribute("data-theme", next);
  try { localStorage.setItem("mm_studio_theme", next); } catch (e) {}
};

function openTab(which){
  TABS.forEach(t => {
    $("page-" + t).hidden = (t !== which);
    $("tab-" + t).setAttribute("aria-selected", t === which);
  });
  if (which === "curve") runCurveScan();
  if (which === "optimize") runOptimizer(false);
  if (which === "history") loadHistory();
  if (which === "about" && !pythonSourceCode) loadPythonSource();
}
TABS.forEach(t => { $("tab-" + t).onclick = () => openTab(t); });
$("brand-home").onclick = () => openTab("check");
$("header-calc-btn").onclick = () => { openTab("check"); runCalculation(true); };

// ---------- 3D Structure Viewer ----------
function render3D(calc){
  if (!calc) return;
  const vDiv = $("viewer-3d");
  const canvas = $("fallback-canvas");
  if (window.$3Dmol) {
    canvas.hidden = true;
    vDiv.hidden = false;
    if (!viewer3D) {
      viewer3D = window.$3Dmol.createViewer(vDiv, { backgroundColor: "#05080F" });
    }
    viewer3D.clear();
    viewer3D.addModel(calc.xyz_string, "xyz");
    const n = calc.total_counts.atoms;
    if (current3DStyle === "sphere") {
      viewer3D.setStyle({}, { sphere: { scale: 0.85, colorscheme: "Jmol" } });
    } else if (current3DStyle === "line") {
      viewer3D.setStyle({}, { line: { linewidth: 2.0, colorscheme: "Jmol" } });
    } else {
      viewer3D.setStyle({}, {
        stick: { radius: n > 80 ? 0.11 : 0.15, colorscheme: "Jmol" },
        sphere: { scale: n > 80 ? 0.22 : 0.29, colorscheme: "Jmol" }
      });
    }
    viewer3D.zoomTo();
    viewer3D.render();
  } else {
    vDiv.hidden = true;
    canvas.hidden = false;
    drawCanvas3DFallback(canvas, calc.atoms || []);
  }
}

["stick", "sphere", "line"].forEach(st => {
  $("style-" + st).onclick = () => {
    current3DStyle = st;
    ["stick", "sphere", "line"].forEach(k => $("style-" + k).classList.toggle("active", k === st));
    if (lastResult) render3D(lastResult);
  };
});

function drawCanvas3DFallback(canvas, atoms){
  const rect = canvas.parentElement.getBoundingClientRect();
  canvas.width = rect.width || 640;
  canvas.height = rect.height || 400;
  const ctx = canvas.getContext("2d");
  ctx.fillStyle = "#05080F";
  ctx.fillRect(0, 0, canvas.width, canvas.height);
  if (!atoms.length) return;

  let cx = 0, cy = 0, cz = 0;
  atoms.forEach(a => { cx += a.xyz[0]; cy += a.xyz[1]; cz += a.xyz[2]; });
  cx /= atoms.length; cy /= atoms.length; cz /= atoms.length;

  let maxR = 1.5;
  const centered = atoms.map(a => {
    const x = a.xyz[0] - cx, y = a.xyz[1] - cy, z = a.xyz[2] - cz;
    const d = Math.sqrt(x*x + y*y + z*z);
    if (d > maxR) maxR = d;
    return { ...a, p: [x, y, z] };
  });

  const scale = Math.min(canvas.width, canvas.height) * 0.38 / maxR;
  const proj = centered.map(a => {
    const [x0, y0, z0] = a.p;
    const x1 = x0 * 0.82 - z0 * 0.57;
    const z1 = x0 * 0.57 + z0 * 0.82;
    const y2 = y0 * 0.92 - z1 * 0.39;
    return { el: a.element, sx: canvas.width / 2 + x1 * scale, sy: canvas.height / 2 - y2 * scale, xyz: a.xyz };
  });

  ctx.strokeStyle = "rgba(148, 163, 184, 0.5)";
  ctx.lineWidth = atoms.length > 80 ? 1.4 : 2.2;
  for (let i = 0; i < proj.length; i++){
    for (let j = i + 1; j < Math.min(proj.length, i + 12); j++){
      const dx = proj[i].xyz[0] - proj[j].xyz[0];
      const dy = proj[i].xyz[1] - proj[j].xyz[1];
      const dz = proj[i].xyz[2] - proj[j].xyz[2];
      if (dx*dx + dy*dy + dz*dz < 3.4){
        ctx.beginPath(); ctx.moveTo(proj[i].sx, proj[i].sy); ctx.lineTo(proj[j].sx, proj[j].sy); ctx.stroke();
      }
    }
  }
  const cols = {H:"#E2E8F0", C:"#64748B", N:"#3B82F6", O:"#EF4444", F:"#10B981", S:"#EAB308"};
  proj.forEach(p => {
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, atoms.length > 80 ? 3.5 : (p.el === "H" ? 5.5 : 8.5), 0, Math.PI * 2);
    ctx.fillStyle = cols[p.el] || "#06B6D4";
    ctx.fill();
  });
}

// ---------- Calculate Energy ----------
async function runCalculation(save = true){
  const zmatrix = $("zmatrix-input").value.trim();
  const errEl = $("error"); errEl.hidden = true;
  if (!zmatrix) return;
  const {ok, data} = await postJSON("/api/calculate", {
    zmatrix,
    molecule_id: currentMoleculeId,
    molecule_name: currentMoleculeName,
    save
  });
  if (!ok || !data.success){
    errEl.textContent = data.error || "Calculation error";
    errEl.hidden = false;
    return;
  }
  renderCalculation(data.calculation);
}

$("btn-calc").onclick = () => runCalculation(true);

$("btn-distort").onclick = () => {
  const lines = $("zmatrix-input").value.trim().split("\n");
  const out = lines.map((line, idx) => {
    const t = line.trim().split(/\s+/);
    if (idx === 0 || t.length < 3) return line;
    t[2] = (parseFloat(t[2]) + 0.16).toFixed(4);
    if (idx >= 2 && t.length >= 5) t[4] = Math.max(55, parseFloat(t[4]) - 11.0).toFixed(2);
    return t.join("  ");
  });
  $("zmatrix-input").value = out.join("\n");
  runCalculation(false);
  toast("Applied covalent bond & angle strain.");
};

$("btn-quick-opt").onclick = async () => {
  const zmatrix = $("zmatrix-input").value.trim();
  const {ok, data} = await postJSON("/api/optimize", {
    zmatrix,
    molecule_id: currentMoleculeId,
    molecule_name: currentMoleculeName
  });
  if (ok && data.success){
    $("zmatrix-input").value = data.optimization.after.zmatrix_text;
    renderCalculation(data.optimization.after);
    toast(`Relaxed geometry (-${Math.abs(data.optimization.energy_drop).toFixed(4)} kcal/mol)`);
  }
};

$("btn-synth").onclick = async () => {
  const family = $("macro-family").value;
  const units = parseInt($("macro-units").value || "40", 10);
  const {ok, data} = await postJSON("/api/generate-macromolecule", { family, units, save: true });
  if (ok && data.success){
    currentMoleculeId = "CUSTOM";
    currentMoleculeName = data.calculation.molecule_name;
    $("zmatrix-input").value = data.calculation.zmatrix_text;
    renderCalculation(data.calculation);
    toast(`Synthesized ${data.calculation.total_counts.atoms}-atom macromolecule.`);
  }
};

function renderCalculation(d){
  lastResult = d;
  const tc = d.total_counts;
  $("tel-total").textContent = (d.e_total >= 0 ? "+" : "") + d.e_total.toFixed(4);
  $("tel-state").textContent = `${d.verdict} (${d.formula})`;
  $("tel-stretch").textContent = d.e_stretch.toFixed(4);
  $("tel-bonds-count").textContent = `${tc.bonds} covalent bonds`;
  $("tel-bend").textContent = d.e_bend.toFixed(4);
  $("tel-angles-count").textContent = `${tc.angles} valence angles`;
  $("tel-torsion").textContent = d.e_torsion.toFixed(4);
  $("tel-torsions-count").textContent = `${tc.torsions} dihedrals`;
  $("tel-vdw").textContent = d.e_vdw.toFixed(4);
  $("tel-nb-count").textContent = `${tc.non_bonded.toLocaleString()} non-bonded pairs`;
  $("tel-elec").textContent = d.e_elec.toFixed(4);
  $("tel-time").textContent = `${d.compute_time_ms} ms compute`;

  $("atom-counter-badge").textContent = `${tc.atoms} Atoms`;
  $("hud-name").textContent = d.molecule_name;
  $("hud-meta").textContent = `Formula: ${d.formula} \u00B7 ${tc.atoms} Atoms \u00B7 ${tc.bonds} Bonds \u00B7 ${tc.non_bonded.toLocaleString()} Non-Bonded Pairs`;

  render3D(d);

  // Spectrum Bar & Table
  const terms = [
    { name: "Bond Stretching (1–2)", eq: "E = ½ k_r (r − r₀)²", count: tc.bonds, val: d.e_stretch, col: "#3B82F6" },
    { name: "Valence Angle Bending (1–3)", eq: "E = ½ k_θ (θ − θ₀)²", count: tc.angles, val: d.e_bend, col: "#06B6D4" },
    { name: "Dihedral Torsion (1–4)", eq: "E = ½ V_n [1 + cos(nφ − δ)]", count: tc.torsions, val: d.e_torsion, col: "#F59E0B" },
    { name: "Van der Waals (LJ 12–6)", eq: "E = 4ε [(σ/r)¹² − (σ/r)⁶]", count: tc.non_bonded, val: d.e_vdw, col: "#8B5CF6" },
    { name: "Coulomb Electrostatics", eq: "E = 332.0637 q_i q_j / r", count: tc.non_bonded, val: d.e_elec, col: "#F43F5E" },
  ];
  const absSum = Math.max(1e-6, terms.reduce((s, t) => s + Math.abs(t.val), 0));
  $("spectrum-bar").innerHTML = terms.map(t => {
    const pct = Math.max(2, (Math.abs(t.val) / absSum) * 100);
    return `<div class="spectrum-seg" style="width:${pct}%;background:${t.col}" title="${t.name}: ${t.val.toFixed(4)} kcal/mol"></div>`;
  }).join("");

  $("term-breakdown-tbody").innerHTML = terms.map(t => `
    <tr>
      <td style="font-weight:600;color:${t.col}">${t.name}</td>
      <td class="mono" style="color:var(--muted)">${t.eq}</td>
      <td class="num">${t.count.toLocaleString()}</td>
      <td class="num" style="font-weight:700">${(t.val >= 0 ? "+" : "") + t.val.toFixed(5)}</td>
    </tr>
  `).join("");

  renderInspector();
}

function renderInspector(){
  if (!lastResult) return;
  const thead = $("insp-thead");
  const tbody = $("insp-tbody");
  if (activeInspTab === "bonds"){
    thead.innerHTML = "<tr><th>Bond Pair</th><th class='num'>r (Å)</th><th class='num'>r₀ (Å)</th><th class='num'>k_r</th><th class='num'>E_stretch (kcal/mol)</th></tr>";
    tbody.innerHTML = (lastResult.bonds_detail || []).map(b => `
      <tr><td class="mono">${b.label}</td><td class="num">${b.r}</td><td class="num">${b.r0}</td><td class="num">${b.k_r}</td><td class="num">${b.energy.toFixed(5)}</td></tr>
    `).join("");
  } else if (activeInspTab === "angles"){
    thead.innerHTML = "<tr><th>Angle Triple</th><th class='num'>θ (°)</th><th class='num'>θ₀ (°)</th><th class='num'>k_θ</th><th class='num'>E_bend (kcal/mol)</th></tr>";
    tbody.innerHTML = (lastResult.angles_detail || []).map(a => `
      <tr><td class="mono">${a.label}</td><td class="num">${a.theta}</td><td class="num">${a.theta0}</td><td class="num">${a.k_theta}</td><td class="num">${a.energy.toFixed(5)}</td></tr>
    `).join("");
  } else if (activeInspTab === "torsions"){
    thead.innerHTML = "<tr><th>Dihedral Quadruple</th><th class='num'>φ (°)</th><th class='num'>V_n</th><th class='num'>n</th><th class='num'>E_torsion (kcal/mol)</th></tr>";
    tbody.innerHTML = (lastResult.torsions_detail || []).map(t => `
      <tr><td class="mono">${t.label}</td><td class="num">${t.phi}</td><td class="num">${t.Vn}</td><td class="num">${t.n}</td><td class="num">${t.energy.toFixed(5)}</td></tr>
    `).join("");
  } else {
    thead.innerHTML = "<tr><th>Non-Bonded Pair</th><th class='num'>r (Å)</th><th class='num'>E_vdW</th><th class='num'>E_elec</th><th class='num'>Pair Total (kcal/mol)</th></tr>";
    tbody.innerHTML = (lastResult.nonbonded_detail || []).map(nb => `
      <tr><td class="mono">${nb.label}</td><td class="num">${nb.r}</td><td class="num">${nb.vdw.toFixed(5)}</td><td class="num">${nb.elec.toFixed(5)}</td><td class="num">${nb.total.toFixed(5)}</td></tr>
    `).join("");
  }
}

document.querySelectorAll("[data-insp]").forEach(btn => {
  btn.onclick = () => {
    activeInspTab = btn.getAttribute("data-insp");
    document.querySelectorAll("[data-insp]").forEach(b => b.classList.toggle("active", b === btn));
    renderInspector();
  };
});

// ---------- SVG Plotter ----------
function renderSVGLinePlot(container, pts, xKey, yKey, xLabel, color){
  container.innerHTML = "";
  if (!pts || !pts.length) return;
  const W = 820, H = 300, padL = 64, padR = 24, padT = 20, padB = 42;
  const xs = pts.map(p => Number(p[xKey]));
  const ys = pts.map(p => Number(p[yKey]));
  const minX = Math.min(...xs), maxX = Math.max(...xs);
  let minY = Math.min(...ys), maxY = Math.max(...ys);
  if (Math.abs(maxY - minY) < 1e-4) { maxY += 1; minY -= 1; }

  const sx = x => padL + ((x - minX) / Math.max(1e-6, maxX - minX)) * (W - padL - padR);
  const sy = y => H - padB - ((y - minY) / Math.max(1e-6, maxY - minY)) * (H - padT - padB);

  const gridCol = isDark() ? "rgba(148,163,184,0.16)" : "rgba(100,116,139,0.22)";
  const txtCol = isDark() ? "#94A3B8" : "#475569";

  const NS = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(NS, "svg");
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);

  for (let i = 0; i <= 4; i++){
    const yVal = minY + (maxY - minY) * (i / 4);
    const yPos = sy(yVal);
    const line = document.createElementNS(NS, "line");
    line.setAttribute("x1", padL); line.setAttribute("y1", yPos);
    line.setAttribute("x2", W - padR); line.setAttribute("y2", yPos);
    line.setAttribute("stroke", gridCol);
    svg.appendChild(line);

    const lbl = document.createElementNS(NS, "text");
    lbl.setAttribute("x", padL - 8); lbl.setAttribute("y", yPos + 4);
    lbl.setAttribute("text-anchor", "end");
    lbl.setAttribute("fill", txtCol);
    lbl.setAttribute("font-size", "10.5");
    lbl.textContent = yVal.toFixed(2);
    svg.appendChild(lbl);
  }

  const pathPts = pts.map(p => `${sx(p[xKey]).toFixed(1)},${sy(p[yKey]).toFixed(1)}`).join(" ");
  const poly = document.createElementNS(NS, "polyline");
  poly.setAttribute("fill", "none");
  poly.setAttribute("stroke", color || "#06B6D4");
  poly.setAttribute("stroke-width", "2.5");
  poly.setAttribute("points", pathPts);
  svg.appendChild(poly);

  pts.forEach(p => {
    const c = document.createElementNS(NS, "circle");
    c.setAttribute("cx", sx(p[xKey])); c.setAttribute("cy", sy(p[yKey]));
    c.setAttribute("r", "3.2");
    c.setAttribute("fill", color || "#06B6D4");
    svg.appendChild(c);
  });

  const xl = document.createElementNS(NS, "text");
  xl.setAttribute("x", (padL + W - padR) / 2); xl.setAttribute("y", H - 8);
  xl.setAttribute("text-anchor", "middle");
  xl.setAttribute("fill", txtCol);
  xl.setAttribute("font-size", "11.5");
  xl.textContent = `${xLabel} (${minX.toFixed(2)} \u2192 ${maxX.toFixed(2)})`;
  svg.appendChild(xl);

  container.appendChild(svg);
}

// ---------- PES Scan & Optimizer ----------
async function runCurveScan(){
  const zmatrix = $("zmatrix-input").value.trim();
  const scan_type = $("scan-type").value;
  const {ok, data} = await postJSON("/api/curve", { zmatrix, molecule_id: currentMoleculeId, scan_type });
  if (!ok || !data.success) return;
  $("pes-title").textContent = data.curve.title;
  renderSVGLinePlot($("pes-svg-box"), data.curve.points, "coordinate", "e_total", data.curve.x_label, "#06B6D4");
}
$("btn-scan").onclick = runCurveScan;
$("scan-type").onchange = runCurveScan;

async function runOptimizer(distortFirst = false){
  if (distortFirst) $("btn-distort").click();
  const zmatrix = $("zmatrix-input").value.trim();
  const {ok, data} = await postJSON("/api/optimize", {
    zmatrix,
    molecule_id: currentMoleculeId,
    molecule_name: currentMoleculeName
  });
  if (!ok || !data.success) return;
  const opt = data.optimization;
  $("opt-metrics").innerHTML = `
    <div style="padding:12px;background:var(--panel-alt);border:1px solid var(--border);border-radius:6px">
      <div class="tel-label">INITIAL ENERGY</div>
      <div class="tel-val mono">${opt.before.e_total.toFixed(4)} <span class="tel-unit">kcal/mol</span></div>
    </div>
    <div style="padding:12px;background:var(--panel-alt);border:1px solid var(--border);border-radius:6px">
      <div class="tel-label">RELAXED ENERGY</div>
      <div class="tel-val mono" style="color:var(--emerald)">${opt.after.e_total.toFixed(4)} <span class="tel-unit">kcal/mol</span></div>
    </div>
    <div style="padding:12px;background:var(--panel-alt);border:1px solid var(--border);border-radius:6px">
      <div class="tel-label">ENERGY DROP (&Delta;E)</div>
      <div class="tel-val mono" style="color:var(--accent)">-${Math.abs(opt.energy_drop).toFixed(4)} <span class="tel-unit">kcal/mol</span></div>
    </div>
    <div style="padding:12px;background:var(--panel-alt);border:1px solid var(--border);border-radius:6px">
      <div class="tel-label">CONVERGENCE STEPS</div>
      <div class="tel-val mono">${opt.iterations} <span class="tel-unit">steps</span></div>
    </div>
  `;
  renderSVGLinePlot($("opt-svg-box"), opt.trajectory, "iteration", "e_total", "Steepest Descent Step", "#10B981");

  $("opt-table-box").innerHTML = `
    <table>
      <thead><tr><th>Atom</th><th class="num">r Before (Å)</th><th class="num">r After (Å)</th><th class="num">θ Before (°)</th><th class="num">θ After (°)</th></tr></thead>
      <tbody>
        ${(opt.coord_diffs || []).map(r => `
          <tr>
            <td class="mono">${r.atom}</td>
            <td class="num">${r.r_before}</td>
            <td class="num">${r.r_after}</td>
            <td class="num">${r.a_before !== null ? r.a_before : "-"}</td>
            <td class="num">${r.a_after !== null ? r.a_after : "-"}</td>
          </tr>
        `).join("")}
      </tbody>
    </table>
  `;
}
$("btn-opt-distort").onclick = () => runOptimizer(true);
$("btn-opt-run").onclick = () => runOptimizer(false);

// ---------- History ----------
async function loadHistory(){
  historyRows = await fetch("/api/history").then(r => r.json());
  renderHistory();
}
function renderHistory(){
  const f = $("filter").value.trim().toLowerCase();
  const rows = historyRows.filter(r => !f || (r.molecule_name || "").toLowerCase().includes(f) || (r.formula || "").toLowerCase().includes(f));
  $("history").innerHTML = `
    <table>
      <thead>
        <tr><th>Molecule</th><th>Formula</th><th class="num">Atoms</th><th class="num">E_stretch</th><th class="num">E_bend</th><th class="num">E_torsion</th><th class="num">E_vdW</th><th class="num">E_elec</th><th class="num">E_total</th><th>Timestamp</th></tr>
      </thead>
      <tbody>
        ${rows.map((r, idx) => `
          <tr style="cursor:pointer" data-hidx="${idx}">
            <td style="font-weight:600">${r.molecule_name}</td>
            <td class="mono">${r.formula || "-"}</td>
            <td class="num">${r.atom_count || 3}</td>
            <td class="num">${Number(r.e_stretch).toFixed(3)}</td>
            <td class="num">${Number(r.e_bend).toFixed(3)}</td>
            <td class="num">${Number(r.e_torsion).toFixed(3)}</td>
            <td class="num">${Number(r.e_vdw).toFixed(3)}</td>
            <td class="num">${Number(r.e_elec).toFixed(3)}</td>
            <td class="num" style="font-weight:700;color:var(--accent)">${Number(r.e_total).toFixed(3)}</td>
            <td style="color:var(--muted)">${r.checked_at}</td>
          </tr>
        `).join("")}
      </tbody>
    </table>
  `;
  document.querySelectorAll("[data-hidx]").forEach(tr => {
    tr.onclick = () => {
      const r = rows[parseInt(tr.getAttribute("data-hidx"), 10)];
      if (r && r.zmatrix_text){
        currentMoleculeId = r.molecule_id || "CUSTOM";
        currentMoleculeName = r.molecule_name;
        $("zmatrix-input").value = r.zmatrix_text;
        openTab("check");
        runCalculation(false);
      }
    };
  });
}
$("filter").oninput = renderHistory;
$("export").onclick = async () => {
  const {ok, data} = await postJSON("/api/export");
  toast(ok ? "Exported CSV to " + data.path : (data.error || "Export failed"));
};
$("clear").onclick = async () => {
  await postJSON("/api/history/clear");
  loadHistory();
  toast("Cleared SQLite log.");
};

$("copy-xyz").onclick = async () => {
  if (lastResult && lastResult.xyz_string && navigator.clipboard){
    await navigator.clipboard.writeText(lastResult.xyz_string);
    toast("Copied Cartesian .XYZ coordinates");
  }
};

async function loadPythonSource(){
  const res = await fetch("/api/source");
  if (res.ok){
    pythonSourceCode = await res.text();
    $("py-code-viewer").textContent = pythonSourceCode;
  }
}
$("copy-py").onclick = async () => {
  if (!pythonSourceCode) await loadPythonSource();
  if (pythonSourceCode && navigator.clipboard){
    await navigator.clipboard.writeText(pythonSourceCode);
    toast("Copied mm_calculator.py source code");
  }
};

async function initApp(){
  const res = await fetch("/api/presets");
  const data = await res.json();
  presetsCache = { ...(data.presets || {}), ...(data.macromolecules || {}) };
  const sel = $("preset-select");
  const g1 = document.createElement("optgroup");
  g1.label = "Small Reference Molecules (2–8 Atoms)";
  Object.entries(data.presets || {}).forEach(([id, info]) => {
    const o = document.createElement("option");
    o.value = id; o.textContent = info.name;
    g1.appendChild(o);
  });
  const g2 = document.createElement("optgroup");
  g2.label = "Macromolecules & Polymers (122–482 Atoms)";
  Object.entries(data.macromolecules || {}).forEach(([id, info]) => {
    const o = document.createElement("option");
    o.value = id; o.textContent = info.name;
    g2.appendChild(o);
  });
  sel.append(g1, g2);
  sel.onchange = () => loadPreset(sel.value);
  loadPreset("H2O2");
  loadPythonSource();
}

function loadPreset(id){
  const p = presetsCache[id];
  if (!p) return;
  currentMoleculeId = id;
  currentMoleculeName = p.name;
  $("zmatrix-input").value = p.zmatrix;
  runCalculation(false);
}

initApp();
</script>
</body>
</html>
"""


# =====================================================================
#  6. FALLBACK HTTP HANDLER & PYWEBVIEW DESKTOP LAUNCHER
# =====================================================================
class FallbackMMHandler(BaseHTTPRequestHandler):
    def log_message(self, format: str, *args: Any) -> None:
        pass

    def _send_json(self, payload: Any, status: int = 200) -> None:
        raw = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def _read_json(self) -> Dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0:
            return {}
        return json.loads(self.rfile.read(length).decode("utf-8"))

    def do_GET(self) -> None:
        path = urllib.parse.urlparse(self.path).path
        if path in ("/", "/index.html"):
            raw = PAGE.encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)
        elif path == "/api/source":
            raw = get_source_code_text().encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/plain; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)
        elif path == "/api/presets":
            self._send_json({"success": True, "presets": PRESET_MOLECULES, "macromolecules": MACROMOLECULE_PRESETS})
        elif path == "/api/history":
            self._send_json(get_history_rows())
        elif path == "/api/stats":
            self._send_json(get_stats_dict())
        else:
            self._send_json({"error": "Not found"}, 404)

    def do_POST(self) -> None:
        path = urllib.parse.urlparse(self.path).path
        try:
            body = self._read_json()
            if path == "/api/calculate":
                calc = evaluate_molecule(
                    zmatrix_str=body.get("zmatrix"),
                    molecule_id=body.get("molecule_id", "CUSTOM"),
                    molecule_name=body.get("molecule_name"),
                )
                if body.get("save", True):
                    save_to_history(calc)
                self._send_json({"success": True, "calculation": calc})
            elif path == "/api/generate-macromolecule":
                fam = body.get("family", "alkane")
                units = int(body.get("units", 40))
                if fam == "polyalanine":
                    zm, name = generate_polyalanine_helix_zmatrix(units), f"Polyalanine alpha-Helix (Ala){units}"
                elif fam == "peg":
                    zm, name = generate_peg_zmatrix(units), f"Polyethylene Glycol PEG-{units}"
                elif fam == "ptfe":
                    zm, name = generate_ptfe_zmatrix(units), f"PTFE Fluoropolymer C{units}F{2*units+2}"
                else:
                    zm, name = generate_alkane_zmatrix(units), f"Polyethylene Alkane n-C{units}H{2*units+2}"
                calc = evaluate_molecule(zmatrix_str=zm, molecule_id="CUSTOM", molecule_name=name)
                if body.get("save", False):
                    save_to_history(calc)
                self._send_json({"success": True, "calculation": calc})
            elif path == "/api/curve":
                curve = scan_pes_curve(
                    zmatrix_str=body.get("zmatrix", PRESET_MOLECULES["H2O2"]["zmatrix"]),
                    molecule_id=body.get("molecule_id", "H2O2"),
                    scan_type=body.get("scan_type", "bond"),
                    atom_index=int(body.get("atom_index", 2)),
                )
                self._send_json({"success": True, "curve": curve})
            elif path == "/api/optimize":
                opt = optimize_geometry_steepest_descent(
                    zmatrix_str=body.get("zmatrix", PRESET_MOLECULES["H2O2"]["zmatrix"]),
                    molecule_id=body.get("molecule_id", "CUSTOM"),
                    molecule_name=body.get("molecule_name"),
                )
                save_to_history(opt["after"])
                self._send_json({"success": True, "optimization": opt})
            elif path == "/api/history/clear":
                with db() as conn:
                    conn.execute("DELETE FROM history")
                self._send_json({"ok": True})
            elif path == "/api/export":
                csv_path, err = export_history_csv()
                if err:
                    self._send_json({"error": err}, 400)
                else:
                    self._send_json({"path": csv_path})
            else:
                self._send_json({"error": "Not found"}, 404)
        except Exception as exc:
            self._send_json({"success": False, "error": str(exc)}, 400)


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def run_server(port: int) -> None:
    if app is not None:
        app.run(host="127.0.0.1", port=port, debug=False, use_reloader=False)
    else:
        server = ThreadingHTTPServer(("127.0.0.1", port), FallbackMMHandler)
        server.serve_forever()


def wait_for_server(port: int, timeout: float = 10.0) -> bool:
    end = time.time() + timeout
    while time.time() < end:
        try:
            with socket.create_connection(("127.0.0.1", port), timeout=0.3):
                return True
        except OSError:
            time.sleep(0.1)
    return False


def run_cli_benchmark() -> None:
    print("=" * 78)
    print("  MMFORCEFIELD STUDIO - PYTHON BENCHMARK (2 TO 482 ATOMS)")
    print("=" * 78)
    init_db()
    for mol_id, info in {**PRESET_MOLECULES, **MACROMOLECULE_PRESETS}.items():
        res = evaluate_molecule(zmatrix_str=info["zmatrix"], molecule_id=mol_id, molecule_name=info["name"])
        save_to_history(res)
        tc = res["total_counts"]
        print(f"\n[{mol_id}] {info['name']} ({tc['atoms']} atoms, {tc['non_bonded']:,} non-bonded pairs, {res['compute_time_ms']} ms)")
        print(f"  E_stretch : {res['e_stretch']:12.5f} kcal/mol")
        print(f"  E_bend    : {res['e_bend']:12.5f} kcal/mol")
        print(f"  E_torsion : {res['e_torsion']:12.5f} kcal/mol")
        print(f"  E_vdW     : {res['e_vdw']:12.5f} kcal/mol")
        print(f"  E_elec    : {res['e_elec']:12.5f} kcal/mol")
        print(f"  --------------------------------------")
        print(f"  E_total   : {res['e_total']:12.5f} kcal/mol")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="MMForceField Studio Desktop Web-App")
    parser.add_argument("--cli", action="store_true", help="Run terminal benchmark suite instead of opening the desktop app")
    parser.add_argument("--port", type=int, default=0, help="Optional fixed port (default: automatic free port)")
    args = parser.parse_args()

    if args.cli:
        run_cli_benchmark()
    else:
        init_db()
        port = args.port if args.port > 0 else free_port()
        url = f"http://127.0.0.1:{port}"

        try:
            import webview
        except ImportError:
            webview = None

        if webview:
            threading.Thread(target=run_server, args=(port,), daemon=True).start()
            wait_for_server(port)
            webview.create_window(
                "MMForceField Studio — 3D Molecular Mechanics Workbench",
                url,
                width=1360,
                height=880,
                min_size=(640, 620),
                text_select=True,
            )
            webview.start()
        else:
            print(f"Opening {url} in your browser (install 'pywebview' to open in a native desktop window). Close this window to quit.")
            threading.Timer(1.0, lambda: webbrowser.open(url)).start()
            run_server(port)
