#!/usr/bin/env python3
"""
Evalúa un dominio target (archivo PDB + intervalo de residuos) contra los rangos
precalculados (synthcluster_*.csv) de un dominio source CATH (7 caracteres,
o seleccionado automáticamente por menor ángulo en la base de datos), reportando
ComPa Center Score, componentes RCC penalizantes, perfil por residuo y gráfica diagnóstica.
"""
import argparse
import csv
import gzip
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import twoRCC_v2 as rcc

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}

CLIQUE_CLASS_DEFINITIONS = {
    "3_ninguno_contiguo":                  (3, [1, 1, 1]),
    "2_contiguos_1_suelto":                (3, [2, 1]),
    "3_contiguos":                         (3, [3]),
    "4_ninguno_contiguo":                  (4, [1, 1, 1, 1]),
    "2_contiguos_2_sueltos":               (4, [2, 1, 1]),
    "2_contiguos_2_contiguos":           (4, [2, 2]),
    "3_contiguos_1_suelto":                (4, [3, 1]),
    "4_contiguos":                         (4, [4]),
    "5_ninguno_contiguo":                  (5, [1, 1, 1, 1, 1]),
    "2_contiguos_3_sueltos":               (5, [2, 1, 1, 1]),
    "3_contiguos_2_sueltos":               (5, [3, 1, 1]),
    "4_contiguos_1_suelto":                (5, [4, 1]),
    "2_contiguos_2_contiguos_1_suelto":    (5, [2, 2, 1]),
    "3_contiguos_2_contiguos":             (5, [3, 2]),
    "5_contiguos":                         (5, [5]),
    "6_ninguno_contiguo":                  (6, [1, 1, 1, 1, 1, 1]),
    "2_contiguos_4_sueltos":               (6, [2, 1, 1, 1, 1]),
    "3_contiguos_3_sueltos":               (6, [3, 1, 1, 1]),
    "2_contiguos_2_contiguos_2_sueltos":   (6, [2, 2, 1, 1]),
    "4_contiguos_2_sueltos":               (6, [4, 1, 1]),
    "3_contiguos_2_contiguos_1_suelto":    (6, [3, 2, 1]),
    "5_contiguos_1_suelto":                (6, [5, 1]),
    "2_contiguos_2_contiguos_2_contiguos": (6, [2, 2, 2]),
    "4_contiguos_2_contiguos":             (6, [4, 2]),
    "3_contiguos_3_contiguos":             (6, [3, 3]),
    "6_contiguos":                         (6, [6]),
}

RCC_PATTERNS: list[tuple[int, str]] = [
    (3, "3_ninguno_contiguo"),
    (3, "2_contiguos_1_suelto"),
    (3, "3_contiguos"),
    (4, "4_ninguno_contiguo"),
    (4, "2_contiguos_2_sueltos"),
    (4, "2_contiguos_2_contiguos"),
    (4, "3_contiguos_1_suelto"),
    (4, "4_contiguos"),
    (5, "5_ninguno_contiguo"),
    (5, "2_contiguos_3_sueltos"),
    (5, "3_contiguos_2_sueltos"),
    (5, "4_contiguos_1_suelto"),
    (5, "2_contiguos_2_contiguos_1_suelto"),
    (5, "3_contiguos_2_contiguos"),
    (5, "5_contiguos"),
    (6, "6_ninguno_contiguo"),
    (6, "2_contiguos_4_sueltos"),
    (6, "3_contiguos_3_sueltos"),
    (6, "2_contiguos_2_contiguos_2_sueltos"),
    (6, "4_contiguos_2_sueltos"),
    (6, "3_contiguos_2_contiguos_1_suelto"),
    (6, "5_contiguos_1_suelto"),
    (6, "2_contiguos_2_contiguos_2_contiguos"),
    (6, "4_contiguos_2_contiguos"),
    (6, "3_contiguos_3_contiguos"),
    (6, "6_contiguos"),
]

PATTERN_TO_RCC_IDX: dict[tuple[int, str], int] = {
    pair: idx for idx, pair in enumerate(RCC_PATTERNS)
}

CATH_NUM = {"A": 1, "B": 2, "Ab": 3, "P": 4, "S": 6}
NUM_TO_CATH = {v: k for k, v in CATH_NUM.items()}
ALL_CLASSES = ["A", "B", "Ab", "P"]

# Rutas por defecto
DB_YEAST = Path("d7NoLat_yeast.rcc")
CLUSTER_DIRS = [
    Path("SynthClusters"),
    Path("results"),
    Path("../Transiciones"),
    Path("."),
]


def detect_first_chain(pdb_path: Path) -> str:
    opener = gzip.open if pdb_path.suffix == ".gz" else open
    with opener(pdb_path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("ATOM  ") and len(line) > 21:
                chain = line[21].strip()
                return chain if chain else "A"
    return "A"


def parse_exported_cliques_file(filepath: Path) -> dict[int, Counter]:
    """Lee el archivo de rcc.export_cliques_to_file y devuelve {rcc_idx (0..25): Counter({residuo: freq})}."""
    rcc_residues: dict[int, Counter] = {i: Counter() for i in range(26)}

    with open(filepath, errors="ignore") as f:
        for raw_line in f:
            parts = raw_line.strip().split()
            if len(parts) < 3 or parts[0] not in {"3", "4", "5", "6"}:
                continue

            size = int(parts[0])
            pattern = parts[1].strip().lower()
            rcc_idx = PATTERN_TO_RCC_IDX.get((size, pattern))
            if rcc_idx is None:
                continue

            residues = [r.strip() for r in "".join(parts[2:]).split(",") if r.strip()]
            rcc_residues[rcc_idx].update(residues)

    return rcc_residues

def resolve_pdb_path(pdb_input: str | Path) -> Path:
    """Resuelve la ruta del PDB aceptando nombres con o sin extensión (.pdb, .pdb.gz, .ent)."""
    p = Path(str(pdb_input).strip())
    if p.exists():
        return p

    # Si no tiene extensión (o no existe tal cual), probar extensiones habituales
    candidates = [
        p.with_suffix(".pdb"),
        Path(f"{p}.pdb"),
        Path(f"{p}.pdb.gz"),
        Path(f"{p}.ent"),
        p.parent / f"{p.name.upper()}.pdb",
        p.parent / f"{p.name.lower()}.pdb",
    ]
    for cand in candidates:
        if cand.exists():
            return cand

    raise FileNotFoundError(
        f"No se encontró el archivo PDB '{pdb_input}' (ni con extensiones .pdb / .pdb.gz / .ent)."
    )

def compute_structure_rcc(
    pdb_path: Path,
    chain: str | None,
    boundaries: str | None,
    save_cliques: Path | None = None,
):
    """Calcula el vector RCC (26D) y extrae los residuos numerados por clase vía export_cliques_to_file."""
    if not pdb_path.exists():
        raise FileNotFoundError(f"No se encontró el archivo PDB: {pdb_path}")

    chain_id = chain or detect_first_chain(pdb_path)
    pdb_dir = f"{pdb_path.parent}/" if str(pdb_path.parent) != "." else "./"

    res, _, cliques, _, vec = rcc.process_protein(
        pdb_path.name,
        chain_id,
        "backbone",
        False,
        7.0,
        "avg",
        boundaries=boundaries,
        pdb_dir=pdb_dir,
    )
    if vec is None:
        raise ValueError(f"No se pudo calcular el vector RCC para {pdb_path.name} (cadena {chain_id}).")

    clean_id = re.sub(r"[^A-Za-z0-9]", "", pdb_path.stem) + chain_id
    tmp_path = Path(f"tmprcc_{clean_id}_{os.getpid()}.txt")

    try:
        rcc.export_cliques_to_file(vec, res, cliques, str(tmp_path))
        rcc_residue_map = parse_exported_cliques_file(tmp_path)

        if save_cliques is not None:
            save_cliques.parent.mkdir(parents=True, exist_ok=True)
            tmp_path.replace(save_cliques)
    finally:
        tmp_path.unlink(missing_ok=True)

    return chain_id, rcc_residue_map, np.array(vec, dtype=int)


def load_db(db_path: Path) -> dict[str, tuple[np.ndarray, str]]:
    """Carga la base de datos de dominios {dom_id: (vec_26d, cath_label)}."""
    if not db_path.exists():
        raise FileNotFoundError(f"No se encontró la base de datos: {db_path}")

    db_lookup: dict[str, tuple[np.ndarray, str]] = {}
    with open(db_path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader, None)
        if not header:
            return db_lookup

        for row in reader:
            if not row or len(row) < 27:
                continue
            dom_id = row[0].strip()
            vec = np.array(list(map(float, row[1:27])))
            cath_raw = row[27].strip() if len(row) > 27 else ""
            if cath_raw.isdigit():
                cath_label = NUM_TO_CATH.get(int(cath_raw), cath_raw)
            else:
                cath_label = cath_raw if cath_raw else "?"
            db_lookup[dom_id] = (vec, cath_label)
    return db_lookup


def compute_angle_deg(u: np.ndarray, v: np.ndarray) -> float:
    """Calcula el ángulo geodésico en grados entre dos vectores RCC."""
    nu = np.linalg.norm(u)
    nv = np.linalg.norm(v)
    if nu == 0 or nv == 0:
        return float("nan")
    cos_theta = np.clip(np.dot(u, v) / (nu * nv), -1.0, 1.0)
    return float(np.degrees(np.arccos(cos_theta)))


def parse_transition_from_filename(filename: str) -> tuple[str, str]:
    """Extrae (seed_class, goal_class) desde nombres como synthcluster_AAb_dirichlet.csv o rangos_clusters_A_Ab.csv."""
    stem = Path(filename).stem
    for token in stem.split("_"):
        for s_cls in ALL_CLASSES:
            for g_cls in ALL_CLASSES:
                if token == s_cls + g_cls:
                    return s_cls, g_cls

    # Respaldo si las clases vienen separadas por guion bajo (ej. synthcluster_A_Ab_dirichlet.csv)
    parts = stem.split("_")
    for i in range(len(parts) - 1):
        if parts[i] in ALL_CLASSES and parts[i + 1] in ALL_CLASSES:
            return parts[i], parts[i + 1]

    return "?", "?"


def discover_rangos_files(search_dirs: list[Path], goal_filter: str | None = None) -> list[tuple[str, str, Path]]:
    """Localiza todos los archivos synthcluster_*.csv sin duplicados."""
    discovered: list[tuple[str, str, Path]] = []
    seen_names: set[str] = set()

    for folder in search_dirs:
        if not folder.exists() or not folder.is_dir():
            continue
        for c_file in sorted(folder.glob("synthcluster_*.csv")):
            if c_file.name in seen_names:
                continue
            s_cls, g_cls = parse_transition_from_filename(c_file.name)
            if goal_filter and g_cls != goal_filter:
                continue
            seen_names.add(c_file.name)
            discovered.append((s_cls, g_cls, c_file))

    return discovered


def parse_range_row(row: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Convierte las columnas '[min,max]' de una fila en dos arreglos numpy de 26 elementos."""
    mins = np.zeros(26, dtype=int)
    maxs = np.zeros(26, dtype=int)
    for i in range(26):
        lo, hi = row[i + 1].strip().strip("[]").split(",")
        mins[i] = int(lo)
        maxs[i] = int(hi)
    return mins, maxs


def find_cluster_for_source(
    source_dom: str,
    rangos_files: list[tuple[str, str, Path]],
) -> tuple[str, list[tuple[str, str, np.ndarray, np.ndarray, str]]]:
    """
    Busca las entradas de `source_dom` (insensible a mayúsculas/minúsculas) en los archivos de rangos.
    Devuelve (canonical_source_dom, lista_de_matches).
    """
    query_lower = source_dom.strip().lower()
    canonical_dom = source_dom.strip()
    matches = []

    for s_cls, g_cls, c_file in rangos_files:
        with open(c_file, newline="", encoding="utf-8") as f:
            reader = csv.reader(f)
            next(reader, None)
            for row in reader:
                if not row or len(row) < 27:
                    continue
                cid = row[0].strip()
                dom_base = cid[:-8] if cid.lower().endswith("_cluster") else cid
                if dom_base.lower() == query_lower:
                    canonical_dom = dom_base
                    mins, maxs = parse_range_row(row)
                    matches.append((s_cls, g_cls, mins, maxs, c_file.name))
                    break

    return canonical_dom, matches


def load_all_available_clusters(
    rangos_files: list[tuple[str, str, Path]],
) -> dict[str, list[tuple[str, str, np.ndarray, np.ndarray, str]]]:
    """Carga todos los cúmulos disponibles agrupados por dominio base (ej. '1a0aA00')."""
    all_clusters: dict[str, list[tuple[str, str, np.ndarray, np.ndarray, str]]] = defaultdict(list)

    for s_cls, g_cls, c_file in rangos_files:
        with open(c_file, newline="", encoding="utf-8") as f:
            reader = csv.reader(f)
            next(reader, None)
            for row in reader:
                if not row or len(row) < 27:
                    continue
                cid = row[0].strip()
                dom_id = cid[:-8] if cid.lower().endswith("_cluster") else cid
                mins, maxs = parse_range_row(row)
                all_clusters[dom_id].append((s_cls, g_cls, mins, maxs, c_file.name))

    return all_clusters


def _residue_sort_key(res_label: str) -> tuple[int, str]:
    m = re.search(r"(-?\d+)", res_label)
    return (int(m.group(1)) if m else 0, res_label)


def evaluate_compa_center_and_explain(
    v_test: np.ndarray,
    rcc_min: np.ndarray,
    rcc_max: np.ndarray,
    rcc_residue_map: dict[int, Counter],
):
    """
    Calcula coverage, distance y ComPa Center Score continuo [0, 1000]:
        mu_i = (min_i + max_i) / 2
        w_i  = max((max_i - min_i) / 2, 1)
        z_i  = |x_i - mu_i| / w_i
        compa_center = (1000 / 26) * sum(1 / (1 + z_i^2))
    Además identifica qué componentes RCC reducen el puntaje.
    """
    in_range = (v_test >= rcc_min) & (v_test <= rcc_max)
    coverage = float(np.mean(in_range))
    excess = np.maximum(v_test - rcc_max, 0)
    deficit = np.maximum(rcc_min - v_test, 0)
    distance = int(np.sum(excess + deficit))

    mu = (rcc_min + rcc_max) / 2.0
    w = np.maximum((rcc_max - rcc_min) / 2.0, 1.0)
    z = np.abs(v_test - mu) / w

    max_pts_per_dim = 1000.0 / 26.0
    dim_scores = max_pts_per_dim / (1.0 + z ** 2)
    dim_losses = max_pts_per_dim - dim_scores
    compa_center = float(np.sum(dim_scores))

    penalties = []
    for i in range(26):
        loss_i = float(dim_losses[i])
        if loss_i <= 0.05:
            continue

        if v_test[i] > rcc_max[i]:
            tipo = "EXCESO (>max)"
        elif v_test[i] < rcc_min[i]:
            tipo = "DÉFICIT (<min)"
        elif v_test[i] > mu[i]:
            tipo = "DESV. SUP."
        else:
            tipo = "DESV. INF."

        size, pattern = RCC_PATTERNS[i]
        counts = rcc_residue_map.get(i, Counter())
        ordered = sorted(counts.items(), key=lambda kv: _residue_sort_key(kv[0]))
        residues = [f"{res_id} (x{n})" if n > 1 else res_id for res_id, n in ordered]

        penalties.append({
            "rcc_idx": i,
            "rcc": f"RCC{i+1}",
            "patron": f"{size} res: {pattern}",
            "tipo": tipo,
            "valor_test": int(v_test[i]),
            "centroide": round(float(mu[i]), 1),
            "rango_esperado": f"[{int(rcc_min[i])}, {int(rcc_max[i])}]",
            "z_score": round(float(z[i]), 2),
            "perdida_pts": round(loss_i, 2),
            "dist_fuera": int(excess[i] + deficit[i]),
            "residuos": residues,
        })

    penalties.sort(key=lambda x: x["perdida_pts"], reverse=True)
    return coverage, distance, compa_center, dim_losses, penalties


def extract_chain_sequence(pdb_path: Path, chain_id: str, boundaries: str | None = None) -> dict[int, str]:
    """Extrae {res_num: res_name_3letras} del primer modelo del PDB para la cadena evaluada."""
    opener = gzip.open if pdb_path.suffix == ".gz" else open
    segments = rcc.parse_boundaries(boundaries)
    residue_map: dict[int, str] = {}

    with opener(pdb_path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            if line[21].strip() != chain_id:
                continue
            try:
                res_seq = int(line[22:26].strip())
            except ValueError:
                continue
            if segments is not None and not any(s <= res_seq <= e for s, e in segments):
                continue
            if res_seq not in residue_map:
                residue_map[res_seq] = line[17:20].strip()

    return residue_map


def compute_weighted_residue_loss(
    dim_losses: np.ndarray,
    rcc_residue_map: dict[int, Counter],
    pdb_residues: dict[int, str],
) -> dict[int, float]:
    """Calcula la penalización ComPa Center promedio ponderada por residuo a través de los 26 RCC."""
    weighted_sum: dict[int, float] = defaultdict(float)
    total_appearances: dict[int, int] = defaultdict(int)

    for i in range(26):
        loss_i = float(dim_losses[i])
        counts = rcc_residue_map.get(i)
        if not counts:
            continue
        for res_label, freq in counts.items():
            match = re.search(r"-?\d+", res_label)
            if not match:
                continue
            res_num = int(match.group())
            weighted_sum[res_num] += freq * loss_i
            total_appearances[res_num] += freq

    residue_scores: dict[int, float] = {}
    for res_num in pdb_residues:
        n_cliques = total_appearances.get(res_num, 0)
        residue_scores[res_num] = (weighted_sum[res_num] / n_cliques) if n_cliques > 0 else 0.0

    return residue_scores


def plot_rcc_and_sequence_profile(
    pdb_path: Path,
    chain_id: str,
    v_test: np.ndarray,
    dim_losses: np.ndarray,
    rcc_residue_map: dict[int, Counter],
    cluster_title: str,
    output_png: Path,
    boundaries: str | None = None,
):
    """Genera figura combinada: 26 RCCs arriba (verde->rojo por pérdida ComPa) y perfil por secuencia abajo."""
    max_loss = float(np.max(dim_losses))

    pdb_residues = extract_chain_sequence(pdb_path, chain_id, boundaries=boundaries)
    if not pdb_residues:
        print(f"[AVISO] No se pudieron extraer residuos de {pdb_path.name} para graficar.")
        return

    residue_scores = compute_weighted_residue_loss(dim_losses, rcc_residue_map, pdb_residues)
    sorted_res_nums = sorted(pdb_residues.keys())

    cmap = LinearSegmentedColormap.from_list(
        "green_to_red",
        [(0.10, 0.65, 0.25), (0.98, 0.85, 0.20), (0.85, 0.15, 0.15)],
    )
    norm = Normalize(vmin=0.0, vmax=max(max_loss, 1.0))

    fig = plt.figure(figsize=(22, 8.5))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.05, 1.85], hspace=0.35)

    # ------------------------------------------------------------------
    # Panel superior: Diagrama de los 26 tipos de clique
    # ------------------------------------------------------------------
    ax_top = fig.add_subplot(gs[0])
    ax_top.set_aspect("equal")
    ax_top.axis("off")

    radio = 0.40
    spacing = 1.25
    class_order = rcc.VECTOR_CLASS_ORDER

    for idx, name in enumerate(class_order):
        n, comps = CLIQUE_CLASS_DEFINITIONS[name]
        cx = idx * spacing
        cy = 0.0

        loss_val = float(dim_losses[idx])
        count_val = int(v_test[idx])
        color = cmap(norm(loss_val)) if max_loss > 0 else cmap(0.0)

        angles = np.linspace(np.pi / 2, 2 * np.pi + np.pi / 2, n, endpoint=False)
        verts = [(cx + radio * np.cos(a), cy + radio * np.sin(a)) for a in angles]

        poly = plt.Polygon(verts, facecolor=color, edgecolor="none", alpha=0.88, zorder=1)
        ax_top.add_patch(poly)

        xs, ys = zip(*verts)
        ax_top.scatter(xs, ys, s=26, c="black", zorder=4)

        solid_edges = set()
        start = 0
        for c in comps:
            for k in range(start, start + c - 1):
                solid_edges.add((k, k + 1))
            start += c

        for i in range(n):
            for j in range(i + 1, n):
                x1, y1 = verts[i]
                x2, y2 = verts[j]
                if (i, j) in solid_edges or (j, i) in solid_edges:
                    ax_top.plot([x1, x2], [y1, y2], "k-", linewidth=2.5, zorder=3)
                else:
                    ax_top.plot([x1, x2], [y1, y2], "gray", linestyle="--", linewidth=0.9, zorder=2)

        ax_top.text(
            cx,
            cy + radio + 0.14,
            str(count_val),
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
            color="#111111",
        )
        bottom_lbl = f"RCC{idx + 1}\n(-{loss_val:.1f})" if loss_val >= 0.5 else f"RCC{idx + 1}"
        ax_top.text(
            cx,
            cy - radio - 0.14,
            bottom_lbl,
            ha="center",
            va="top",
            fontsize=7.5,
            color="#8b0000" if loss_val >= 5.0 else "#333333",
            fontweight="bold" if loss_val >= 5.0 else "normal",
        )

    ax_top.set_xlim(-0.7, (len(class_order) - 1) * spacing + 0.7)
    ax_top.set_ylim(-1.05, 1.05)
    ax_top.set_title(
        f"{cluster_title}  |  Cuenta de cliques por RCC (arriba) y pérdida ComPa Center (color)",
        fontsize=12,
        fontweight="bold",
        pad=10,
    )

    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax_top, orientation="vertical", fraction=0.015, pad=0.01, aspect=12)
    cbar.set_label("Pérdida ComPa (pts)", fontsize=9)

    # ------------------------------------------------------------------
    # Panel inferior: Perfil de secuencia
    # ------------------------------------------------------------------
    ax_bot = fig.add_subplot(gs[1])

    x_ticks = sorted_res_nums
    x_labels = []
    step_label = 20 if len(sorted_res_nums) <= 350 else 40
    for idx, r in enumerate(sorted_res_nums):
        one_letter = THREE_TO_ONE.get(pdb_residues[r], "X")
        if idx % step_label == 0:
            x_labels.append(f"{one_letter}\n{r}")
        else:
            x_labels.append(one_letter)

    segments_x, segments_y = [], []
    curr_x = [sorted_res_nums[0]]
    curr_y = [residue_scores[sorted_res_nums[0]]]

    for i in range(1, len(sorted_res_nums)):
        r = sorted_res_nums[i]
        prev_r = sorted_res_nums[i - 1]
        if r == prev_r + 1:
            curr_x.append(r)
            curr_y.append(residue_scores[r])
        else:
            segments_x.append(curr_x)
            segments_y.append(curr_y)
            curr_x = [r]
            curr_y = [residue_scores[r]]
    segments_x.append(curr_x)
    segments_y.append(curr_y)

    for sx, sy in zip(segments_x, segments_y):
        ax_bot.plot(sx, sy, linestyle="-", color="#2b5c8f", linewidth=1.6, zorder=2)
        pt_colors = [cmap(norm(val)) if max_loss > 0 else cmap(0.0) for val in sy]
        ax_bot.scatter(sx, sy, c=pt_colors, edgecolors="#222222", linewidths=0.4, s=26, zorder=3)

    top_res = sorted(
        [(r, sc) for r, sc in residue_scores.items() if sc > 0],
        key=lambda kv: kv[1],
        reverse=True,
    )[:5]
    for r, sc in top_res:
        aa = THREE_TO_ONE.get(pdb_residues[r], "X")
        ax_bot.annotate(
            f"{aa}{r} (-{sc:.1f})",
            xy=(r, sc),
            xytext=(0, 7),
            textcoords="offset points",
            ha="center",
            fontsize=8,
            fontweight="bold",
            color="#8b0000",
        )

    ax_bot.set_xticks(x_ticks)
    ax_bot.set_xticklabels(x_labels, fontsize=7.5 if len(sorted_res_nums) <= 250 else 6)
    ax_bot.set_xlim(sorted_res_nums[0] - 1, sorted_res_nums[-1] + 1)
    ax_bot.set_ylim(bottom=0)
    ax_bot.set_xlabel(f"Secuencia ({pdb_path.stem} - cadena {chain_id})", fontsize=11)
    ax_bot.set_ylabel("Penalización ComPa Promedio Ponderada", fontsize=11)
    ax_bot.set_title(
        "Perfil estructural por residuo (consenso ponderado por multiplicidad de cliques)",
        fontsize=12,
        fontweight="bold",
    )
    ax_bot.grid(True, linestyle="--", alpha=0.45)

    if output_png is not None:
        output_png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_png, dpi=300, bbox_inches="tight")
        print(f"\n[+] Gráfica diagnóstica guardada en: {output_png}")

    plt.show()
    plt.close(fig)

    '''
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\n[+] Gráfica diagnóstica guardada en: {output_png}")
    '''

def run_evaluation(
    pdb: str | Path,
    chain: str | None = None,
    boundaries: str | None = None,
    source: str | None = None,
    goal_class: str | None = None,
    db: str | Path = DB_YEAST,
    cluster_dir: str | Path | None = None,
    save_cliques: str | Path | None = None,
    out: str | Path | None = None,
    out_residues: str | Path | None = None,
    plot: str | Path | None = None,
):
    """Ejecuta toda la evaluación y devuelve un diccionario con los resultados."""
    pdb_path = resolve_pdb_path(pdb)
    db_path = Path(db)
    search_dirs = ([Path(cluster_dir)] if cluster_dir else []) + CLUSTER_DIRS

    rangos_files = discover_rangos_files(search_dirs, goal_filter=goal_class)
    if not rangos_files:
        raise FileNotFoundError(
            f"No se encontraron archivos 'synthcluster_*.csv' en {[str(d) for d in search_dirs]}."
        )

    # 1. Calcular vector RCC y cliques del dominio target
    chain_used, rcc_residue_map, v_test = compute_structure_rcc(
        pdb_path,
        chain,
        boundaries,
        Path(save_cliques) if save_cliques else None,
    )
    if np.linalg.norm(v_test) == 0:
        raise ValueError("El vector RCC calculado para el dominio target es nulo (norma 0).")

    b_label = boundaries if boundaries else "cadena completa"
    print(f"\nTarget: {pdb_path.name} (cadena {chain_used}, intervalo: {b_label}) | Total cliques: {int(v_test.sum())}")

    # 2. Cargar base de datos de vectores (con índice case-insensitive)
    db_lookup = load_db(db_path)
    db_lower_map = {k.lower(): (k, v[0], v[1]) for k, v in db_lookup.items()}

    # 3. Resolver dominio source (explícito vs búsqueda por ángulo mínimo)
    raw_clusters = []
    if source:
        source_query = source.strip()
        canonical_from_cluster, raw_clusters = find_cluster_for_source(source_query, rangos_files)

        if source_query.lower() in db_lower_map:
            source_dom, v_src, src_cls_db = db_lower_map[source_query.lower()]
            source_angle = compute_angle_deg(v_test, v_src)
            print(
                f"Dominio source (indicado): {source_dom} [clase BD: {src_cls_db}] | "
                f"Ángulo vs target: {source_angle:.2f}°"
            )
            if not np.isnan(source_angle) and source_angle > 5.0:
                print(
                    f"[SUGERENCIA] El ángulo entre el target y '{source_dom}' es {source_angle:.2f}° (> 5°). "
                    "Considera ejecutar nuevamente dejando 'source' vacío para evaluar el dominio "
                    "con menor ángulo en la base de datos y comparar la diferencia."
                )
        else:
            source_dom = canonical_from_cluster
            source_angle = float("nan")
            print(
                f"Dominio source (indicado): {source_dom} (no encontrado en {db_path} para calcular ángulo; "
                "buscando cúmulo en los archivos de rangos...)"
            )

    else:
        all_clusters = load_all_available_clusters(rangos_files)
        neighbors = []
        for dom_id in all_clusters:
            if dom_id not in db_lookup:
                continue
            v_db, dom_class = db_lookup[dom_id]
            ang = compute_angle_deg(v_test, v_db)
            if not np.isnan(ang):
                neighbors.append((ang, dom_id, dom_class))

        if not neighbors:
            raise RuntimeError(
                f"Ningún dominio de 'synthcluster_*.csv' coincide con vectores válidos en {db_path}."
            )

        neighbors.sort(key=lambda x: x[0])
        source_angle, source_dom, src_cls_db = neighbors[0]
        print(
            f"Dominio source (menor ángulo automático): {source_dom} [clase BD: {src_cls_db}] | "
            f"Ángulo vs target: {source_angle:.2f}°"
        )
        top_preview = ", ".join(f"{d} ({a:.2f}°)" for a, d, _ in neighbors[1:4])
        if top_preview:
            print(f"Siguientes más cercanos: {top_preview}")

        raw_clusters = all_clusters[source_dom]

    if not raw_clusters:
        print(
            f"\n[AVISO] No se encontró ningún cúmulo para '{source_dom}' en los archivos "
            f"synthcluster_*.csv ({[f.name for _, _, f in rangos_files]})."
        )
        return None

    # 4. Evaluar todas las transiciones encontradas para el dominio source
    evaluations = []
    for s_cls, g_cls, rcc_min, rcc_max, fname in raw_clusters:
        cov, dist, compa_c, dim_losses, penalties = evaluate_compa_center_and_explain(
            v_test, rcc_min, rcc_max, rcc_residue_map
        )
        evaluations.append({
            "source": source_dom,
            "seed_class": s_cls,
            "goal_class": g_cls,
            "angle_deg": round(source_angle, 3) if not np.isnan(source_angle) else -1.0,
            "coverage": round(cov, 4),
            "distance": dist,
            "compa_center": round(compa_c, 2),
            "dim_losses": dim_losses,
            "penalties": penalties,
            "rcc_min": rcc_min,
            "rcc_max": rcc_max,
            "source_file": fname,
        })

    evaluations.sort(key=lambda r: r["compa_center"], reverse=True)

    # 5. Tabla resumen
    print(f"\n{'SOURCE':<10} {'TRANSICIÓN':<11} {'ÁNGULO':>7} {'COVERAGE':>9} {'DIST':>6} {'COMPA_CENTER':>13}")
    print("-" * 64)
    for ev in evaluations:
        trans = f"{ev['seed_class']}->{ev['goal_class']}"
        ang_str = f"{ev['angle_deg']:>6.2f}°" if ev["angle_deg"] >= 0 else "   N/A "
        print(
            f"{ev['source']:<10} {trans:<11} {ang_str} "
            f"{ev['coverage']:>9.4f} {ev['distance']:>6} {ev['compa_center']:>13.2f}"
        )

    # 6. Desglose de componentes RCC
    best = evaluations[0]
    print("\n=== Componentes RCC que reducen el ComPa Center Score ===")
    print(
        f"Cúmulo {best['source']} ({best['seed_class']} -> {best['goal_class']}) | "
        f"ComPa Center: {best['compa_center']:.2f} / 1000 | Coverage: {best['coverage']:.4f} | Distance: {best['distance']}"
    )

    if not best["penalties"]:
        print("  Ajuste perfecto al centroide: ninguna componente RCC reduce el puntaje.")
    else:
        for p in best["penalties"]:
            if p["residuos"]:
                res_str = ", ".join(p["residuos"])
            elif p["valor_test"] == 0:
                res_str = "sin cliques presentes en target (déficit total)"
            else:
                res_str = f"{p['valor_test']} cliques presentes"

            print(
                f"  - {p['rcc']:<5} ({p['patron'].split(': ')[1]}) | {p['tipo']:<14} "
                f"(-{p['perdida_pts']:.2f} pts, z={p['z_score']:.2f}) | "
                f"Target: {p['valor_test']} vs Centroide: {p['centroide']} {p['rango_esperado']}"
                f"\n    Residuos involucrados: {res_str}"
            )

    # 7. Reporte por residuo
    pdb_residues = extract_chain_sequence(pdb_path, chain_used, boundaries=boundaries)
    residue_scores = compute_weighted_residue_loss(best["dim_losses"], rcc_residue_map, pdb_residues)

    print("\n=== Top 15 residuos con mayor penalización ComPa Center ponderada ===")
    ranked_res = sorted(residue_scores.items(), key=lambda kv: kv[1], reverse=True)
    for r_num, r_loss in ranked_res[:15]:
        if r_loss <= 0:
            break
        aa3 = pdb_residues.get(r_num, "UNK")
        aa1 = THREE_TO_ONE.get(aa3, "X")
        res_compa_equiv = max(0.0, 1000.0 - 26.0 * r_loss)
        print(
            f"  - {aa3} ({aa1}){r_num:<5} | Penalización promedio: -{r_loss:5.2f} pts/RCC | "
            f"ComPa local est.: {res_compa_equiv:6.1f}"
        )

    if out:
        out_path = Path(out)
        with open(out_path, "w", newline="") as f:
            fields = ["source", "seed_class", "goal_class", "angle_deg", "coverage", "distance", "compa_center", "source_file"]
            writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(evaluations)
        print(f"\nResumen exportado a {out_path}")

    if out_residues:
        out_res_path = Path(out_residues)
        with open(out_res_path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["res_num", "res_name", "aa", "weighted_compa_loss", "local_compa_score"])
            for r_num in sorted(pdb_residues.keys()):
                aa3 = pdb_residues[r_num]
                loss_val = residue_scores[r_num]
                local_score = max(0.0, 1000.0 - 26.0 * loss_val)
                writer.writerow([r_num, aa3, THREE_TO_ONE.get(aa3, "X"), f"{loss_val:.4f}", f"{local_score:.2f}"])
        print(f"Reporte por residuo exportado a {out_res_path}")

    # 8. Gráfica diagnóstica
    plot_path = Path(plot) if plot else Path(f"diagnostico_{pdb_path.stem}{chain_used}_{best['source']}.png")
    cluster_header = (
        f"{pdb_path.stem} ({chain_used}) vs {best['source']} ({best['seed_class']}->{best['goal_class']}) | "
        f"ComPa Center: {best['compa_center']:.2f} | Distance: {best['distance']}"
    )
    plot_rcc_and_sequence_profile(
        pdb_path=pdb_path,
        chain_id=chain_used,
        v_test=v_test,
        dim_losses=best["dim_losses"],
        rcc_residue_map=rcc_residue_map,
        cluster_title=cluster_header,
        output_png=plot_path,
        boundaries=boundaries,
    )

    return {
        "best": best,
        "all_evaluations": evaluations,
        "residue_scores": residue_scores,
        "v_test": v_test,
    }


def interactive_evaluation():
    """Solicita los parámetros mediante input() para uso en Jupyter / Google Colab."""
    print("=== Evaluación Estructural RCC / ComPa Center ===")
    pdb_in = input("1. Ruta al archivo PDB del target (ej. Q03759.pdb): ").strip()
    if not pdb_in:
        raise ValueError("Debes proporcionar la ruta a un archivo PDB.")

    chain_in = input("2. Cadena a analizar [Enter = primera cadena]: ").strip() or None
    bounds_in = input("3. Intervalo de residuos del dominio target (ej. 1-154) [Enter = cadena completa]: ").strip() or None
    source_in = input("4. Código CATH de 7 caracteres del dominio source (ej. 1ac8A02) [Enter = menor ángulo automático]: ").strip() or None
    goal_in = input("5. Clase destino específica (A, B, Ab, P) [Enter = todas las disponibles]: ").strip() or None
    cdir_in = input("6. Directorio de synthcluster_* [Enter = búsqueda por defecto]: ").strip() or None

    return run_evaluation(
        pdb=pdb_in,
        chain=chain_in,
        boundaries=bounds_in,
        source=source_in,
        goal_class=goal_in,
        cluster_dir=cdir_in,
    )

#from evaluate_source_target import interactive_evaluation

resultados = interactive_evaluation()

