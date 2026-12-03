#!/usr/bin/env python3
"""
Paso 4 (CASP16):
1. Clasifica los modelos en <Target>_data4RCC.rcc con AutoWEKA.
2. Calcula %goal (% de modelos que coinciden con la clase estructural del cúmulo).
3. Evalúa los cúmulos válidos por target, selecciona el mejor par target-cluster
   y calcula los Compa scores de todos sus modelos.
4. Evalúa la correlación de Compa frente a GDT_TS (u otra métrica de CASP16) y
   determina los umbrales de Compa para calidad Excelente, Buena, Regular y Mala.
"""

import argparse
import ast
import csv
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

CATH_NUM = {"A": 1, "B": 2, "Ab": 3, "P": 4, "S": 6}
NUM_TO_CATH = {v: k for k, v in CATH_NUM.items()}


def parse_model_rcc_file(filepath: Path) -> list[tuple[str, np.ndarray]]:
    """Lee <Target>_data4RCC.rcc saltando líneas de encabezado."""
    models = []
    with open(filepath, "r", errors="ignore") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line or "[" not in line or not line.endswith("]"):
                continue
            prefix, vec_part = line.split("[", 1)
            model_id = prefix.split(",")[0].strip()
            try:
                vec = np.array(ast.literal_eval("[" + vec_part), dtype=int)
                if vec.shape == (26,):
                    models.append((model_id, vec))
            except (SyntaxError, ValueError):
                continue
    return models


def load_cluster_ranges(ranges_csv: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """
    Lee clusters_rangos.csv con formato:
    2ydlA00_cluster,[0,0],[0,1],...,[0,0]
    Devuelve {cluster_name: (mins_26, maxs_26)}.
    """
    if not ranges_csv.exists():
        raise FileNotFoundError(f"No se encontró: {ranges_csv}")

    ranges: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    with open(ranges_csv, "r", errors="ignore") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line or "[" not in line:
                continue
            cluster_name, rest = line.split(",", 1)
            intervals = ast.literal_eval("[" + rest + "]")
            if len(intervals) == 26:
                mins = np.array([int(pair[0]) for pair in intervals], dtype=int)
                maxs = np.array([int(pair[1]) for pair in intervals], dtype=int)
                ranges[cluster_name.strip()] = (mins, maxs)
    return ranges


def load_valid_target_clusters(summary_csv: Path) -> dict[str, list[dict]]:
    """Lee clusters_resumen.csv y agrupa los cúmulos VALIDOS por target_id."""
    if not summary_csv.exists():
        raise FileNotFoundError(f"No se encontró: {summary_csv}")

    by_target: dict[str, list[dict]] = defaultdict(list)
    with open(summary_csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row.get("status", "").strip() != "VALIDO":
                continue
            t_id = row["target_id"].strip()
            by_target[t_id].append({
                "target_id": t_id,
                "target_class": row["target_class"].strip(),
                "edge": row["edge"].strip(),
                "seed_id": row["seed_id"].strip(),
                "seed_class": row["seed_class"].strip(),
                "angle_deg": float(row["angle_deg"]),
                "cluster_name": row["cluster_name"].strip(),
                "n_unique_goal": int(row["n_unique_goal"]),
            })
    return by_target


def batch_classify_weka(
    items: list[tuple[str, np.ndarray]],
    model_file: Path,
    weka_cp: str,
) -> dict[str, tuple[str, float]]:
    """Clasifica todos los modelos en una única llamada a AutoWEKA."""
    if not items:
        return {}
    if not model_file.exists():
        raise FileNotFoundError(f"No se encontró el modelo WEKA: {model_file}")

    with tempfile.NamedTemporaryFile("w", suffix=".arff", delete=False) as tmp:
        arff_path = Path(tmp.name)
        tmp.write("@relation casp16_models_eval\n\n")
        for i in range(26):
            tmp.write(f"@attribute RCC{i+1} numeric\n")
        tmp.write("@attribute Class {1,2,3,4,6}\n\n@data\n")
        for _, vec in items:
            tmp.write(",".join(map(str, vec.tolist())) + ",?\n")

    preds: dict[str, tuple[str, float]] = {}
    try:
        cmd = [
            "java", "-Xmx8g", "-cp", weka_cp,
            "weka.classifiers.meta.AutoWEKAClassifier",
            "-T", str(arff_path),
            "-l", str(model_file),
            "-classifications", "weka.classifiers.evaluation.output.prediction.CSV",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in proc.stdout.splitlines():
            parts = line.strip().split(",")
            if len(parts) >= 3 and parts[0].isdigit() and ":" in parts[2]:
                idx = int(parts[0]) - 1
                if 0 <= idx < len(items):
                    pred_num = int(parts[2].split(":")[1])
                    conf = float(parts[4]) if len(parts) > 4 else 0.0
                    preds[items[idx][0]] = (NUM_TO_CATH[pred_num], conf)
    finally:
        arff_path.unlink(missing_ok=True)

    return preds


def compute_compa_batch(models_mat: np.ndarray, mins: np.ndarray, maxs: np.ndarray):
    """Calcula coverage, distance y compa vectorizado para todos los modelos de un target."""
    in_range = (models_mat >= mins) & (models_mat <= maxs)
    coverage = np.mean(in_range, axis=1)
    excess = np.maximum(models_mat - maxs, 0)
    deficit = np.maximum(mins - models_mat, 0)
    distance = np.sum(excess + deficit, axis=1).astype(int)
    compa = (1000 * coverage).astype(int) - distance
    return coverage, distance, compa


def load_casp_scores(scores_csv: Path, metric: str, agg_mode: str = "mean") -> dict[str, float]:
    """Lee CASP16_prot_domains.scores.csv y agrupa dominios (-D1, -D2...) por modelo base."""
    if not scores_csv.exists():
        print(f"[AVISO] No se encontró {scores_csv}; se omitirá el cruce con {metric}.")
        return {}

    df = pd.read_csv(scores_csv)
    if metric not in df.columns:
        raise ValueError(f"Métrica '{metric}' no encontrada en {scores_csv}.")

    df = df[["Model", metric]].copy()
    df[metric] = pd.to_numeric(df[metric], errors="coerce")
    df = df.dropna(subset=["Model", metric])
    df["BaseModel"] = df["Model"].astype(str).str.replace(r"-D\d+$", "", regex=True).str.strip()

    if agg_mode == "max":
        return df.groupby("BaseModel")[metric].max().to_dict()
    if agg_mode == "first":
        return df.groupby("BaseModel")[metric].first().to_dict()
    return df.groupby("BaseModel")[metric].mean().to_dict()


def find_optimal_compa_cutoff(compa_vals: np.ndarray, is_positive: np.ndarray) -> tuple[float, float, float]:
    """Encuentra el umbral de Compa que maximiza el índice de Youden (Sensibilidad + Especificidad - 1)."""
    if len(np.unique(is_positive)) < 2:
        return np.nan, np.nan, np.nan

    thresholds = np.percentile(compa_vals, np.linspace(2, 98, 250))
    best_j = -1.0
    best_th = best_sens = best_spec = np.nan

    pos_mask = is_positive.astype(bool)
    neg_mask = ~pos_mask

    for th in thresholds:
        pred_pos = compa_vals >= th
        sens = float(np.mean(pred_pos[pos_mask]))
        spec = float(np.mean(~pred_pos[neg_mask]))
        j = sens + spec - 1.0
        if j > best_j:
            best_j = j
            best_th = float(th)
            best_sens = sens
            best_spec = spec

    return best_th, best_sens, best_spec


def main():
    parser = argparse.ArgumentParser(description="Paso 4: Evalúa modelos CASP16, %goal, Compa y correlación con GDT_TS.")
    parser.add_argument("--models-dir", type=Path, default=Path("."),
                        help="Carpeta con <Target>_data4RCC.rcc (provisional '.' o 'casp16_d7nolat')")
    parser.add_argument("--clusters-dir", type=Path, default=Path("casp16_d7nolat/clusters"),
                        help="Carpeta con clusters_rangos.csv y clusters_resumen.csv")
    parser.add_argument("--scores-csv", type=Path, default=Path("CASP16_prot_domains.scores.csv"))
    parser.add_argument("--metric", default="GDT_TS", help="Métrica de CASP16 a evaluar (default: GDT_TS)")
    parser.add_argument("--domain-agg", choices=["mean", "max", "first"], default="mean")
    parser.add_argument("--weka-model", type=Path, default=Path("d7NoLat_rcc-cath.wekaModel"))
    parser.add_argument("--weka-cp", default="weka.jar:autoweka.jar")
    parser.add_argument("--out-dir", type=Path, default=Path("casp16_d7nolat/eval_paso4"))
    args = parser.parse_args()

    cluster_ranges = load_cluster_ranges(args.clusters_dir / "clusters_rangos.csv")
    target_clusters = load_valid_target_clusters(args.clusters_dir / "clusters_resumen.csv")

    # 1. Localizar archivos <Target>_data4RCC.rcc disponibles en --models-dir
    models_by_target: dict[str, list[tuple[str, np.ndarray]]] = {}
    weka_batch: list[tuple[str, np.ndarray]] = []

    for t_id in sorted(target_clusters.keys()):
        rcc_path = args.models_dir / f"{t_id}_data4RCC.rcc"
        if not rcc_path.exists():
            continue
        m_list = parse_model_rcc_file(rcc_path)
        if not m_list:
            continue
        models_by_target[t_id] = m_list
        for m_id, vec in m_list:
            weka_batch.append((f"{t_id}::{m_id}", vec))

    if not models_by_target:
        raise FileNotFoundError(
            f"No se encontraron archivos <Target>_data4RCC.rcc en '{args.models_dir}' "
            f"para los targets en {args.clusters_dir / 'clusters_resumen.csv'}."
        )

    print(f"Targets con archivo de modelos encontrado: {len(models_by_target)}")
    print(f"Clasificando {len(weka_batch)} modelos en lote con AutoWEKA...")
    model_preds = batch_classify_weka(weka_batch, args.weka_model, args.weka_cp)

    # 2. Cargar scores CASP16 (GDT_TS)
    casp_scores = load_casp_scores(args.scores_csv, args.metric, args.domain_agg)

    # 3. Evaluar todos los pares target-cluster y quedarse con el mejor por target
    all_pairs_rows = []
    best_pairs_rows = []
    selected_models_rows = []

    for t_id, m_list in sorted(models_by_target.items()):
        m_ids = [m[0] for m in m_list]
        m_mat = np.array([m[1] for m in m_list], dtype=int)
        pred_classes = [model_preds.get(f"{t_id}::{mid}", ("?", 0.0))[0] for mid in m_ids]
        pred_confs = [model_preds.get(f"{t_id}::{mid}", ("?", 0.0))[1] for mid in m_ids]

        metric_vals = np.array([casp_scores.get(mid, np.nan) for mid in m_ids], dtype=float)
        valid_m = ~np.isnan(metric_vals)

        pair_candidates = []
        for cl_info in target_clusters[t_id]:
            cl_name = cl_info["cluster_name"]
            if cl_name not in cluster_ranges:
                continue

            mins, maxs = cluster_ranges[cl_name]
            goal_cls = cl_info["target_class"]  # clase estructural de los vectores del cúmulo

            # %goal: % de modelos cuya clase estructural coincide con la clase del cúmulo
            matches_goal = np.array([1 if c == goal_cls else 0 for c in pred_classes], dtype=int)
            pct_goal = 100.0 * float(np.mean(matches_goal))

            cov_arr, dist_arr, compa_arr = compute_compa_batch(m_mat, mins, maxs)
            compa_mean = float(np.mean(compa_arr))
            compa_median = float(np.median(compa_arr))

            # Correlación dentro de este target-cluster (informativa y criterio secundario de desempate)
            if np.sum(valid_m) >= 5 and np.std(compa_arr[valid_m]) > 0 and np.std(metric_vals[valid_m]) > 0:
                r_local = float(stats.pearsonr(compa_arr[valid_m], metric_vals[valid_m])[0])
            else:
                r_local = -1.0

            rec = {
                "target_id": t_id,
                "pair_id": f"{t_id}_{cl_name}",
                "cluster_name": cl_name,
                "seed_id": cl_info["seed_id"],
                "edge": cl_info["edge"],
                "cluster_class": goal_cls,
                "angle_deg": cl_info["angle_deg"],
                "n_models": len(m_ids),
                "pct_goal": round(pct_goal, 2),
                "compa_mean": round(compa_mean, 2),
                "compa_median": round(compa_median, 2),
                f"pearson_{args.metric}": round(r_local, 4) if r_local > -1.0 else np.nan,
                # Arrays internos para el ganador
                "_cov": cov_arr,
                "_dist": dist_arr,
                "_compa": compa_arr,
                "_matches": matches_goal,
                # Prioridad: 1) mayor %goal, 2) mayor compa_mean, 3) mayor correlación con GDT_TS
                "_rank_key": (pct_goal, compa_mean, r_local),
            }
            pair_candidates.append(rec)
            all_pairs_rows.append({k: v for k, v in rec.items() if not k.startswith("_")})

        if not pair_candidates:
            continue

        pair_candidates.sort(key=lambda x: x["_rank_key"], reverse=True)
        winner = pair_candidates[0]
        best_pairs_rows.append({k: v for k, v in winner.items() if not k.startswith("_")})

        for idx, mid in enumerate(m_ids):
            selected_models_rows.append({
                "target_id": t_id,
                "pair_id": winner["pair_id"],
                "model_id": mid,
                "cluster_class": winner["cluster_class"],
                "pred_class": pred_classes[idx],
                "pred_conf": round(pred_confs[idx], 4),
                "matches_goal": int(winner["_matches"][idx]),
                "coverage": round(float(winner["_cov"][idx]), 4),
                "distance": int(winner["_dist"][idx]),
                "compa": int(winner["_compa"][idx]),
                args.metric: metric_vals[idx],
            })

    args.out_dir.mkdir(parents=True, exist_ok=True)
    df_all_pairs = pd.DataFrame(all_pairs_rows)
    df_best_pairs = pd.DataFrame(best_pairs_rows)
    df_models = pd.DataFrame(selected_models_rows)

    df_all_pairs.to_csv(args.out_dir / "todos_pares_target_cluster.csv", index=False)
    df_best_pairs.to_csv(args.out_dir / "mejor_par_por_target.csv", index=False)
    df_models.to_csv(args.out_dir / f"modelos_compa_vs_{args.metric}.csv", index=False)

    print("\n=== Mejores pares Target-Cluster seleccionados (ordenados por %goal y Compa medio) ===")
    print(df_best_pairs.sort_values(["pct_goal", "compa_mean"], ascending=False).head(20).to_string(index=False))

    # 4. Correlación global y umbrales de calidad de Compa frente a GDT_TS
    df_valid = df_models.dropna(subset=["compa", args.metric]).copy()
    if len(df_valid) < 10:
        print(f"\n[AVISO] Modelos emparejados con {args.metric} insuficientes ({len(df_valid)}).")
        return

    r_pearson, p_pearson = stats.pearsonr(df_valid["compa"], df_valid[args.metric])
    r_spearman, p_spearman = stats.spearmanr(df_valid["compa"], df_valid[args.metric])

    print("\n" + "=" * 74)
    print(f"CORRELACIÓN GLOBAL Y UMBRALES: COMPA vs {args.metric} (n={len(df_valid)} modelos)")
    print("=" * 74)
    print(f"Pearson r  = {r_pearson:.4f} (p = {p_pearson:.2e})")
    print(f"Spearman ρ = {r_spearman:.4f} (p = {p_spearman:.2e})")

    if args.metric == "GDT_TS":
        def classify_gdt(val: float) -> str:
            if val >= 85.0:
                return "Excelente (>=85)"
            if val >= 70.0:
                return "Bueno (70-85)"
            if val >= 50.0:
                return "Regular (50-70)"
            return "Malo (<50)"

        df_valid["Calidad_CASP"] = df_valid[args.metric].apply(classify_gdt)
        order_cats = ["Excelente (>=85)", "Bueno (70-85)", "Regular (50-70)", "Malo (<50)"]

        print("\nDistribución de Compa por categoría de GDT_TS:")
        for cat in order_cats:
            sub = df_valid[df_valid["Calidad_CASP"] == cat]["compa"]
            if len(sub) > 0:
                print(
                    f"  - {cat:<18} (n={len(sub):>4}): "
                    f"Mediana={sub.median():6.1f} | Media={sub.mean():6.1f} | "
                    f"IQR=[{sub.quantile(0.25):6.1f}, {sub.quantile(0.75):6.1f}]"
                )

        print("\nUmbrales óptimos de corte de Compa (Índice de Youden):")
        cutoffs = {}
        for label, gdt_min in [("Excelente (GDT_TS >= 85)", 85.0), ("Bueno (GDT_TS >= 70)", 70.0), ("Regular (GDT_TS >= 50)", 50.0)]:
            th, sens, spec = find_optimal_compa_cutoff(df_valid["compa"].values, df_valid[args.metric].values >= gdt_min)
            cutoffs[gdt_min] = th
            print(f"  - {label:<25} -> Compa >= {th:6.1f}  (Sensibilidad={sens*100:5.1f}%, Especificidad={spec*100:5.1f}%)")

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
        ax1.scatter(df_valid["compa"], df_valid[args.metric], alpha=0.35, s=14, color="#1f77b4")
        for gdt_min, color, lbl in [(85, "#2ca02c", "Excelente (85)"), (70, "#ff7f0e", "Bueno (70)"), (50, "#d62728", "Regular (50)")]:
            ax1.axhline(gdt_min, color=color, linestyle="--", linewidth=1.1, label=f"GDT_TS = {lbl}")
            if not np.isnan(cutoffs[gdt_min]):
                ax1.axvline(cutoffs[gdt_min], color=color, linestyle=":", linewidth=1.3)
        ax1.set_xlabel("Compa Score")
        ax1.set_ylabel("GDT_TS")
        ax1.set_title(f"Compa vs GDT_TS (r={r_pearson:.3f}, ρ={r_spearman:.3f})")
        ax1.legend(fontsize=8, loc="lower right")
        ax1.grid(True, linestyle=":", alpha=0.5)

        data_boxes = [df_valid[df_valid["Calidad_CASP"] == c]["compa"].values for c in order_cats]
        ax2.boxplot(data_boxes, labels=["Excelente\n(>=85)", "Bueno\n(70-85)", "Regular\n(50-70)", "Malo\n(<50)"], showfliers=False)
        ax2.set_ylabel("Compa Score")
        ax2.set_title("Distribución de Compa por Calidad Estructural")
        ax2.grid(True, linestyle=":", alpha=0.5)

        plt.tight_layout()
        fig_path = args.out_dir / f"correlacion_compa_vs_{args.metric}.png"
        plt.savefig(fig_path, dpi=220)
        plt.close()
        print(f"\nGráfica guardada en: {fig_path}")


if __name__ == "__main__":
    main()
