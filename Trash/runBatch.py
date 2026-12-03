import csv
import shutil
import subprocess
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from config import CATH_NUM, TRANSITIONS_DIR, OUT_DIR

PAIRS = [
    ("B", "Ab"),
    ("Ab", "A"),
    ("A", "P"),
    ("P", "A"),
    ("A", "Ab"),
    ("Ab", "B"),
]

PYTHON = sys.executable


def run_step(cmd: list[str]):
    print(f"\n>>> Ejecutando: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)


def ensure_synthetic_cluster(seed: str, goal: str) -> bool:
    """Asegura que bigSample_correct_{seed}_{goal}_dirichlet_sC.csv esté disponible en results/."""
    filename = f"bigSample_correct_{seed}_{goal}_dirichlet_sC.csv"
    target = OUT_DIR / filename
    if target.exists() and target.stat().st_size > 0:
        return True

    # 1. Buscar en ../Transiciones/ (ubicación original de distanceFromSeed.txt)
    source = TRANSITIONS_DIR / filename
    if source.exists() and source.stat().st_size > 0:
        shutil.copy2(source, target)
        print(f"[OK] Copiado desde {source} -> {target}")
        return True

    # 2. Si existen las predicciones de WEKA pero aún no se filtran, ejecutar paso 04
    pred_file = TRANSITIONS_DIR / f"SynthTrans/class_classifications_B_{seed}_{goal}_dirichlet_sC.csv"
    org_file = OUT_DIR / f"bigSample_transformados_{seed}{goal}_dirichlet_sCerevisiae.csv"
    if pred_file.exists() and org_file.exists():
        run_step([PYTHON, "./04_filter_synthetic.py", "--seed", seed, "--goal", goal, "--step", "preds"])
        return target.exists()

    print(f"[AVISO] No se encontró {filename} en {OUT_DIR} ni en {TRANSITIONS_DIR}. Se omitirá {seed} -> {goal}.")
    return False


def read_eval_metrics(eval_csv: Path, goal_cath_num: int) -> dict:
    if not eval_csv.exists():
        return {"n": 0, "cov_mean": np.nan, "dist_mean": np.nan, "compa_mean": np.nan,
                "compa_median": np.nan, "pct_goal": np.nan, "compas": []}

    covs, dists, compas, preds = [], [], [], []
    with open(eval_csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            covs.append(float(row["coverage"]))
            dists.append(float(row["distance"]))
            compas.append(int(row["compa"]))
            preds.append(int(row["predicted_cath"]))

    if not compas:
        return {"n": 0, "cov_mean": np.nan, "dist_mean": np.nan, "compa_mean": np.nan,
                "compa_median": np.nan, "pct_goal": np.nan, "compas": []}

    pct_goal = 100.0 * sum(1 for p in preds if p == goal_cath_num) / len(preds)
    return {
        "n": len(compas),
        "cov_mean": float(np.mean(covs)),
        "dist_mean": float(np.mean(dists)),
        "compa_mean": float(np.mean(compas)),
        "compa_median": float(np.median(compas)),
        "pct_goal": pct_goal,
        "compas": compas,
    }


def main():
    # Paso 01: generar subred de levadura solo si no existe todavía
    yeast_net = OUT_DIR / "sCerevisiaeParallels_chains.csv"
    if not yeast_net.exists():
        run_step([PYTHON, "./01_filerOrgNet.py"])

    summary_rows = []
    plot_data = []

    for seed, goal in PAIRS:
        print("\n" + "=" * 70)
        print(f"PROCESANDO TRANSICIÓN: seed={seed} -> goal={goal}")
        print("=" * 70)

        if not ensure_synthetic_cluster(seed, goal):
            continue

        # Paso 02: extraer pares reales seed -> goal
        run_step([PYTHON, "./02_extract_pairs.py", "--seed", seed, "--goal", goal])

        # Paso 03: generar pares con vectores AlphaFold2 (calcula d7NoLat_af2.rcc solo la primera vez)
        run_step([PYTHON, "./03_af2_vectors.py", "--seed", seed, "--goal", goal])

        # Paso 05: evaluar cúmulos contra estructuras reales y contra AlphaFold2
        run_step([PYTHON, "./05_evaluate_clusters.py", "--seed", seed, "--goal", goal])
        run_step([PYTHON, "./05_evaluate_clusters.py", "--seed", seed, "--goal", goal, "--af2"])

        goal_num = CATH_NUM[goal]
        real_stats = read_eval_metrics(OUT_DIR / f"eval_{seed}_{goal}.csv", goal_num)
        af2_stats = read_eval_metrics(OUT_DIR / f"eval_{seed}_{goal}_AF2.csv", goal_num)

        summary_rows.append({
            "transicion": f"{seed}->{goal}",
            "n_real": real_stats["n"],
            "n_af2": af2_stats["n"],
            "cov_mean_real": f"{real_stats['cov_mean']:.4f}" if real_stats["n"] else "NA",
            "cov_mean_af2": f"{af2_stats['cov_mean']:.4f}" if af2_stats["n"] else "NA",
            "dist_mean_real": f"{real_stats['dist_mean']:.2f}" if real_stats["n"] else "NA",
            "dist_mean_af2": f"{af2_stats['dist_mean']:.2f}" if af2_stats["n"] else "NA",
            "compa_mean_real": f"{real_stats['compa_mean']:.2f}" if real_stats["n"] else "NA",
            "compa_mean_af2": f"{af2_stats['compa_mean']:.2f}" if af2_stats["n"] else "NA",
            "compa_median_real": f"{real_stats['compa_median']:.1f}" if real_stats["n"] else "NA",
            "compa_median_af2": f"{af2_stats['compa_median']:.1f}" if af2_stats["n"] else "NA",
            "pct_pred_goal_real": f"{real_stats['pct_goal']:.1f}%" if real_stats["n"] else "NA",
            "pct_pred_goal_af2": f"{af2_stats['pct_goal']:.1f}%" if af2_stats["n"] else "NA",
        })
        plot_data.append((f"{seed} -> {goal}", real_stats["compas"], af2_stats["compas"]))

    # Exportar tabla resumen comparativa
    if summary_rows:
        comp_csv = OUT_DIR / "comparacion_real_vs_af2.csv"
        with open(comp_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
            writer.writeheader()
            writer.writerows(summary_rows)

        print("\n" + "=" * 70)
        print("RESUMEN COMPARATIVO: ESTRUCTURAS REALES VS ALPHAFOLD2")
        print("=" * 70)
        print(f"{'TRANS':<8} {'N_REAL':>6} {'N_AF2':>6} {'COMPA_REAL':>11} {'COMPA_AF2':>10} {'%GOAL_REAL':>11} {'%GOAL_AF2':>10}")
        for r in summary_rows:
            print(f"{r['transicion']:<8} {r['n_real']:>6} {r['n_af2']:>6} "
                  f"{r['compa_mean_real']:>11} {r['compa_mean_af2']:>10} "
                  f"{r['pct_pred_goal_real']:>11} {r['pct_pred_goal_af2']:>10}")
        print(f"\nTabla completa guardada en: {comp_csv}")

    # Generar figura comparativa 2x3 de distribuciones Compa
    if plot_data:
        fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=False)
        axes = axes.flatten()
        bins = np.linspace(0, 1000, 35)

        for idx, (label, compas_real, compas_af2) in enumerate(plot_data):
            ax = axes[idx]
            if compas_real:
                ax.hist(compas_real, bins=bins, alpha=0.55, label=f"Real (n={len(compas_real)})", color="#1f77b4")
            if compas_af2:
                ax.hist(compas_af2, bins=bins, alpha=0.55, label=f"AF2 (n={len(compas_af2)})", color="#ff7f0e")
            ax.set_title(label)
            ax.set_xlim(0, 1000)
            ax.set_xlabel("Compa score")
            if idx % 3 == 0:
                ax.set_ylabel("Frecuencia")
            ax.legend(fontsize=8)

        plt.tight_layout()
        comp_fig = OUT_DIR / "comparacion_real_vs_af2.png"
        plt.savefig(comp_fig, dpi=180)
        plt.close()
        print(f"Figura comparativa guardada en: {comp_fig}")


if __name__ == "__main__":
    main()
