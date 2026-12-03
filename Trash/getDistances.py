import re
from collections import defaultdict

# Para recuperar los registros RCC
rcc_pat = re.compile(
    r'(/mnt/sdf/DB_RCC/RMN/PDB/[^\s,]+(?:_[A-Z])?)'
    r'((?:,\d+){26})'
)

# Para extraer PDB, modelo y cadena
id_pat = re.compile(
    r'([0-9A-Za-z]{4})_model_(\d+)_chain_([A-Za-z])'
)

rcc_dict = defaultdict(dict)
seen_vectors = defaultdict(set)

DISTANCE_METRIC = "euclidean"

def compute_distance(v1, v2, metric="euclidean"):

    if metric == "euclidean":
        return np.linalg.norm(v1 - v2)

    elif metric == "manhattan":
        return np.sum(np.abs(v1 - v2))

    elif metric == "chebyshev":
        return np.max(np.abs(v1 - v2))

    elif metric == "cosine":
        return 1 - np.dot(v1, v2) / (
            np.linalg.norm(v1) * np.linalg.norm(v2)
        )

    raise ValueError(
        f"Métrica desconocida: {metric}"
    )

#with open("RCCs.csv", "r", encoding="utf-8", errors="ignore") as f:
with open('runCalculateRCCFromFileNoLat7.csv') as f:

    for line in f:

        for match in rcc_pat.finditer(line):

            full_id = match.group(1)

            vector = [
                int(x)
                for x in match.group(2).lstrip(",").split(",")
            ]

            m = id_pat.search(full_id)

            if not m:
                continue

            pdb = m.group(1)
            model = m.group(2)
            chain = m.group(3)

            pdb_chain = f"{pdb}_{chain}"
            model_name = f"model_{model}"

            signature = tuple(vector)

            if signature in seen_vectors[pdb_chain]:
                continue
            seen_vectors[pdb_chain].add(signature)
            #vector = [int(x) for x in vector_str.split(",")]

            rcc_dict[pdb_chain][model_name] = vector


print(len(rcc_dict))


n = 99

cadenas = [
    pdb_chain
    for pdb_chain, models in rcc_dict.items()
    if len(models) == n
]

print(cadenas)
print(rcc_dict[cadenas[0]])

import numpy as np
from itertools import combinations

distance_dict = {}
angle_dict = {}

for pdb_chain, models in rcc_dict.items():

    distance_dict[pdb_chain] = {}
    angle_dict[pdb_chain] = {}

    for model1, model2 in combinations(models.keys(), 2):

        v1 = np.asarray(models[model1], dtype=float)
        v2 = np.asarray(models[model2], dtype=float)

        # Distancia euclideana
        dist = compute_distance(v1,v2,DISTANCE_METRIC)

        # Ángulo
        norm1 = np.linalg.norm(v1)
        norm2 = np.linalg.norm(v2)

        if norm1 == 0 or norm2 == 0:
            angle = np.nan
        else:
            cos_theta = np.dot(v1, v2) / (norm1 * norm2)

            # protección numérica
            cos_theta = np.clip(cos_theta, -1.0, 1.0)

            angle = np.degrees(np.arccos(cos_theta))

        distance_dict[pdb_chain][(model1, model2)] = dist
        angle_dict[pdb_chain][(model1, model2)] = angle


import matplotlib.pyplot as plt


# Todas las distancias
all_distances = [
    dist
    for pairs in distance_dict.values()
    for dist in pairs.values()
]

# Todos los ángulos
all_angles = [
    angle
    for pairs in angle_dict.values()
    for angle in pairs.values()
    if np.isfinite(angle)
]


plt.style.use(
    "seaborn-v0_8-whitegrid"
    if "seaborn-v0_8-whitegrid" in plt.style.available
    else "default"
)

fig, ax = plt.subplots(figsize=(8, 8))

bin_width = 2.5
bins = np.arange(min(all_distances), max(all_distances)+bin_width,bin_width)

ax.hist(
    all_distances,
    bins=bins,
    color="steelblue",
    edgecolor="black",
    alpha=0.8
)

ax.set_xlabel("Euclidean Distance",fontsize=24)
ax.set_ylabel("Frequency",fontsize=24)
#ax.set_title("Distribución de distancias entre modelos")
ax.tick_params(axis="both", which="major", labelsize=18)
plt.tight_layout()
plt.savefig(f'Distances_{DISTANCE_METRIC}.tiff',dpi=300)

fig, ax = plt.subplots(figsize=(8, 8))

ax.hist(
    all_angles,
    bins=50,
    color="darkorange",
    edgecolor="black",
    alpha=0.8
)

ax.set_xlabel("Angle (degrees)",fontsize=24)
ax.set_ylabel("Frequency",fontsize=24)
#ax.set_title("Distribución de ángulos entre modelos")
ax.tick_params(axis="both", which="major", labelsize=18)
plt.tight_layout()
plt.savefig('Angles.tiff',dpi=300)

'''


'''

import sys

sys.exit(0)

comparison_data = []

for pdb_chain, models in rcc_dict.items():
    #print(pdb_chain)

    n_models = len(models)

    if n_models < 10 or n_models > 27:
        continue

    for m1, m2 in combinations(models.keys(), 2):

        v1 = np.asarray(models[m1], dtype=float)
        v2 = np.asarray(models[m2], dtype=float)

        norm1 = np.linalg.norm(v1)
        norm2 = np.linalg.norm(v2)

        distance = np.linalg.norm(v1 - v2)

        cos_theta = np.dot(v1, v2)/(norm1*norm2)
        cos_theta = np.clip(cos_theta, -1.0, 1.0)

        angle = np.degrees(np.arccos(cos_theta))

        comparison_data.append({
            "pdb_chain": pdb_chain,
            "n_models": n_models,
            "model1": m1,
            "model2": m2,
            "norm1": norm1,
            "norm2": norm2,
            "distance": distance,
            "angle": angle,
        })

import matplotlib.pyplot as plt

plt.style.use(
    "seaborn-v0_8-whitegrid"
    if "seaborn-v0_8-whitegrid" in plt.style.available
    else "default"
)

x = [d["norm1"] for d in comparison_data]
y = [d["norm2"] for d in comparison_data]
c = [d["angle"] for d in comparison_data]

fig, ax = plt.subplots(figsize=(8,8))

sc = ax.scatter(
    x,
    y,
    c=c,
    cmap="viridis",
    alpha=0.7,
    s=30
)

cbar = plt.colorbar(sc)
cbar.set_label("Ángulo (°)")

ax.set_xlabel("Magnitud vector 1")
ax.set_ylabel("Magnitud vector 2")

ax.set_title(
    "Comparación de magnitudes RCC\n"
    "Color = ángulo entre vectores"
)

plt.tight_layout()
plt.savefig('Magnitudes_global.png')

# ==========================================
# FIGURA POLAR
# ==========================================

fig, ax = plt.subplots(
    figsize=(8, 8),
    subplot_kw={"projection": "polar"}
)

angles_deg = np.array(
    [d["angle"] for d in comparison_data]
)

distances = np.array(
    [d["distance"] for d in comparison_data]
)

# Eliminar valores no válidos
mask = (
    np.isfinite(angles_deg)
    & np.isfinite(distances)
    & (distances > 0)
)

angles_deg = angles_deg[mask]
distances = distances[mask]

# Conversiones
theta = np.radians(angles_deg)

# Evitar radios cero en escala log
radius = np.maximum(distances, 1e-2)

# ------------------------------------------
# Configuración angular
# ------------------------------------------

ax.set_theta_zero_location("E")   # 0° a la derecha
ax.set_theta_direction(1)         # antihorario

ax.set_thetamin(0)
ax.set_thetamax(90)

angulos_deseados_deg = [0, 20, 40, 60, 80, 90]

ax.set_xticks(
    np.radians(angulos_deseados_deg)
)
ax.grid(True, linestyle=":", alpha=0.6)

# ------------------------------------------
# Configuración radial
# ------------------------------------------

ax.set_rscale("log")
ax.set_rlim(bottom=1e-2)

# ------------------------------------------
# Estilo visual
# ------------------------------------------

ax.grid(
    True,
    linestyle=":",
    alpha=0.6
)

scatter = ax.scatter(
    theta,
    radius,
    s=12,
    alpha=0.35,
    color="purple",
    edgecolors="none"
)

ax.set_title(
    "Distancia euclideana vs ángulo entre RCCs\n"
    "(Primer cuadrante, radio logarítmico)",
    fontsize=13,
    fontweight="bold",
    pad=25
)

ax.set_ylabel(
    "Distancia euclideana (Log)",
    labelpad=30
)

ax.tick_params(axis="both", which="major", labelsize=18)

fig.tight_layout()
plt.savefig('Polar_global.png')

per_chain = {}

tmp_distance = defaultdict(list)
tmp_angle = defaultdict(list)
tmp_nmodels = {}

for row in comparison_data:

    chain = row["pdb_chain"]

    tmp_distance[chain].append(
        row["distance"]
    )

    tmp_angle[chain].append(
        row["angle"]
    )

    tmp_nmodels[chain] = row["n_models"]

for chain in tmp_distance:

    per_chain[chain] = {
        "n_models": tmp_nmodels[chain],

        "mean_distance":
            np.mean(tmp_distance[chain]),

        "std_distance":
            np.std(tmp_distance[chain]),

        "mean_angle":
            np.mean(tmp_angle[chain]),

        "std_angle":
            np.std(tmp_angle[chain]),
    }


angles_by_n = defaultdict(list)
distances_by_n = defaultdict(list)

for chain, data in per_chain.items():

    n = data["n_models"]

    angles_by_n[n].append(
        data["mean_angle"]
    )

    distances_by_n[n].append(
        data["mean_distance"]
    )

keys = sorted(angles_by_n)

data = [
    angles_by_n[k]
    for k in keys
]

fig, ax = plt.subplots(
    figsize=(16,6)
)

ax.boxplot(
    data,
    labels=keys,
    showfliers=True
)

ax.set_xlabel(
    "Número de modelos"
)

ax.set_ylabel(
    "Ángulo medio (°)"
)

ax.set_title(
    "Distribución de ángulos medios\n"
    "por número de modelos"
)

for i, label in enumerate(ax.get_xticklabels()):
    if i % 2:
        label.set_y(-0.00)

plt.tight_layout()
plt.savefig('Angles_chain.png')

keys = sorted(distances_by_n)

data = [
    distances_by_n[k]
    for k in keys
]

fig, ax = plt.subplots(
    figsize=(16,6)
)

ax.boxplot(
    data,
    labels=keys,
    showfliers=True
)

ax.set_xlabel(
    "Número de modelos"
)

ax.set_ylabel(
    "Distancia media"
)

ax.set_title(
    "Distribución de distancias medias\n"
    "por número de modelos"
)

for i, label in enumerate(ax.get_xticklabels()):
    if i % 2:
        label.set_y(-0.00)

plt.tight_layout()
plt.savefig('Distances_chain.png')


summary = {}

for n in sorted(angles_by_n):

    summary[n] = {

        "chains":
            len(angles_by_n[n]),

        "angle_mean":
            np.mean(angles_by_n[n]),

        "angle_std":
            np.std(angles_by_n[n]),

        "distance_mean":
            np.mean(distances_by_n[n]),

        "distance_std":
            np.std(distances_by_n[n]),
    }

for n, stats in summary.items():

    print(
        f"{n:2d} modelos | "
        f"{stats['chains']:6d} cadenas | "
        f"Ángulo = "
        f"{stats['angle_mean']:.2f} ± "
        f"{stats['angle_std']:.2f}° | "
        f"Distancia = "
        f"{stats['distance_mean']:.2f} ± "
        f"{stats['distance_std']:.2f}"
    )
