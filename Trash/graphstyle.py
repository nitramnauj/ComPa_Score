import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# 1. Cargar Datos Originales y Predicciones Enteras
data_test = np.load("NoLat8/test_data.npz")
Y_orig = data_test["Y"]  # Matriz (N, 26)

df_pred = pd.read_csv("NoLat8/predicciones_test_enteras_finales_100.csv")
#df_pred = pd.read_csv("predicciones_test_finales.csv")
Y_pred = df_pred.values   # Matriz (N, 26)

# 2. Cálculos Geométricos Vectoriales
mag_orig = np.linalg.norm(Y_orig, axis=1)
mag_pred = np.linalg.norm(Y_pred, axis=1)

# Producto punto y Cos(theta)
dot_product = np.sum(Y_orig * Y_pred, axis=1)
denom = mag_orig * mag_pred

# Prevenir división por cero en vectores nulos
cos_theta = np.ones_like(dot_product)
valid_mask = denom > 0
cos_theta[valid_mask] = dot_product[valid_mask] / denom[valid_mask]
cos_theta = np.clip(cos_theta, -1.0, 1.0)

# Ángulos (Radianes y Grados) y Diferencia de Magnitudes
angle_rad = np.arccos(cos_theta)
angle_deg = np.degrees(angle_rad)
mag_diff = np.abs(mag_pred - mag_orig)

# Configuración de estilo visual
plt.style.use("seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default")

# ==============================================================================
# GRÁFICA 1: MAGNITUD PREDICHA VS ORIGINAL (ESCALA LOGARÍTMICA)
# ==============================================================================
fig1, ax1 = plt.subplots(figsize=(9, 7))

scatter = ax1.scatter(
    mag_orig,
    mag_pred,
    c=angle_deg,
    cmap="coolwarm",
    vmin=0,
    vmax=90,
    alpha=0.5,
    s=12
)

# Escala logarítmica en ambos ejes
#ax1.set_xscale("log")
#ax1.set_yscale("log")

# Línea diagonal ideal ajustada a escala log
min_val = max(1e-1, min(np.min(mag_orig[mag_orig > 0]), np.min(mag_pred[mag_pred > 0])))
max_val = max(np.max(mag_orig), np.max(mag_pred))
ax1.plot([min_val, max_val], [min_val, max_val], color="black", linestyle="--", linewidth=1.5, label="Diagonal Ideal (45°)")

cbar = fig1.colorbar(scatter, ax=ax1)
cbar.set_label("Ángulo de Divergencia (°)", fontsize=11)

ax1.set_xlabel("Magnitud Vector Original ||Y_orig|| (Escala Log)", fontsize=11)
ax1.set_ylabel("Magnitud Vector Predicho ||Y_pred|| (Escala Log)", fontsize=11)
ax1.set_title("1. Magnitud Predicha vs Original - Log Scale (Color por Ángulo)", fontsize=13, fontweight="bold")
ax1.legend(loc="upper left")
ax1.grid(True, which="both", linestyle=":", alpha=0.6)
fig1.tight_layout()
fig1.savefig("NoLat8/discrete_magnitud_vs_angulo_log.png", dpi=300)

# ==============================================================================
# GRÁFICA 2: POLAR EN 1ER CUADRANTE (0° Horizontal, 90° Vertical, Radio Log)
# ==============================================================================
fig2, ax2 = plt.subplots(figsize=(8, 8), subplot_kw={'projection': 'polar'})

# Ajuste para restringir al primer cuadrante (0° a 90°)
ax2.set_thetamin(0)
ax2.set_thetamax(90)
ax2.set_theta_zero_location("E")  # 0° en la horizontal (Este)
ax2.set_theta_direction(1)        # Antihorario (90° en la vertical/Norte)

# Escala logarítmica en el radio (evita log(0) fijando un umbral mínimo de 0.01)
mag_diff_log = np.maximum(mag_diff, 1e-2)
ax2.set_rscale('log')

ax2.scatter(angle_rad, mag_diff_log, alpha=0.35, s=10, color="purple", edgecolors="none")

ax2.set_title("2. Divergencia Vectorial Polar (1er Cuadrante)\n(Ángulo vs |||Y_pred|| - ||Y_orig||| - Radio Log)", fontsize=13, fontweight="bold", pad=25)
ax2.set_ylabel("Diferencia de Magnitud (Log)", labelpad=30)
fig2.tight_layout()
fig2.savefig("NoLat8/discrete_polar_divergencia_cuadrante1_log.png", dpi=300)

# ==============================================================================
# GRÁFICA 3: DISTRIBUCIÓN POR COMPONENTE (BOXPLOTS LADO A LADO)
# ==============================================================================
cols = [f"F{i+1}" for i in range(26)]
df_o = pd.DataFrame(Y_orig, columns=cols)
df_p = pd.DataFrame(Y_pred, columns=cols)

df_o["Tipo"] = "Original"
df_p["Tipo"] = "Predicho"

df_combined = pd.concat([df_o, df_p], ignore_index=True)
df_melt = pd.melt(df_combined, id_vars=["Tipo"], var_name="Componente", value_name="Valor")

fig3, ax3 = plt.subplots(figsize=(16, 6))

sns.boxplot(
    data=df_melt,
    x="Componente",
    y="Valor",
    hue="Tipo",
    palette={"Original": (0.9, 0.2, 0.2, 0.45), "Predicho": (0.1, 0.4, 0.9, 0.45)},
    ax=ax3,
    fliersize=1.2
)

ax3.set_title("3. Comparativa de Distribuciones por Componente 26D (Original vs Predicho)", fontsize=13, fontweight="bold")
ax3.set_xlabel("Componente (Feature 1 a 26)", fontsize=11)
#ax3.set_yscale("log")
ax3.set_ylabel("Conteo Entero", fontsize=11)
ax3.legend(title="Dataset", loc="upper right")
ax3.grid(True, linestyle=":", alpha=0.6)
fig3.tight_layout()
fig3.savefig("NoLat8/discrete_boxplots_componentes_log.png", dpi=300)

plt.show()

print("Análisis completado. Gráficas guardadas:")
print(" - discrete_magnitud_vs_angulo_log.png")
print(" - discrete_polar_divergencia_cuadrante1_log.png")
print(" - discrete_boxplots_componentes_log.png")
