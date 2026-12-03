from collections import defaultdict
import matplotlib.pyplot as plt

# Diccionario estándar de 3 a 1 letra para aminoácidos
three_to_one = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "SEC": "U",
    "PYL": "O",
}


def parse_pdb_residues(pdb_filename, chain_id="A"):
  """Lee el PDB y extrae los residuos válidos (número y nombre)

  para una cadena dada, mapeando los saltos y huecos.
  """
  residue_map = {}  # {res_num: res_name_3letra}
  try:
    with open(pdb_filename, "r") as f:
      for line in f:
        if line.startswith("ATOM"):
          curr_chain = line[21:22].strip()
          if curr_chain == chain_id:
            try:
              res_seq = int(line[22:26].strip())
              res_name = line[17:20].strip()
              if res_seq not in residue_map:
                residue_map[res_seq] = res_name
            except ValueError:
              continue
    print(
        f"PDB cargado exitosamente: {len(residue_map)} residuos encontrados en"
        f" la cadena {chain_id}."
    )
  except FileNotFoundError:
    print(f"Advertencia: No se encontró el archivo {pdb_filename}.")
  return residue_map


# --- Configuración ---
file_pattern = "3JW6_A_A_no_8_concat_{}.out"
pdb_file = "3JW6.pdb"
total_files = 50

# 1. Cargar residuos del PDB
pdb_residues = parse_pdb_residues(pdb_file, chain_id="A")
if not pdb_residues:
  print("Error crítico: No se pudieron cargar los residuos del PDB.")
  exit()

sorted_res_nums = sorted(pdb_residues.keys())
min_res = sorted_res_nums[0]
max_res = sorted_res_nums[-1]

# 2. Leer archivos de salida y acumular scores
peptide_scores = defaultdict(list)

for i in range(total_files):
  filename = file_pattern.format(i)
  try:
    with open(filename, "r") as f:
      for line in f:
        line = line.strip()
        if not line or ":" not in line:
          continue
        parts = line.split(":", 1)
        if len(parts) == 2:
          try:
            score = float(parts[0])
            peptide = parts[1]
            peptide_scores[peptide].append(score)
          except ValueError:
            continue
  except FileNotFoundError:
    print(f"Advertencia: No se encontró el archivo {filename}, se omitirá.")

# 3. Calcular Score de Consenso Ponderado y cobertura por residuo
results = []
residue_coverage = defaultdict(float)

for peptide, scores in peptide_scores.items():
  frequency = len(scores)
  avg_score = sum(scores) / frequency
  consensus_score = avg_score * (frequency / total_files)
  results.append((peptide, frequency, avg_score, consensus_score))

  try:
    parts = peptide.split("-")
    if len(parts) == 2:
      start_res = int("".join(filter(str.isdigit, parts[0])))
      end_res = int("".join(filter(str.isdigit, parts[1])))

      for r in range(min(start_res, end_res), max(start_res, end_res) + 1):
        if r in pdb_residues:
          residue_coverage[r] += consensus_score/total_files
  except Exception:
    pass

results.sort(key=lambda x: -x[3])

# --- Imprimir Resultados de Péptidos ---
print("\n" + "=" * 80)
print(
    f"{'Péptido':<30} | {'Freq':<5} | {'Promedio':<8} | {'Consenso Ponderado'}"
)
print("-" * 80)
#for peptide, freq, avg_score, cons_score in results[:15]:  # Top 15
for peptide, freq, avg_score, cons_score in results:  # Top 15
  print(
      f"{peptide:<30} | {freq:<5} | {avg_score:<8.4f} | {cons_score:.4f}"
  )

# --- Imprimir Top Residuos Más Intersecados ---
print("\n" + "=" * 40)
print(f"{'Residuo (PDB)':<15} | {'Score de Intersección Acumulado'}")
print("-" * 40)
sorted_residues = sorted(residue_coverage.items(), key=lambda x: -x[1])
for res, score in sorted_residues[:10]:  # Top 10 residuos clave
  print(f"Res {res:<11} | {score:.4f}")

# --- Preparar datos para la gráfica ---
# Usamos el número de residuo real como coordenada X para que los huecos tengan tamaño físico real
x_ticks = sorted_res_nums
x_labels = []

for idx, r in enumerate(sorted_res_nums):
  three_letter = pdb_residues[r]
  one_letter = three_to_one.get(three_letter, "X")
  # Mostrar la numeración del PDB solo cada 20 residuos (o en el primer residuo),
  # pero mostrar la letra de TODOS los residuos de la secuencia.
  if idx % 20 == 0:
    x_labels.append(f"{one_letter}\n{r}")
  else:
    x_labels.append(one_letter)

# Agrupar en segmentos continuos para evitar que la línea atraviese los huecos
segments_x = []
segments_y = []

curr_x = [sorted_res_nums[0]]
curr_y = [residue_coverage.get(sorted_res_nums[0], 0.0)]

for i in range(1, len(sorted_res_nums)):
  r = sorted_res_nums[i]
  prev_r = sorted_res_nums[i - 1]

  if r == prev_r + 1:
    curr_x.append(r)
    curr_y.append(residue_coverage.get(r, 0.0))
  else:
    segments_x.append(curr_x)
    segments_y.append(curr_y)
    curr_x = [r]
    curr_y = [residue_coverage.get(r, 0.0)]

segments_x.append(curr_x)
segments_y.append(curr_y)

# --- Generar Gráfica ---
plt.figure(figsize=(24, 6))

for sx, sy in zip(segments_x, segments_y):
  plt.plot(
      sx,
      sy,
      marker="o",
      linestyle="-",
      color="#2b5c8f",
      linewidth=1.8,
      markersize=4,
  )

# Configurar el eje X con todos los residuos
plt.xticks(x_ticks, x_labels, fontsize=8)

plt.title(
    "Perfil de regiones interactuantes",
    fontsize=14,
    fontweight="bold",
)
plt.xlabel(
    pdb_file.split('.')[0],
    fontsize=11,
)
plt.ylabel("Score Acumulado de Consenso Ponderado", fontsize=11)
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

output_plot_filename = "cobertura_residuos_completa_"+pdb_file.split('.')[0]+".png"
plt.savefig(output_plot_filename, dpi=300)
print(
    f"\n[+] Gráfica completa guardada exitosamente como:"
    f" '{output_plot_filename}'"
)
