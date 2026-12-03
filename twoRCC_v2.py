#!/usr/bin/env python3
"""
Comparación de cliques maximales entre dos proteínas.
Calcula vectores de 26 dimensiones, mide el ángulo entre ellos y
guarda información de cliques si el ángulo es pequeño.
"""

import sys
import os
import math
import time
from collections import defaultdict

# ----------------------------------------------------------------------
# CONFIGURACIÓN
# ----------------------------------------------------------------------
#1nhlA_4n3xD
PDB_FILE_1 = "1cns.pdb"
CHAIN_ID_1 = "A"

# Usar DOMAIN = "" y BOUNDARIES = None para toda la cadena
DOMAIN = "01"
BOUNDARIES = "1-87,146-243"

PDB_FILE_2 = "1cns.pdb"
CHAIN_ID_2 = "A"

ATOM_SELECTION = "backbone"
INCLUDE_HYDROGENS = False

DISTANCE_METRIC = "avg"
CUTOFF = 7.0

ANGLE_THRESHOLD = 90.0
CLIQUE_TIMEOUT = 300  # <--- Tiempo límite en segundos para buscar cliques (5 minutos = 300s)

ENABLE_VISUALIZATION = False
EXPORT_FILES = False

SHOW_PEPTIDE_BONDS = True
SHOW_CLIQUE_EDGES = True
COLOR_POLYHEDRA = True

# ----------------------------------------------------------------------
# Datos auxiliares
# ----------------------------------------------------------------------
ELECTRONEGATIVITY = {
    'H': 2.20, 'C': 2.55, 'N': 3.04, 'O': 3.44, 'S': 2.58, 'P': 2.19,
    'F': 3.98, 'CL': 3.16, 'BR': 2.96, 'I': 2.66, 'SE': 2.55
}

AA_MASS = {
    'ALA': 89.09, 'ARG': 174.20, 'ASN': 132.12, 'ASP': 133.10, 'CYS': 121.15,
    'GLN': 146.14, 'GLU': 147.13, 'GLY': 75.07, 'HIS': 155.16, 'ILE': 131.17,
    'LEU': 131.17, 'LYS': 146.19, 'MET': 149.21, 'PHE': 165.19, 'PRO': 115.13,
    'SER': 105.09, 'THR': 119.12, 'TRP': 204.23, 'TYR': 181.19, 'VAL': 117.15
}
DEFAULT_MASS = 110.0

AA_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

BACKBONE_ATOMS = {'N', 'CA', 'C', 'O'}

# Orden de las 26 clases con nombres únicos para "ninguno_contiguo"
VECTOR_CLASS_ORDER = [
    # Tamaño 3
    "3_ninguno_contiguo", "2_contiguos_1_suelto", "3_contiguos",
    # Tamaño 4
    "4_ninguno_contiguo", "2_contiguos_2_sueltos", "2_contiguos_2_contiguos",
    "3_contiguos_1_suelto", "4_contiguos",
    # Tamaño 5
    "5_ninguno_contiguo", "2_contiguos_3_sueltos", "3_contiguos_2_sueltos",
    "4_contiguos_1_suelto", "2_contiguos_2_contiguos_1_suelto",
    "3_contiguos_2_contiguos", "5_contiguos",
    # Tamaño 6
    "6_ninguno_contiguo", "2_contiguos_4_sueltos", "3_contiguos_3_sueltos",
    "2_contiguos_2_contiguos_2_sueltos", "4_contiguos_2_sueltos",
    "3_contiguos_2_contiguos_1_suelto", "5_contiguos_1_suelto",
    "2_contiguos_2_contiguos_2_contiguos", "4_contiguos_2_contiguos",
    "3_contiguos_3_contiguos", "6_contiguos"
]

# ----------------------------------------------------------------------
# Parseo de PDB
# ----------------------------------------------------------------------
def parse_pdb(filename, chain=None, atom_selection='all', include_h=True, pdb_dir='../../../RCC_2026/PDBs/'):
    residues = []
    current_resid = None
    current_res = None

    #with open('./PDBs/'+filename, 'r') as f:
    with open(pdb_dir+filename, 'r') as f:
        for line in f:
            if line.startswith('ATOM'):  # solo ATOM, ignora HETATM
                atom_name = line[12:16].strip()
                res_name = line[17:20].strip()
                chain_id = line[21]
                res_num_str = line[22:26].strip()
                B_factor = float(line[60:66].strip())
                if B_factor < 70 and len(filename.split('.')[0]) > 4:
                    continue

                try:
                    res_num = int(res_num_str)
                except ValueError:
                    continue
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                element = line[76:78].strip()
                if not element:
                    element = atom_name[0]

                # Filtrar por cadena
                if chain is not None and chain_id != chain:
                    continue

                # Filtrar hidrógenos
                if not include_h and element.upper() == 'H':
                    continue

                # Aplicar selección de átomos
                if atom_selection == 'alpha':
                    if atom_name != 'CA':
                        continue
                elif atom_selection == 'backbone':
                    if atom_name not in BACKBONE_ATOMS:
                        continue
                elif atom_selection == 'sidechain':
                    if atom_name in BACKBONE_ATOMS:
                        continue
                # 'all' no filtra más

                # Agrupar por resiudo
                res_key = (chain_id, res_num, res_name)
                if current_resid != res_key:
                    if current_res is not None:
                        residues.append(current_res)
                    current_res = {
                        'resname': res_name,
                        'resid': res_num,
                        'chain': chain_id,
                        'atoms': []
                    }
                    current_resid = res_key
                current_res['atoms'].append({
                    'name': atom_name,
                    'element': element.upper(),
                    'coord': (x, y, z)
                })
            elif line.startswith('ENDMDL'):
                break

        if current_res is not None:
            residues.append(current_res)

    return residues

def parse_boundaries(boundaries_str):
    if not boundaries_str:
        return None
    segments = []
    for part in str(boundaries_str).split(','):
        part = part.strip()
        if not part:
            continue
        start_str, end_str = part.rsplit('-', 1)
        segments.append((int(start_str), int(end_str)))
    return segments

def parse_seqres(filename, chain=None, pdb_dir='../../../RCC_2026/PDBs/'):
    """Extrae la secuencia completa SEQRES (3 letras) de la cadena desde el encabezado del PDB."""
    seq = []
    with open(pdb_dir + filename, 'r') as f:
        for line in f:
            if line.startswith('SEQRES'):
                chain_id = line[11]
                if chain is not None and chain_id != chain:
                    continue
                seq.extend(line[19:70].split())
            elif line.startswith('ATOM'):
                break
    return seq


def assign_seqres_indices(residues, seqres_list):
    """Asigna a cada residuo ATOM su índice 1-based correspondiente en SEQRES."""
    m, n = len(seqres_list), len(residues)
    if m == 0 or n == 0:
        return

    # Caso rápido: misma longitud y coincidencia directa 1 a 1
    if m == n and all(
        seqres_list[i] == residues[i]['resname'] or {seqres_list[i], residues[i]['resname']} == {'MET', 'MSE'}
        for i in range(n)
    ):
        for i, res in enumerate(residues):
            res['seqres_id'] = i + 1
        return

    # Alineamiento global (Needleman-Wunsch) para mapear huecos N/C-terminales o internos
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        dp[i][0] = -i
    for j in range(1, n + 1):
        dp[0][j] = -j

    for i in range(1, m + 1):
        s_res = seqres_list[i - 1]
        row_prev = dp[i - 1]
        row_curr = dp[i]
        for j in range(1, n + 1):
            a_res = residues[j - 1]['resname']
            match_score = 2 if (s_res == a_res or {s_res, a_res} == {'MET', 'MSE'}) else -1
            diag = row_prev[j - 1] + match_score
            up = row_prev[j] - 1
            left = row_curr[j - 1] - 1
            row_curr[j] = diag if (diag >= up and diag >= left) else (up if up >= left else left)

    i, j = m, n
    while i > 0 and j > 0:
        s_res = seqres_list[i - 1]
        a_res = residues[j - 1]['resname']
        match_score = 2 if (s_res == a_res or {s_res, a_res} == {'MET', 'MSE'}) else -1
        if dp[i][j] == dp[i - 1][j - 1] + match_score:
            residues[j - 1]['seqres_id'] = i
            i -= 1
            j -= 1
        elif dp[i][j] == dp[i - 1][j] - 1:
            i -= 1
        else:
            j -= 1


# ----------------------------------------------------------------------
# Métricas de posición y distancia
# ----------------------------------------------------------------------
def residue_position(residue, metric='com'):
    atoms = residue['atoms']
    if not atoms:
        return None

    if metric == 'min':
        raise ValueError("La métrica 'min' no es para posición representativa.")
    elif metric == 'avg':
        n = len(atoms)
        x = sum(a['coord'][0] for a in atoms) / n
        y = sum(a['coord'][1] for a in atoms) / n
        z = sum(a['coord'][2] for a in atoms) / n
        return (x, y, z)
    elif metric == 'com':
        atomic_mass = {
            'H': 1.00794, 'C': 12.01070, 'N': 14.00670, 'O': 15.99940,
            'S': 32.06500, 'P': 30.97376, 'SE': 78.96000
        }
        total_mass = 0.0
        wx, wy, wz = 0.0, 0.0, 0.0
        for a in atoms:
            mass = atomic_mass.get(a['element'], 12.0)
            total_mass += mass
            wx += mass * a['coord'][0]
            wy += mass * a['coord'][1]
            wz += mass * a['coord'][2]
        if total_mass == 0:
            return None
        return (wx/total_mass, wy/total_mass, wz/total_mass)
    elif metric == 'electroneg':
        total_eneg = 0.0
        wx = wy = wz = 0.0
        for a in atoms:
            eneg = ELECTRONEGATIVITY.get(a['element'], 2.5)
            total_eneg += eneg
            wx += eneg * a['coord'][0]
            wy += eneg * a['coord'][1]
            wz += eneg * a['coord'][2]
        if total_eneg == 0:
            return None
        return (wx/total_eneg, wy/total_eneg, wz/total_eneg)
    else:
        raise ValueError(f"Métrica desconocida: {metric}")

def distance_between_residues(res1, res2, metric='min'):
    if metric == 'min':
        min_dist = float('inf')
        for a1 in res1['atoms']:
            x1, y1, z1 = a1['coord']
            for a2 in res2['atoms']:
                x2, y2, z2 = a2['coord']
                d2 = (x1-x2)**2 + (y1-y2)**2 + (z1-z2)**2
                if d2 < min_dist:
                    min_dist = d2
        return math.sqrt(min_dist) if min_dist != float('inf') else float('nan')
    else:
        pos1 = residue_position(res1, metric)
        pos2 = residue_position(res2, metric)
        if pos1 is None or pos2 is None:
            return float('nan')
        return math.sqrt((pos1[0]-pos2[0])**2 + (pos1[1]-pos2[1])**2 + (pos1[2]-pos2[2])**2)

# ----------------------------------------------------------------------
# Grafo de adyacencias
# ----------------------------------------------------------------------
def build_adjacency(residues, cutoff, metric='min'):
    n = len(residues)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            d = distance_between_residues(residues[i], residues[j], metric)
            if d <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj

# ----------------------------------------------------------------------
# Algoritmo de Tomita
# ----------------------------------------------------------------------
class TomitaTimeoutError(Exception):
    """Excepción para abortar inmediatamente la recursión si se agota el tiempo."""
    pass

def tomita(R, P, X, adj, cliques, start_time, timeout):
    if time.time()-start_time>timeout:
        raise TomitaTimeoutError()

    if not P and not X:
        cliques.append(R[:])
        return
    P_union_X = P + X
    if P_union_X:
        P_sorted = sorted(P, key=lambda v: -len([u for u in adj[v] if u in P]))
        for v in P_sorted:
            if all(w in adj[v] for w in R):
                R_new = R + [v]
                P_new = [u for u in P if u in adj[v]]
                X_new = [u for u in X if u in adj[v]]
                tomita(R_new, P_new, X_new, adj, cliques, start_time, timeout)
                P.remove(v)
                X.append(v)

def find_cliques(adj, timeout):
    n = len(adj)
    P = list(range(n))
    cliques = []
    start_time = time.time()
    try:
        tomita([], P, [], adj, cliques, start_time, timeout)
    except TomitaTimeoutError:
        print(f"\n[ALERTA] Se excedio el tiempo límite de {timeout/60:.1} minutos buscando cliques.")
        print("Abordando búsqueda. Se devolverá una lista vacía de cliques.")
        return []
    return cliques

# ----------------------------------------------------------------------
# Clasificación con nombres únicos para "ninguno_contiguo"
# ----------------------------------------------------------------------
def classify_clique_by_continuity(clique_indices, residues):
    sorted_idx = sorted(clique_indices, key=lambda i: residues[i]['resid'])
    n = len(sorted_idx)
    edges_consecutive = []
    for i in range(n):
        for j in range(i+1, n):
            r1 = residues[sorted_idx[i]]
            r2 = residues[sorted_idx[j]]
            if r1['chain'] == r2['chain'] and abs(r1['resid'] - r2['resid']) == 1:
                edges_consecutive.append((i, j))
    adj_cons = [[] for _ in range(n)]
    for i, j in edges_consecutive:
        adj_cons[i].append(j)
        adj_cons[j].append(i)
    visited = [False] * n
    components = []
    for i in range(n):
        if not visited[i]:
            comp = []
            stack = [i]
            visited[i] = True
            while stack:
                v = stack.pop()
                comp.append(v)
                for u in adj_cons[v]:
                    if not visited[u]:
                        visited[u] = True
                        stack.append(u)
            components.append(sorted(comp))
    comp_sizes = tuple(sorted([len(c) for c in components], reverse=True))

    # Patrones con nombres únicos (n_ninguno_contiguo)
    if n == 3:
        patterns = {
            (3,): "3_contiguos",
            (2,1): "2_contiguos_1_suelto",
            (1,1,1): "3_ninguno_contiguo"
        }
    elif n == 4:
        patterns = {
            (4,): "4_contiguos",
            (3,1): "3_contiguos_1_suelto",
            (2,2): "2_contiguos_2_contiguos",
            (2,1,1): "2_contiguos_2_sueltos",
            (1,1,1,1): "4_ninguno_contiguo"
        }
    elif n == 5:
        patterns = {
            (5,): "5_contiguos",
            (4,1): "4_contiguos_1_suelto",
            (3,2): "3_contiguos_2_contiguos",
            (3,1,1): "3_contiguos_2_sueltos",
            (2,2,1): "2_contiguos_2_contiguos_1_suelto",
            (2,1,1,1): "2_contiguos_3_sueltos",
            (1,1,1,1,1): "5_ninguno_contiguo"
        }
    elif n == 6:
        patterns = {
            (6,): "6_contiguos",
            (5,1): "5_contiguos_1_suelto",
            (4,2): "4_contiguos_2_contiguos",
            (4,1,1): "4_contiguos_2_sueltos",
            (3,3): "3_contiguos_3_contiguos",
            (3,2,1): "3_contiguos_2_contiguos_1_suelto",
            (3,1,1,1): "3_contiguos_3_sueltos",
            (2,2,2): "2_contiguos_2_contiguos_2_contiguos",
            (2,2,1,1): "2_contiguos_2_contiguos_2_sueltos",
            (2,1,1,1,1): "2_contiguos_4_sueltos",
            (1,1,1,1,1,1): "6_ninguno_contiguo"
        }
    else:
        patterns = {}
    return n, patterns.get(comp_sizes, f"{n}_patron_{comp_sizes}")

# ----------------------------------------------------------------------
# Vector de 26 clases
# ----------------------------------------------------------------------
def compute_clique_vector(cliques, residues):
    total_counts = {s: defaultdict(int) for s in (3,4,5,6)}
    for c in cliques:
        size = len(c)
        if size in total_counts:
            _, pattern = classify_clique_by_continuity(c, residues)
            total_counts[size][pattern] += 1

    vector = []
    block_lengths = {3:3, 4:5, 5:7, 6:11}
    idx = 0
    for size in (3,4,5,6):
        block = VECTOR_CLASS_ORDER[idx:idx+block_lengths[size]]
        idx += block_lengths[size]
        counts = total_counts[size]
        for pattern in block:
            vector.append(counts.get(pattern, 0))
    return vector

# ----------------------------------------------------------------------
# Ángulo entre vectores
# ----------------------------------------------------------------------
def angle_between(v1, v2):
    dot = sum(a*b for a,b in zip(v1, v2))
    norm1 = math.sqrt(sum(a*a for a in v1))
    norm2 = math.sqrt(sum(b*b for b in v2))
    if norm1 == 0 or norm2 == 0:
        return 90.0
    cos = max(-1.0, min(1.0, dot/(norm1*norm2)))
    return math.degrees(math.acos(cos))

# ----------------------------------------------------------------------
# Exportación: un archivo tabulado por proteína
# ----------------------------------------------------------------------
def export_cliques_to_file(vector, residues, cliques, filename):
    """
    Escribe un archivo tabulado con columnas:
    tamaño, patrón, aminoácidos (separados por comas)
    Solo incluye cliques de tamaños 3, 4, 5 y 6.
    """
    with open(filename, 'w') as f:
        to_print = ','.join(map(str,vector))
        pdbchain = filename.split('.')[0].split('_')[1]
        pdb = pdbchain[:4]
        chain = pdbchain[4:]
        f.write(pdb+'_'+chain+','+to_print+'\n')
        f.write("tamaño\tpatrón\tresiduos\n")
        for clique in cliques:
            size = len(clique)
            if size not in (3,4,5,6):
                continue
            _, pattern = classify_clique_by_continuity(clique, residues)
            # Ordenar residuos del clique por número de residuo
            sorted_clique = sorted(clique, key=lambda i: residues[i]['resid'])
            residues_str = ','.join(
                f"{AA_3TO1.get(residues[i]['resname'], residues[i]['resname'][0])}{residues[i]['resid']}"
                for i in sorted_clique
            )
            f.write(f"{size}\t{pattern}\t{residues_str}\n")
    #print(f"Archivo {filename} generado.")

# ----------------------------------------------------------------------
# Visualización 3D
# ----------------------------------------------------------------------
def visualize_protein(residues, adj, cliques, positions, metric_name, title):
    try:
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d import Axes3D
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    except ImportError:
        print("Matplotlib no disponible, omitiendo visualización.")
        return

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    n = len(residues)
    xs = [pos[0] for pos in positions]
    ys = [pos[1] for pos in positions]
    zs = [pos[2] for pos in positions]

    for i, res in enumerate(residues):
        mass = AA_MASS.get(res['resname'], DEFAULT_MASS)
        size = 20 + mass / 10.0
        ax.scatter(xs[i], ys[i], zs[i], s=size, c='lightblue', alpha=0.7, edgecolors='k')
        label = f"{AA_3TO1.get(res['resname'], res['resname'][0])}{res['resid']}"
        ax.text(xs[i], ys[i], zs[i] + 1.5, label, fontsize=8, ha='center', va='bottom')

    if SHOW_PEPTIDE_BONDS:
        sorted_idx = sorted(range(n), key=lambda i: residues[i]['resid'])
        for k in range(len(sorted_idx)-1):
            i, j = sorted_idx[k], sorted_idx[k+1]
            if residues[i]['chain'] == residues[j]['chain'] and abs(residues[i]['resid'] - residues[j]['resid']) == 1:
                ax.plot([xs[i], xs[j]], [ys[i], ys[j]], [zs[i], zs[j]], color='gray', linewidth=1, alpha=0.5)

    if SHOW_CLIQUE_EDGES:
        drawn = set()
        for clique in cliques:
            if len(clique) in (3,4,5,6):
                for i in range(len(clique)):
                    for j in range(i+1, len(clique)):
                        u, v = clique[i], clique[j]
                        if u > v: u, v = v, u
                        if (u, v) not in drawn:
                            drawn.add((u, v))
                            ax.plot([xs[u], xs[v]], [ys[u], ys[v]], [zs[u], zs[v]], color='red', linewidth=2, alpha=0.8)

    if COLOR_POLYHEDRA:
        try:
            from scipy.spatial import ConvexHull
            color_map = {4: 'green', 5: 'blue', 6: 'red'}
            for clique in cliques:
                size = len(clique)
                if size in color_map:
                    pts = [positions[i] for i in clique]
                    try:
                        hull = ConvexHull(pts)
                        col = color_map[size]
                        for simplex in hull.simplices:
                            poly = [pts[idx] for idx in simplex]
                            poly3d = Poly3DCollection([poly], alpha=0.3, facecolor=col, edgecolor='none')
                            ax.add_collection3d(poly3d)
                    except:
                        pass
        except ImportError:
            pass

    ax.set_xlabel('X (Å)'); ax.set_ylabel('Y (Å)'); ax.set_zlabel('Z (Å)')
    ax.set_title(title)
    plt.show()

# ----------------------------------------------------------------------
# Procesar una proteína
# ----------------------------------------------------------------------
def process_protein(pdb_file, chain, atom_selection, include_h, cutoff, metric, boundaries=None, pdb_dir='../../../RCC_2026/PDBs/'):
    residues = parse_pdb(pdb_file, chain=chain, atom_selection=atom_selection, include_h=include_h, pdb_dir=pdb_dir)
    segments = parse_boundaries(boundaries)
    if segments is not None:
        seqres_list = parse_seqres(pdb_file, chain=chain, pdb_dir=pdb_dir)
        if seqres_list:
            assign_seqres_indices(residues, seqres_list)
            residues = [
                res for res in residues
                if res.get('seqres_id') is not None
                and any(seg_start <= res['seqres_id'] <= seg_end for seg_start, seg_end in segments)
            ]
        else:
            residues = [
                res for res in residues
                if any(seg_start <= res['resid'] <= seg_end for seg_start, seg_end in segments)
            ]

    #print(f"Proteína {pdb_file} cadena {chain}: {len(residues)} residuos encontrados.")
    if not residues:
        return None, None, None, None, None

    if metric == 'min':
        positions = [residue_position(res, 'com') or (0,0,0) for res in residues]
    else:
        positions = [residue_position(res, metric) or (0,0,0) for res in residues]
    #print(len(positions))
    #print('Construyendo matriz de adyacencias')
    adj = build_adjacency(residues, cutoff, metric)
    #print('Matriz de adyacencias construida')
    cliques = find_cliques(adj, timeout=CLIQUE_TIMEOUT)
    #if cliques:
    #    print(f"  Cliques maximales totales: {len(cliques)}")
    vector = compute_clique_vector(cliques, residues)
    return residues, adj, cliques, positions, vector

# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    if ATOM_SELECTION == "backbone":
        output_dir = "NoLat"+str(int(CUTOFF))
    else:
        output_dir = "Lat"+str(int(CUTOFF))
    os.makedirs(output_dir, exist_ok=True)

    target_id_1 = PDB_FILE_1.split('.')[0] + CHAIN_ID_1 + DOMAIN

    cliques_name_1 = output_dir+"/"+'rcc_'+PDB_FILE_1.split('.')[0]+CHAIN_ID_1+'.txt'
    cliques_name_2 = output_dir+"/"+'rcc_'+PDB_FILE_2.split('.')[0]+CHAIN_ID_2+'.txt'

    print("Procesando primera proteína...")
    res1, adj1, cliques1, pos1, vec1 = process_protein(
        PDB_FILE_1, CHAIN_ID_1, ATOM_SELECTION, INCLUDE_HYDROGENS, CUTOFF, DISTANCE_METRIC, boundaries=BOUNDARIES)
    if res1 is None:
        sys.exit(1)

    if DOMAIN or BOUNDARIES is not None or cliques_name_1 == cliques_name_2:
        print(f"{target_id_1},{', '.join(map(str, vec1))}")
        if EXPORT_FILES:
            export_cliques_to_file(vec1, res1, cliques1, cliques_name_1)
        if ENABLE_VISUALIZATION:
            visualize_protein(res1, adj1, cliques1, pos1, DISTANCE_METRIC, f"Proteína 1 ({target_id_1})")
        return vec1

    print("\nProcesando segunda proteína...")
    res2, adj2, cliques2, pos2, vec2 = process_protein(
        PDB_FILE_2, CHAIN_ID_2, ATOM_SELECTION, INCLUDE_HYDROGENS, CUTOFF, DISTANCE_METRIC)
    if res2 is None:
        sys.exit(1)

    print("\nVector de cliques proteína 1:")
    print(vec1)
    print("Vector de cliques proteína 2:")
    print(vec2)

    angle = angle_between(vec1, vec2)
    print(f"\nÁngulo entre los vectores: {angle:.2f}°")

    if angle <= ANGLE_THRESHOLD:
        print("El ángulo es menor o igual al umbral, generando archivos de cliques...")
        export_cliques_to_file(vec1, res1, cliques1, cliques_name_1)
        export_cliques_to_file(vec2, res2, cliques2, cliques_name_2)
    else:
        print("Ángulo mayor que el umbral, no se generan archivos de cliques.")

    if ENABLE_VISUALIZATION:
        print("\nMostrando visualización 3D de la primera proteína...")
        visualize_protein(res1, adj1, cliques1, pos1, DISTANCE_METRIC, f"Proteína 1 ({PDB_FILE_1})")
        print("Mostrando visualización 3D de la segunda proteína...")
        visualize_protein(res2, adj2, cliques2, pos2, DISTANCE_METRIC, f"Proteína 2 ({PDB_FILE_2})")
    #print(vec1)
    return vec1, vec2, angle

if __name__ == "__main__":
    main()
