chosen = {}
with open("sCerevisiae_pdbs_uniprot.tsv") as f:
        for line in f:
                chain, uniprot = line.strip().split(' ')
                chosen[chain] = uniprot

domain_dict = {}
with open("cath-domain-boundaries-seqreschopping.txt") as f:
        for line in f:
                domain, boundaries = line.strip().split('\t')
                if domain[:5] in chosen:
                        domain_dict[domain] = (chosen[domain[:5]],boundaries)

for d in domain_dict:
   print(d,domain_dict[d][0])

import twoRCC_v2 as rcc

# Configuración fija para todo el lote
PDB_DIR = "alphafold_pdb/"
ATOM_SELECTION = "backbone"
CUTOFF = 7.0
EXPORT_FILES = False  # Cambiar a True si también deseas guardar los archivos .txt

def main():
    resultados = {}

    for dom_key, (uniprot_id, boundaries) in domain_dict.items():
        #print(dom_key,uniprot_id,boundaries)
        pdb_file = f"{uniprot_id}.pdb"
        chain_id = dom_key[4]

        try:
            res, adj, cliques, pos, vec = rcc.process_protein(
                pdb_file,
                chain_id,
                ATOM_SELECTION,
                rcc.INCLUDE_HYDROGENS,
                CUTOFF,
                rcc.DISTANCE_METRIC,
                boundaries=boundaries,
                pdb_dir = PDB_DIR
            )
        except:
            #print(f"# [AVISO] Archivo no encontrado: {PDB_DIR}{pdb_file} (para {dom_key})")
            continue

        if vec is None:
            #print(f"# [AVISO] No se encontraron residuos para {dom_key} ({boundaries})")
            continue

        resultados[dom_key] = vec
        case_name = uniprot_id+'_'+dom_key[4:]
        print(f"{case_name},{dom_key},{', '.join(map(str, vec))}")

        if EXPORT_FILES:
            rcc.export_cliques_to_file(vec, res, cliques, f"NoLat5/rcc_{dom_key}.txt")

    return resultados

if __name__ == "__main__":
    main()
