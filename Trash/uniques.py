uniques = {}
with open('sCerevisiaeParallels_A_P.csv') as f:
        for line in f:
                pair, vector1, vector = line.strip().split('\t')
                pdb1,*others = pair.split(',')
                uniques[pdb1] = None

print(len(uniques))

salida = open('sCerevisiae_bs_AMitPparallel.csv','w')
print('PDBID_Chain,RCC1,RCC2,RCC3,RCC4,RCC5,RCC6,RCC7,RCC8,RCC9,RCC10,RCC11,RCC12,RCC13,RCC14,RCC15,RCC16,RCC17,RCC18,RCC19,RCC20,RCC21,RCC22,RCC23,RCC24,RCC25,RCC26',file=salida)
#with open('../Transiciones/bigSample_correct_Ab_A_dirichlet.csv') as f:
with open('../Transiciones/bigSample_correct_A_P_dirichlet.csv') as f:
        next(f)
        for line in f:
                pdb_jm, *rcc_jm = line.strip().split(',')
                pdb_jm, model = pdb_jm.split('_')
                model = model[2:]
                if pdb_jm in uniques:
                        pdb = pdb_jm[:4]
                        chain = pdb_jm[4:]
                        print('/mnt/sde/juanmartin/RCC_2026/PDBs/'+pdb+'_model_'+model+'_chain_'+chain+'.pdb.gz_'+chain+','+','.join(rcc_jm) ,file=salida)
salida.close()
