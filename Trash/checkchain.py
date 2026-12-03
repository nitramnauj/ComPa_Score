uniprot_chain_dict ={}
pdb_chains = {}
chain_uniprot_dict = {}
with open('../Negativos/pdb_chain_uniprot.csv') as f:
        next(f)
        next(f)
        for line in f:
                pdb, chain, unip, *anders = line.strip().split(',')
                if unip in uniprot_chain_dict:
                        uniprot_chain_dict[unip].append(pdb+chain)
                else:
                        uniprot_chain_dict[unip] = [pdb+chain]
                if pdb in pdb_chains:
                        pdb_chains[pdb].append(chain)
                else:
                        pdb_chains[pdb] = [chain]
                if pdb+chain not in chain_uniprot_dict:
                        chain_uniprot_dict[pdb+chain] = [unip]
                else:
                        chain_uniprot_dict[pdb+chain].append(unip)

#print(uniprot_chain_dict['P53941'])


yeast_pdbs = {}
with open('sCerevisiae_pdbs.txt') as f:
        for line in f:
                pdb, unip = line.strip().split(',')
                #if unip == 'P53941':
                        #print('sí está')
                try:
                        #print(pdb,unip,pdb_chains[pdb],uniprot_chain_dict[unip])
                        for p in uniprot_chain_dict[unip]:
                                #print(pdb,unip,p)
                                yeast_pdbs[p] = None
                except:
                        #print(pdb,unip,'no existe')
                        continue

alreadies = {}
print('+'*50)
for p in yeast_pdbs:
        for u in chain_uniprot_dict[p]:
                if u not in alreadies:
                        print(p,u)
                        alreadies[u] = None
print('+'*50)

entrada = open('../FoundParallels/ParallelsFromd7NoLatN0.txt')
salida = open('sCerevisiaeParallels_chains.csv','w')
print('PDB1,PDB2,inOrg,inOrg',file=salida)
salida.close()

for line in entrada:
        aux = line[:-1].split(',')
        p1 = aux[0][:5]
        p2 = aux[1][:5]
        if p1 in yeast_pdbs or p2 in yeast_pdbs:
                salida = open('sCerevisiaeParallels_chains.csv','a')
                if p1 in yeast_pdbs:
                        to_print = '1'
                else:
                        to_print = '0'
                to_print += ','
                if p2 in yeast_pdbs:
                        to_print += '1'
                else:
                        to_print += '0'
                print(line[:-1]+','+to_print,file=salida)
                #print(line[:-1]+','+to_print)
                salida.close()
entrada.close()
