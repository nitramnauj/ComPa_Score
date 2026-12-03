selected = {}
r26 = {}
with open('../Full_DataBases/d7NoLatN0.csv') as f:
        next(f)
        for line in f:
                pdb, *rcc, cath = line.strip().split(",")
                selected[pdb] = int(cath)
                r26[pdb] = rcc

print(rcc)

seed = 'Ab'
goal = 'B'

cath_num = {'A':1,'B':2,'Ab':3,'P':4,'S':6}

salida = open(f'sCerevisiaeParallels_{seed}_{goal}.csv','w')
mitA = {}
with open('sCerevisiaeParallels_chains.csv') as f:
        next(f)
        for line in f:
                pdb1, pdb2, org1, org2 = line.strip().split(',')
                if org1 == '0' or org2 == '0':
                        continue

                try:
                        cath1 = selected[pdb1]
                        cath2 = selected[pdb2]
                except:
                        continue
                if cath1 not in [cath_num[seed],cath_num[goal]] or cath2 not in [cath_num[seed],cath_num[goal]]:
                        continue
                if cath1 != cath2:
                        v1 = r26[pdb1]
                        v2 = r26[pdb2]
                        if cath1 == cath_num[seed]:
                                print(",".join([pdb1,pdb2,str(cath1),str(cath2)])+'\t'+",".join(v1)+"\t"+",".join(v2),file=salida)
                                mitA[pdb2] = None
                        else:
                                print(",".join([pdb2,pdb1,str(cath2),str(cath1)])+'\t'+",".join(v2)+"\t"+",".join(v1),file=salida)
                                mitA[pdb1] = None
salida.close()

print(len(mitA))

if '1ajyA02' in mitA:
        print('1ajyA02 in A')


alreadies = {}
salida = open(f'sCerevisiaeParallels_{seed}_x.csv','w')
with open('sCerevisiaeParallels_chains.csv') as f:
        next(f)
        for line in f:
                pdb1, pdb2, org1, org2 = line.strip().split(',')
                if org1 == '0' or org2 == '0':
                        continue

                if pdb1 in mitA or pdb2 in mitA:
                        continue

                try:
                        cath1 = selected[pdb1]
                        cath2 = selected[pdb2]
                except:
                        continue
                if cath1 != cath_num[seed] and cath2 != cath_num[seed]:
                        continue
                if cath1 == cath_num[goal] or cath2 == cath_num[goal]:
                        continue
                if cath1 == cath_num[seed]:
                        if pdb1 in alreadies:
                                continue
                        print(",".join([pdb1,pdb2,str(cath1),str(cath2)]),file=salida)
                        alreadies[pdb1] = None
                else:
                        if pdb2 in alreadies:
                                continue
                        print(",".join([pdb2,pdb1,str(cath2),str(cath1)]),file=salida)
                        alreadies[pdb2] = None
                if cath2 == cath_num[seed]:
                        if pdb2 in alreadies:
                                continue
                        print(",".join([pdb2,pdb1,str(cath2),str(cath1)]),file=salida)
                        alreadies[pdb2] = None


salida.close()
