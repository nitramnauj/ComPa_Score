af2_rcc = {}
with open('d7NoLat_af2.rcc') as f:
        for line in f:
                unip, pdb, *rcc = line.strip().split(',')
                af2_rcc[pdb] = (unip, ",".join(x.strip() for x in rcc))

#print(len(af2_rcc))

seed= 'Ab'
goal = 'B'

salida = open(f'sCerevisiaeParallels_{seed}_{goal}_AF2.csv','w')
with open(f'sCerevisiaeParallels_{seed}_{goal}.csv') as entrada:
        for line in entrada:
                pair, v1, v2 = line.strip().split('\t')
                pdb1, pdb2, c1, c2 = pair.split(',')
                try:
                        unip, v2 = af2_rcc[pdb2]
                        print(",".join([pdb1,unip,c1,c2])+'\t'+v1+'\t'+v2,file=salida)
                except:
                        continue

salida.close()
