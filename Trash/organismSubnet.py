entrada = open('./sCerevisiae_pdbs.txt')
humanPDB = {}
for line in entrada:
        aux = line[:-1].split(',')
        humanPDB[aux[0]] = None
entrada.close()
print(len(humanPDB))

entrada = open('../FoundParallels/ParallelsFromd7NoLatN0.txt')
salida = open('sCerevisiaeParallels.csv','w')
print('PDB1,PDB2,inOrg,inOrg',file=salida)
salida.close()

for line in entrada:
        aux = line[:-1].split(',')
        p1 = aux[0][:4]
        p2 = aux[1][:4]
        if p1 in humanPDB or p2 in humanPDB:
                salida = open('sCerevisiaeParallels.csv','a')
                if p1 in humanPDB:
                        to_print = '1'
                else:
                        to_print = '0'
                to_print += ','
                if p2 in humanPDB:
                        to_print += '1'
                else:
                        to_print += '0'
                print(line[:-1]+','+to_print,file=salida)
                #print(line[:-1]+','+to_print)
                salida.close()
entrada.close()
