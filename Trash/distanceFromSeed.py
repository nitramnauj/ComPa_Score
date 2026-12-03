import numpy as np
from collections import defaultdict
import csv
import subprocess
from io import StringIO

def predict_vector(vector, model_file):

    arff = "tmp_predict.arff"

    with open(arff, "w") as f:

        f.write("@relation prediction\n\n")

        for i in range(26):
            f.write(f"@attribute RCC{i+1} numeric\n")

        f.write("@attribute Class {1,2,3,4,6}\n\n")
        f.write("@data\n")

        line = ",".join(map(str, vector))
        f.write(f"{line},3\n")

    cmd = [
        "java",
        "-Xmx5g",
        "-cp",
        "weka.jar:autoweka.jar",
        "weka.classifiers.meta.AutoWEKAClassifier",
        "-T",
        arff,
        "-l",
        model_file,
        "-classifications",
        "weka.classifiers.evaluation.output.prediction.CSV"
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True
    )

    for line in result.stdout.splitlines():
        if line.startswith("1,"):
            predicted = line.split(",")[2].split(":")[1]
            #print(predicted)
            break

    return predicted


seed = 'Ab'
goal = 'B'
af2 = ''
cath_num = {'A':1,'B':2,'Ab':3,'P':4,'S':6}


uniques = {}
with open(f'sCerevisiaeParallels_{seed}_{goal}{af2}.csv') as f:
        for line in f:
                pair, vector1, vector2 = line.strip().split('\t')
                vector2 = vector2.split(',')
                pdb1,pdb2,*others = pair.split(',')
                uniques[pdb1] = (pdb2,np.array(list(map(int,vector2))))

print(len(uniques),pdb1)
#print(uniques)

modelos = defaultdict(dict)
with open(f'../Transiciones/bigSample_correct_{seed}_{goal}_dirichlet_sC.csv') as f:
        reader = csv.reader(f)
        header = next(reader)

        for row in reader:
                dom_jm = row[0]
                rcc_jm = np.array(list(map(int,row[1:])))

                dominio, joinMorph = dom_jm.rsplit('_',1)

                if dominio in uniques:
                        modelos[dominio][joinMorph] = rcc_jm

modelos = dict(modelos)

print(len(modelos))


volumen = {}
for m in modelos:
        M = np.array(list(modelos[m].values()))

        rcc_min = M.min(axis=0)
        rcc_max = M.max(axis=0)

        volumen[m] = (rcc_min, rcc_max)

compas = []
for pdb in modelos:
        rcc_min = volumen[pdb][0]
        rcc_max = volumen[pdb][1]
        rcc_test = uniques[pdb][1]
        pdb_generated = uniques[pdb][0]

        cath = predict_vector(rcc_test,'d7NoLat_rcc-cath.wekaModel')
        '''
        if cath != str(cath_num[goal]):
                continue
        '''
        discrepancy = np.where(rcc_test < rcc_min, -1,
                                np.where(rcc_test > rcc_max, 1, 0))

        #print(discrepancy)

        coverage = np.mean(discrepancy == 0)

        excess = np.maximum(rcc_test - rcc_max, 0)
        deficit = np.maximum(rcc_min - rcc_test, 0)

        distance = np.sum(excess + deficit)

        compa = int(1000*coverage)-distance
        #print(pdb,coverage,distance,compa,cath)
        print(pdb,coverage,pdb_generated,compa,cath)
        compas.append(compa)


import matplotlib.pyplot as plt

plt.hist(compas,bins=40)
plt.xlim(0,1000)

plt.savefig(f'compas_{seed}_{goal}{af2}.png')
