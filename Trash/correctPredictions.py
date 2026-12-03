import csv

seed = 'A'
goal = 'Ab'

pred_file = f"SynthTrans/class_classifications_B_{seed}_{goal}_dirichlet_sC.csv"
data_file = f"bigSample_transformados_{seed}{goal}_dirichlet_sCerevisiae.csv"
#data_file = "paralelos_transformados_dirichlet.csv"
out_file = f"bigSample_correct_{seed}_{goal}_dirichlet_sC.csv"

cath_num = {'A':1,'B':2,'Ab':3,'P':4,'S':6}
cath_target = cath_num[goal]

predictions = []

with open(pred_file) as f:
    for line in f:
        line = line.strip()

        # Saltar cabecera y líneas vacías
        if (not line or
            line.startswith("=") or
            line.startswith("inst#")):
            continue

        fields = line.split(",")

        # inst#,actual,predicted,error,prediction
        predicted = fields[2]

        # "3:3" -> 3
        predicted_class = predicted.split(":")[0]

        predictions.append(predicted_class)

with open(data_file) as fin, open(out_file, "w", newline="") as fout:

    reader = csv.reader(fin)
    writer = csv.writer(fout)

    header = next(reader)
    writer.writerow(header)

    for row, pred in zip(reader, predictions):
        if pred == str(cath_target):
            writer.writerow(row)

print(f"{out_file} generado.")
