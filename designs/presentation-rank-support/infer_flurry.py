"""Fresh HLA-I presentation and BA predictions on unpadded source contexts."""
import argparse
import csv
from mhcflurry import Class1PresentationPredictor

parser = argparse.ArgumentParser()
parser.add_argument("models")
parser.add_argument("inputs")
parser.add_argument("output")
args = parser.parse_args()
with open(args.inputs) as f:
    q = list(csv.DictReader(f))
targets = sorted({(r["pep"], r["left"], r["right"]) for r in q})
alleles = sorted({r["mhc"] for r in q})
peps, left, right = map(list, zip(*targets))
model = Class1PresentationPredictor.load(args.models)
result = model.predict(peptides=peps, alleles={a: [a] for a in alleles},
                       n_flanks=left, c_flanks=right, verbose=0)
if len(result) != len(q) or not result.presentation_score.between(0, 1).all():
    raise ValueError("Unexpected MHCflurry output")
with open(args.output, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["pep", "mhc", "left", "right", "score", "affinity_nm"])
    for row in result.itertuples():
        p, l, c = targets[row.peptide_num]
        if row.peptide != p:
            raise ValueError("Mismatched peptide")
        w.writerow([p, row.sample_name, l, c, row.presentation_score, row.affinity])
print(len(result), "fresh pairs")
