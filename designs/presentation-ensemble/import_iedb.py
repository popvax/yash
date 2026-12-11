"""Convert local IEDB Next-Gen results JSON to the EL table. No network operations."""
import argparse
import csv
import json
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("folder", type=Path, help="directory containing net-*.txt and alleles.txt")
parser.add_argument("results", type=Path, nargs="+", help="one IEDB results JSON per batch, in order")
args = parser.parse_args()
alleles = (args.folder/"alleles.txt").read_text().strip().split(",")
scores = {}
for index, path in enumerate(args.results):
    peptides = (args.folder/f"net-{index}.txt").read_text().splitlines()
    tables = json.loads(path.read_text())["data"]["results"]
    table, = [t for t in tables if t["type"] == "peptide_table"]
    fields = [f["name"] for f in table["table_columns"]]
    expected = {(p, a) for p in peptides for a in alleles}
    for values in table["table_data"]:
        row = dict(zip(fields, values, strict=True))
        key = row["peptide"], row["allele"]
        score = float(row["netmhcpan_el-4.2_score"])
        if key in scores or key not in expected or not 0 <= score <= 1:
            raise ValueError("Duplicate, mismatched or invalid pair")
        if (row["start"], row["end"]) != (1, len(key[0])):
            raise ValueError("Unexpected peptide slicing")
        expected.remove(key)
        scores[key] = score
    if expected:
        raise ValueError("Incomplete batch")
if len(scores) != 17484:
    raise ValueError("Expected 2,914 peptides x 6 alleles")
with (args.folder/"net.csv").open("x", newline="") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["pep", "mhc", "score"])
    for key, score in sorted(scores.items()):
        writer.writerow([*key, score])
print("Verified", len(scores), "NetMHCpan EL predictions.")
