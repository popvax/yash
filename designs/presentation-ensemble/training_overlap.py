"""Compare distinct candidate peptides with the released training sequences used in the benchmark."""
import argparse
import bz2
import csv
from pathlib import Path


TABLES = Path(__file__).resolve().parent / "tables"


def csv_matches(path, column, candidates):
    opener = bz2.open if path.suffix == ".bz2" else open
    with opener(path, "rt", newline="") as f:
        reader = csv.reader(f)
        index = next(reader).index(column)
        return candidates.intersection(row[index].strip().upper() for row in reader if row)


def audit(models, net_train, munis_el_train):
    with (TABLES / "peptides.tsv").open() as f:
        candidates = {row["peptide"] for row in csv.DictReader(f, delimiter="\t")}
    if len(candidates) != 2914:
        raise ValueError("Unexpected number of distinct candidate peptides")
    matches = {"MHCflurry": set(), "NetMHCpan": set(), "MUNIS": set()}
    for component in ("affinity_predictor", "processing_predictor_with_flanks",
                      "processing_predictor_no_flank"):
        path = models / f"{component}_train_data.csv.bz2"
        matches["MHCflurry"].update(csv_matches(path, "peptide", candidates))
    for source in ("ba", "el", "iedb", "cedar"):
        for fold in range(5):
            with (net_train / f"c00{fold}_{source}").open("rb") as f:
                for line in f:
                    fields = line.split(None, 1)
                    if fields:
                        peptide = fields[0].decode("ascii").upper()
                        if peptide in candidates:
                            matches["NetMHCpan"].add(peptide)
    matches["MUNIS"] = csv_matches(munis_el_train, "pep", candidates)
    matches["Any model"] = set.union(*matches.values())
    for model, hits in matches.items():
        print(f"{model}: {len(hits)}/{len(candidates)} ({len(hits)/len(candidates):.2%})")
    return matches


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path, help="Extracted MHCflurry presentation bundle")
    parser.add_argument("net_train", type=Path, help="Directory of NetMHCpan 4.2 partitions")
    parser.add_argument("munis_el_train", type=Path, help="MUNIS el_train.csv")
    args = parser.parse_args()
    audit(args.models, args.net_train, args.munis_el_train)
