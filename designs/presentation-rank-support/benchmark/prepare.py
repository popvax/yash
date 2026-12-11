"""Rebuild the matched experiment rows and released-training overlap mask locally."""
import argparse
import csv
import hashlib
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_s1", type=Path)
    parser.add_argument("flurry_models", type=Path)
    parser.add_argument("net_train", type=Path)
    parser.add_argument("munis_el_train", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    for path, expected in [
        (args.data_s1, "ee0e390fce8d7263d94bb33478b1cd3492088125cfe4687323b9f05b337641d4"),
        (args.munis_el_train, "73a5be802fd513770be5490c5dd0d7ec8d8ac55fafc83953de151254511aa991"),
    ]:
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != expected:
                raise ValueError(f"Unexpected input hash for {path.name}")
    args.destination.mkdir(parents=True, exist_ok=False)
    cols = ["sample_group", "sample_id", "peptide", "hla", "n_flank", "c_flank", "hit"]
    data = pd.concat([df.loc[df.sample_group == "MULTIALLELIC-RECENT"] for df in
                      pd.read_csv(args.data_s1, usecols=cols, chunksize=100000, keep_default_na=False)])
    if len(data) != 2700700:
        raise ValueError("Unexpected RECENT record count")
    duplicate = data.duplicated(["sample_id", "peptide"], keep=False)
    if data.loc[duplicate].groupby(["sample_id", "peptide"]).hit.nunique().max() > 1:
        raise ValueError("Conflicting labels for the same candidate")
    data = data.drop_duplicates(["sample_id", "peptide"]).copy()
    candidates = set(data.peptide)
    seen = set()

    def scan(path, col):
        for group in pd.read_csv(path, usecols=[col], keep_default_na=False, chunksize=100000):
            seen.update(candidates.intersection(x.strip().upper() for x in group[col].unique()))

    scan(args.munis_el_train, "pep")
    for component in ("affinity", "processing_with_flanks", "processing_no_flank"):
        name = component.replace("processing_", "processing_predictor_")
        if name == "affinity":
            name = "affinity_predictor"
        scan(args.flurry_models / f"{name}_train_data.csv.bz2", "peptide")
    for source in ("ba", "el", "iedb", "cedar"):
        for i in range(5):
            with (args.net_train/f"c00{i}_{source}").open("rb") as f:
                for line in f:
                    if line.strip():
                        peptide = line.split(None, 1)[0].decode("ascii").upper()
                        if peptide in candidates:
                            seen.add(peptide)
    data["overlap"] = data.peptide.isin(seen).astype(int)
    data["left"] = data.n_flank.str[-5:].str.strip("X")
    data["right"] = data.c_flank.str[:5].str.strip("X")
    with (Path(__file__).parent/"overlap_counts.csv").open() as f:
        reference = {r["sample_id"]: r for r in csv.DictReader(f)}
    total_pairs = 0
    for i, (sample, group) in enumerate(data.groupby("sample_id", sort=True)):
        ref = reference.pop(sample)
        remaining = group[group.overlap == 0]
        counts = len(group), group.hit.sum(), len(remaining), remaining.hit.sum()
        if counts != tuple(int(ref[k]) for k in ("total", "positives", "retained", "retained_positives")):
            raise ValueError(f"Overlap counts differ in {sample}")
        if group.hla.nunique() != 1:
            raise ValueError("Multiple genotypes in one experiment")
        alleles = list(dict.fromkeys(group.hla.iloc[0].split()))
        total_pairs += len(alleles)*len(group)
        group.to_csv(args.destination / f"{i:02d}.csv.gz", index=False)
        print(i, sample, *counts, flush=True)
    if set(reference) != {"TOTAL"} or total_pairs != 15360729:
        raise ValueError("Incomplete coverage")
    print("Verified 20 experiments and 15,360,729 peptide-HLA pairs.")


if __name__ == "__main__":
    main()
