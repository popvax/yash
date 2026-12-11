"""Join independent per-pair inferences to each original experiment in a checked order."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def pack(input_csv, predictions_csv, output_npz):
    data = pd.read_csv(input_csv, keep_default_na=False)
    if data.sample_id.nunique() != 1 or data.hla.nunique() != 1 or data.peptide.duplicated().any():
        raise ValueError("Expected a single de-duplicated experiment and genotype")
    alleles = list(dict.fromkeys(data.hla.iloc[0].replace("*", "").split()))
    keys = pd.MultiIndex.from_product([data.peptide, alleles], names=["peptide", "allele"])
    scores = pd.read_csv(predictions_csv, keep_default_na=False, float_precision="round_trip")
    scores["allele"] = scores.allele.str.replace("*", "", regex=False)
    scores = scores.set_index(["peptide", "allele"], verify_integrity=True)
    if len(scores) != len(keys) or not keys.isin(scores.index).all():
        raise ValueError("Incomplete or unexpected prediction keys")
    scores = scores.loc[keys]
    arrays = {}
    for col in ["ps", "net", "munis", "affinity_nm"]:
        values = scores[col].to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"Bad {col} values")
        if col != "affinity_nm" and (values > 1).any():
            raise ValueError("Use raw scores, not percentile ranks")
        arrays[col] = values.reshape(len(data), len(alleles))
    np.savez(output_npz, sample=data.sample_id.iloc[0], hit=data.hit.to_numpy(),
             overlap=data.overlap.to_numpy(), **arrays)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prepared", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("matrices", type=Path)
    args = parser.parse_args()
    args.matrices.mkdir(parents=True, exist_ok=False)
    for i in range(20):
        pack(args.prepared/f"{i:02d}.csv.gz", args.predictions/f"{i:02d}.csv.gz",
             args.matrices/f"{i:02d}.npz")
