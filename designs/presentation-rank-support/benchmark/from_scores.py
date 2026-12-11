"""Re-rank full per-allele matrices and write the sufficient statistics for offline replay."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import rankdata


def positive_groups(scores, labels):
    """Keep every tie block containing hits, including all decoys in those blocks."""
    order = np.argsort(-scores, kind="stable")
    sorted_scores = scores[order]
    start = np.r_[0, 1 + np.flatnonzero(np.diff(sorted_scores))]
    size = np.diff(np.r_[start, len(order)])
    hits = np.add.reduceat(labels[order].astype(np.int64), start)
    return np.column_stack((start, size, hits))[hits > 0].tolist()


def summarize(sample, hit, overlap, ps, net, munis, ba):
    if not all(x.shape == ps.shape and np.isfinite(x).all() for x in (ps, net, munis)):
        raise ValueError("Invalid presentation matrix")
    if len(hit) != len(ps) or hit.shape != overlap.shape or ba.shape != hit.shape:
        raise ValueError("Mismatched candidate axes")
    if not np.isin(hit, [0, 1]).all() or not np.isfinite(ba).all():
        raise ValueError("Invalid labels or BA")
    for cohort, mask in [("all", np.ones(len(hit), dtype=bool)), ("filtered", overlap == 0)]:
        y = hit[mask]
        ranks = [rankdata(-x[mask], axis=0, method="average") for x in (ps, net, munis)]
        scores = {m: -v.min(axis=1) for m, v in zip(("MHCflurry PS", "NetMHCpan", "MUNIS"), ranks)}
        scores["Ensemble"] = -(sum(ranks) / 3).min(axis=1)
        scores["MHCflurry BA"] = ba[mask]
        yield dict(sample=sample, cohort=cohort, n=len(y), positives=int(y.sum()),
                   blocks={m: positive_groups(s, y) for m, s in scores.items()})


def from_npz(path):
    with np.load(path, allow_pickle=False) as f:
        a = f["affinity_nm"]
        if a.shape != f["ps"].shape or not np.isfinite(a).all() or (a <= 0).any():
            raise ValueError("Bad affinity matrix")
        contrib = (1 + np.exp(-350/150)) * expit((350-a)/150)
        contrib[(a >= 5000) | (contrib < 1e-5)] = 0
        yield from summarize(str(f["sample"]), f["hit"], f["overlap"], f["ps"],
                             f["net"], f["munis"], contrib.sum(axis=1))


def save(records, out):
    data = json.dumps(records, separators=(",", ":"), sort_keys=True, allow_nan=False)
    out.write_bytes(gzip.compress(data.encode(), mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    records = [r for f in sorted(args.directory.glob("*.npz")) for r in from_npz(f)]
    if len(records) != 40 or len({r["sample"] for r in records}) != 20:
        raise ValueError("Expected 20 experiments")
    save(records, args.output)
