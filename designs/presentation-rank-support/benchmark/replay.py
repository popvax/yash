"""Recompute AP, fractional precision at K, macro means and optional paired tests."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
K = (5, 10, 20, 50)
METRICS = ["AP"] + [f"P@{k}" for k in K]
MODELS = ["MHCflurry BA", "MHCflurry PS", "MUNIS", "NetMHCpan", "Ensemble"]


def measure(n, p, groups):
    if not 0 < p < n or n < max(K):
        raise ValueError("Unexpected cohort size")
    if groups is None:
        harmonic = math.fsum(1/i for i in range(1, n+1))
        return [(p-1 + (n-p)*harmonic/n)/(n-1)] + [p/n]*len(K)
    hit = end = 0
    ap = 0.0
    top = [0.0]*len(K)
    for above, size, positives in groups:
        if above < end or not 0 < positives <= size or above+size > n:
            raise ValueError("Invalid or overlapping score blocks")
        hit += positives
        end = above + size
        ap += (positives/p)*(hit/end)
        for i, k in enumerate(K):
            top[i] += positives * min(1, max(0, (k-above)/size)) / k
    if hit != p:
        raise ValueError("Incomplete positive counts")
    return [ap] + top


def compare(records, path, keys, fields):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    expected = {tuple(r[k] for k in keys): r for r in rows}
    if len(expected) != len(rows) or expected.keys() != records.keys():
        raise ValueError(f"Unexpected records in {path.name}")
    for key, values in records.items():
        for field, v in zip(fields, values, strict=True):
            if not math.isclose(float(expected[key][field]), v, abs_tol=1e-10, rel_tol=1e-10):
                raise ValueError(f"{key} {field}: replay {v}, file {expected[key][field]}")


def sign_flip(x, np):
    x = x[np.abs(x) > 1e-12]
    threshold = abs(x.sum())
    if threshold < 1e-12:
        return 1.0
    def sums(a):
        v = np.zeros(1)
        for t in a:
            v = np.concatenate((v+t, v-t))
        return v
    l, r = sums(x[::2]), np.sort(sums(x[1::2]))
    lo = np.searchsorted(r, -threshold-l+1e-12, side="right")
    hi = np.searchsorted(r, threshold-l-1e-12, side="left")
    return float((lo + len(r) - hi).sum()) / (len(l)*len(r))


def statistics(scores, samples):
    import numpy as np
    comparisons = [("Ensemble", m) for m in MODELS[:-1]] + [("MHCflurry PS", "MHCflurry BA")]
    results = {}
    for cohort in ("all", "filtered"):
        for a, b in comparisons:
            for j, metric in enumerate(METRICS):
                def values(m):
                    return np.array([scores[s, cohort, m][j] for s in samples])
                diff = values(a) - values(b)
                rng = np.random.default_rng(20261211)
                ci = np.quantile(rng.choice(diff, (20000, len(diff))).mean(1), [.025, .975])
                results[cohort, a, b, metric] = [
                    100*diff.mean(), 100*diff.mean()/values(b).mean(),
                    sum(diff > 1e-12), sum(abs(diff) <= 1e-12), sum(diff < -1e-12),
                    ci[0]*100, ci[1]*100, sign_flip(diff, np)]
    adjusted = 0
    for i, row in enumerate(sorted(results.values(), key=lambda x: x[-1])):
        adjusted = min(1, max(adjusted, row[-1]*(len(results)-i)))
        row.append(adjusted)
    compare(results, HERE/"paired_statistics.csv", ["cohort", "method", "reference", "metric"],
            ["difference_pp", "relative_pct", "wins", "ties", "losses", "lower_pp", "upper_pp", "p", "p_holm"])
    print("Verified 50 paired sign-flip tests, Holm corrections and 20,000-resample intervals.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stats", action="store_true", help="also verify the paired tests (requires NumPy)")
    parser.add_argument("--blocks", type=Path, default=HERE/"positive-blocks.json.gz")
    args = parser.parse_args()
    scores, counts = {}, {}
    with gzip.open(args.blocks, "rt") as f:
        records = json.load(f)
    for row in records:
        s, c, n, p = (row[k] for k in ("sample", "cohort", "n", "positives"))
        if (s, c) in counts or set(row["blocks"]) != set(MODELS):
            raise ValueError("Duplicate experiment or missing method")
        counts[s, c] = n, p
        for model in MODELS + ["Random"]:
            scores[s, c, model] = measure(n, p, row["blocks"].get(model))
    samples = sorted({k[0] for k in counts})
    if len(samples) != 20 or len(records) != 40:
        raise ValueError("Expected 20 complete pairs of cohorts")
    compare(scores, HERE/"per_experiment_metrics.csv", ["sample_id", "cohort", "model"], METRICS)
    means = {}
    print("Cohort     Method              AP       P@5      P@10     P@20     P@50")
    for cohort, expected in [("all", (2678188, 25309)), ("filtered", (2214517, 3849))]:
        if tuple(map(sum, zip(*(counts[s, cohort] for s in samples)))) != expected:
            raise ValueError("Cohort totals differ")
        for method in MODELS + ["Random"]:
            values = list(map(mean, zip(*(scores[s, cohort, method] for s in samples))))
            means[cohort, method] = values
            print(f"{cohort:10} {method:15}", *(f"{v:8.3%}" for v in values))
    compare(means, HERE/"mean_metrics.csv", ["cohort", "model"], METRICS)
    print("Verified all 240 method/experiment/cohort rows and 12 macro means.")
    if args.stats:
        statistics(scores, samples)


if __name__ == "__main__":
    main()
