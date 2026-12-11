"""Match the number passing 500 nM, pooled across the 20 external experiments."""
import argparse
from pathlib import Path

import numpy as np


def compute(directory):
    samples = []
    for i in range(20):
        with np.load(directory/f"{i:02d}.npz", allow_pickle=False) as data:
            samples.append((data["affinity_nm"].min(axis=1), data["ps"].max(axis=1),
                            data["hit"], data["overlap"]))
    a, ps, y, flag = map(np.concatenate, zip(*samples))
    for name, mask in (("all", np.ones(len(a), bool)), ("filtered", flag == 0)):
        s, b, hit = ps[mask], a[mask] <= 500, y[mask]
        k = int(b.sum())
        cutoff = np.partition(s, -k)[-k]
        keep = s >= cutoff
        print(name, "entries", len(s), "observed", int(hit.sum()), "PS threshold", cutoff,
              "BA retained", k, "PS retained", int(keep.sum()),
              "BA positives", int(hit[b].sum()), "PS positives", int(hit[keep].sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Output directory of pack.py")
    compute(parser.parse_args().directory)
