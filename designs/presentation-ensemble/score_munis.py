"""Fresh full-precision predictions using the five upstream flanked MUNIS checkpoints."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
import time

import torch
from esm.data import Alphabet


def encode(rows, mapping, n):
    a = Alphabet.from_architecture("ESM-1b")
    table = {}
    for name in {r["mhc"] for r in rows}:
        table[name] = a.encode(mapping[name.replace("*", "")][:n])
    seq, flank, kinds = [], [], []
    for r in rows:
        p, left, right = r["pep"], r["left"], r["right"]
        if not (8 <= len(p) <= 11 and len(left) <= 5 and len(right) <= 5):
            raise ValueError("Unexpected peptide or context")
        seq.append([a.cls_idx] + table[r["mhc"]] + [a.mask_idx] + a.encode(p) +
                   [a.eos_idx] + [a.padding_idx]*(15-len(p)))
        flank.append(a.encode(left+p+right) + [a.padding_idx]*(25-len(left+p+right)))
        kinds.append([0]*len(left) + [1]*len(p) + [0]*(25-len(left+p)))
    return [torch.tensor(x) for x in (seq, flank, kinds)]


def save(path, rows, scores):
    if len(rows) != len(scores) or not torch.isfinite(scores).all():
        raise ValueError("Invalid score vector")
    temp = path.with_suffix(".partial")
    with temp.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[*rows[0], "score"], lineterminator="\n")
        w.writeheader()
        for row, value in zip(rows, scores.tolist(), strict=True):
            w.writerow(dict(row, score=value))
    temp.replace(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("repo", type=Path)
    ap.add_argument("work", type=Path)
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    ap.add_argument("--batch", type=int, default=192)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--sample", action="store_true", help="Only score 32 evenly spaced control rows")
    args = ap.parse_args()
    if args.cache:
        torch.hub.set_dir(str(args.cache))
    sys.path.insert(0, str(args.repo.resolve()))
    from munis.model import MunisModel
    from munis.seqs import SEQUENCES, MIN_LEN
    with (args.work/"munis-input.csv").open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 17892 or len(set(tuple(r.values()) for r in rows)) != len(rows):
        raise ValueError("Wrong input size or duplicate contexts")
    if args.sample:
        rows = rows[::len(rows)//32][:32]
    torch.set_num_threads(2)
    torch.set_float32_matmul_precision("highest")
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    tensors = encode(rows, SEQUENCES, MIN_LEN)
    folder = Path(__file__).resolve().parent
    checks = dict(line.split("  ")[::-1] for line in (folder/"weights.sha256").read_text().splitlines())
    prefix = "control-" if args.sample else ""
    folds = []
    start = time.monotonic()
    with torch.inference_mode():
        for fold in range(1, 6):
            rel = f"models/flanks/model{fold}.ckpt"
            path = args.repo/rel
            with path.open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != checks[rel]:
                    raise ValueError("Unexpected checkpoint hash")
            ck = torch.load(path, map_location="cpu", weights_only=False)
            model = MunisModel(**ck["hyper_parameters"])
            state = {k: v for k, v in ck["state_dict"].items()
                     if not k.startswith(("lm.lm_head.", "lm.contact_head."))}
            model.load_state_dict(state, strict=True)
            if not model.use_flanks or model.pad_id != Alphabet.from_architecture("ESM-1b").padding_idx:
                raise ValueError("Unexpected MUNIS configuration")
            model.to(args.device).eval()
            chunks = []
            for i in range(0, len(rows), args.batch):
                data = [x[i:i+args.batch].to(args.device) for x in tensors]
                chunks.append(model(*data).flatten().sigmoid().cpu())
                n = min(i+args.batch, len(rows))
                if i % (20*args.batch) == 0 or n == len(rows):
                    print(f"fold {fold} {n}/{len(rows)} elapsed {time.monotonic()-start:.1f}s", flush=True)
            scores = torch.cat(chunks)
            save(args.work/f"{prefix}fold-{fold}.csv", rows, scores)
            folds.append(scores)
            del model, state, ck
    save(args.work/f"{prefix}munis.csv", rows, torch.stack(folds).mean(0))
    print("Verified all five model hashes and saved predictions", flush=True)


if __name__ == "__main__":
    main()
