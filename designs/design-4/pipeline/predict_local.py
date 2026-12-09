"""Run fresh local MHCflurry 2.3.14 predictions on Design #4 junction & antigen peptides.

Uses the pinned local models_class1_presentation bundle (Apache 2.0, MHCflurry 2.3.14).
Writes compact TSV predictions for:
  1. All unique candidate junction 8-11-mers (for exact 4-phase order/linker optimization)
  2. Independent full-chain verification (assembled junction + in-cassette target peptides)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

import mhcflurry


def load_alleles(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as fh:
        return [r["allele"] for r in csv.DictReader(fh, delimiter="\t")]


def predict_batch(predictor, alleles: list[str], peptides: list[str], out_path: Path, *, models_dir: Path, flanks: dict[str, tuple[str, str]] | None = None) -> dict:
    t0 = time.monotonic()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    open_fn = gzip.open if out_path.name.endswith(".gz") else open

    # MHCflurry predict_to_dataframe takes parallel lists of peptides/alleles/flanks
    n_peps = len(peptides)
    chunk_size = 2000
    total_rows = 0

    al_map = {a.replace("HLA-", "").replace("*", "").replace(":", ""): [a] for a in alleles}
    with open_fn(out_path, "wt", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["peptide", "allele", "affinity_nm", "affinity_percentile", "processing_score", "presentation_score", "presentation_percentile"])
        for start in range(0, n_peps, chunk_size):
            batch_peps = peptides[start : start + chunk_size]
            kwargs = {
                "peptides": batch_peps,
                "alleles": al_map,
                "include_affinity_percentile": True,
                "verbose": 0,
            }
            if flanks:
                kwargs["n_flanks"] = [flanks[p][0] for p in batch_peps]
                kwargs["c_flanks"] = [flanks[p][1] for p in batch_peps]
            df = predictor.predict(**kwargs)
            for row in df.itertuples(index=False):
                writer.writerow([
                    row.peptide,
                    row.best_allele,
                    f"{float(row.affinity):.8f}",
                    f"{float(row.affinity_percentile):.8f}",
                    f"{float(row.processing_score):.8f}",
                    f"{float(row.presentation_score):.8f}",
                    f"{float(row.presentation_percentile):.8f}",
                ])
                total_rows += 1
            if (start // chunk_size) % 2 == 0 or start + chunk_size >= n_peps:
                print(f"[mhcflurry] {min(start + chunk_size, n_peps)}/{n_peps} peptides ({time.monotonic() - t0:.1f}s)", flush=True)

    return {
        "mhcflurry_version": mhcflurry.__version__,
        "model_dir": str(models_dir),
        "unique_peptides": n_peps,
        "alleles": alleles,
        "total_rows": total_rows,
        "elapsed_seconds": round(time.monotonic() - t0, 2),
        "output_sha256": hashlib.sha256(out_path.read_bytes()).hexdigest(),
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--alleles", type=Path, required=True)
    p.add_argument("--peptides", type=Path, required=True, help="TSV with 'peptide' (and optional 'n_flank','c_flank') or plain text one peptide per line")
    p.add_argument("--models-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--receipt", type=Path)
    args = p.parse_args()

    alleles = load_alleles(args.alleles)
    flanks: dict[str, tuple[str, str]] | None = None
    peptides: list[str] = []
    if args.peptides.suffix == ".tsv":
        flanks = {}
        with args.peptides.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pep = r["peptide"].strip()
                if pep not in flanks:
                    peptides.append(pep)
                    flanks[pep] = (r.get("n_flank", ""), r.get("c_flank", ""))
    else:
        peptides = sorted({line.strip() for line in args.peptides.read_text().splitlines() if line.strip()})

    predictor = mhcflurry.Class1PresentationPredictor.load(str(args.models_dir))
    rec = predict_batch(predictor, alleles, peptides, args.output, models_dir=args.models_dir, flanks=flanks)
    if args.receipt:
        args.receipt.parent.mkdir(parents=True, exist_ok=True)
        args.receipt.write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps(rec, indent=2), flush=True)


if __name__ == "__main__":
    main()
