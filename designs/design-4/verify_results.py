"""Offline verifier for Design #4 (22 regions, 673-aa protein, 2,162-nt known RNA).

Verifies:
  1. Selection derivation & byte-for-byte selection artifacts (`selection.py --verify`)
  2. Protein assembly invariants (exact 22 antigens once, SEC/MITD bounds, KD19 <= 1.6 hydropathy)
  3. Fresh local MHCflurry 2.3.14 junction verification (`final-check.json` matches protein/components)
  4. PopRNA mRNA/CDS/GenBank input & output SHA-256 digests (`mrna/verification.json`)
"""
from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src"))

from yash_vaccine.hydrophobicity import protein_screen
from yash_vaccine.io import require_assertions


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify() -> dict:
    require_assertions("design-4 verify_results")

    # 1. Verify selection byte-for-byte
    subprocess.run([sys.executable, str(HERE / "selection.py"), "--verify"], check=True)
    selected = list(csv.DictReader((HERE / "selection/selected.tsv").open(newline=""), delimiter="\t"))
    if len(selected) != 22:
        raise ValueError(f"Expected 22 selected regions, got {len(selected)}")

    # 2. Verify protein tiling, SEC/MITD bounds, antigen set, and full-chain hydropathy
    prot_dir = HERE / "construct/protein"
    cassette = "".join(line.strip() for line in (prot_dir / "cassette.fasta").read_text().splitlines() if not line.startswith(">"))
    components = list(csv.DictReader((prot_dir / "components.tsv").open(newline=""), delimiter="\t"))
    for c in components:
        c["start_aa"] = int(c["start_aa"])
        c["end_aa"] = int(c["end_aa"])
        if cassette[c["start_aa"] : c["end_aa"]] != c["aa"]:
            raise ValueError(f"Protein component slice mismatch: {c['name']}")
    ant_parts = [c for c in components if c["kind"] == "antigen"]
    if sorted((c["region_id"], c["aa"]) for c in ant_parts) != sorted((r["region_id"], r["sequence"]) for r in selected):
        raise ValueError("Assembled antigens do not match selection/selected.tsv")
    _, hydro = protein_screen(cassette, components)
    if hydro["status"] != "PASS" or hydro["unexpected_high_windows"] != 0:
        raise ValueError(f"Full-chain hydropathy failed: {hydro}")

    # 3. Verify final-check.json matches protein & components SHA-256
    fc = json.loads((HERE / "construct/final-check.json").read_text())
    if fc["status"] != "FRESH_FULL_JUNCTION_CHECK_PASSED":
        raise ValueError("Unexpected final-check status")
    if fc["protein_sha256"] != sha(prot_dir / "cassette.fasta"):
        raise ValueError("Protein FASTA checksum mismatch with final-check.json")
    if fc["components_sha256"] != sha(prot_dir / "components.tsv"):
        raise ValueError("Components TSV checksum mismatch with final-check.json")
    if not fc["threshold_classifications_identical"] or fc["totals"]["strong_rank"] != 0:
        raise ValueError("Junction check invariant failed")

    # 4. Verify all recorded PopRNA / GenBank input & output SHA-256 digests
    mrna_dir = HERE / "construct/mrna"
    ver = json.loads((mrna_dir / "verification.json").read_text())
    if ver["status"] != "KNOWN_NUCLEOTIDE_SEGMENTS_VERIFIED_POLYA_UNSPECIFIED":
        raise ValueError("Unexpected mRNA verification status")
    checked_files = 0
    for rel, expected in {**ver["input_sha256"], **ver["output_sha256"]}.items():
        path = (mrna_dir / rel).resolve()
        if not path.is_file() or sha(path) != expected:
            raise ValueError(f"mRNA artifact checksum mismatch: {rel}")
        checked_files += 1

    return {
        "status": "VERIFIED",
        "design": "design-4",
        "regions": len(selected),
        "protein_length_aa": len(cassette),
        "known_rna_length_nt": ver["lengths"]["known_rna_segments_nt"][0],
        "junction_strong_rank": fc["totals"]["strong_rank"],
        "junction_mild_rank": fc["totals"]["mild_rank"],
        "mrna_files_sha256_checked": checked_files,
        "polyA_status": ver["polyA_status"],
    }


def main() -> None:
    print(json.dumps(verify(), indent=2))


if __name__ == "__main__":
    main()
