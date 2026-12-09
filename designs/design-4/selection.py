"""Build or verify Design #4's 22-region selection from verified repository evidence.

Incorporates community audit findings from:
  - PR #8 (designs/allele-calibration/): allele-calibrated rank awareness & locus balance
  - PR #9 (designs/community-hxrdxkxvxd/): KCTD19 0/2 coding-strand exclusion & TJP2 p.S886P rescue
  - PR #12 (designs/design-3-read-audit/): single-jump canonical splice gate (retaining NBPF14)
    and spliced sense-strand + GTEx v10 CTA safety gate (retaining PRAME)

Offline only: reads bundled evidence in this repository and runs no remote jobs.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "src"))

from yash_vaccine.hydrophobicity import summarize as evaluate_sequence
from yash_vaccine.io import require_assertions

D3_SELECTED = REPO / "designs/design-3/selection/selected.tsv"
D2_ALL_MUTS = REPO / "designs/design-2/inputs/predictions/mutations/all-ranked-regions.tsv"
D2_VAR_EV = REPO / "designs/design-2/inputs/mutations/variant-evidence.tsv"
SPLICE_WINDOWS = REPO / "data/shared-rna/splicing/reconstruction/patient-windows.jsonl.gz"
PR9_STRAND = REPO / "designs/community-hxrdxkxvxd/exports/rna-strand-audit.tsv"
PR12_MUT = REPO / "designs/design-3-read-audit/outputs/paired-mutation-rna-audit.tsv"
PR12_CTA = REPO / "designs/design-3-read-audit/outputs/cta-gdna-and-gtex-audit.tsv"
PR12_SPLICE = REPO / "designs/design-3-read-audit/outputs/splice-top5-read-audit.tsv"

EXCLUDED_FROM_D3: dict[str, tuple[str, str]] = {
    "REG_9dde223e9bf58444173b": (
        "PR #9 & PR #12",
        "KCTD19 p.G920R has 0 coding-strand vs 2 opposite-strand mutant RNA fragments in reverse-stranded RNA_TN25-112103.bam",
    ),
    "REG_6a492ad25bc739969e40": (
        "PR #12",
        "F5 splice uses non-canonical CT-AC motif (motif_agrees_with_gene=False), tandem-repeat gap, and liver-enriched clotting gene in liver biopsy (78x liver vs pancreas)",
    ),
    "REG_43c17f5844fb05456835": (
        "PR #12",
        "HLA-B AG20 fails single-jump gate (2 jumps: 2D deletion + 85094N cross-locus jump); without 2D it translates 100% identically to germline HLA-C*01:02 (0 tumor DNA reads)",
    ),
    "REG_463147fb26e0938a4cc4": (
        "PR #12",
        "HSF1 splice uses non-canonical CT-GC motif (motif_agrees_with_gene=False) with contradicting mates and poly-C failure tails in 16/17 reads",
    ),
    "REG_43525196a04b74490f29": (
        "PR #12",
        "KMT2D splice uses non-canonical CT-GC motif (motif_agrees_with_gene=False) and collapses 3 -> 1 unique molecule after coordinate deduplication",
    ),
    "REG_a391cc51fbd08e062be3": (
        "PR #12",
        "SPATA31A6 CTA shows FFPE gDNA-like signal (0 canonical spliced fragments, 57.3% sense)",
    ),
    "REG_73d812fbc5c9353da35b": (
        "PR #12",
        "LRRC36 CTA shows FFPE gDNA-like signal (1 canonical spliced fragment, 61.0% sense) and 4.67 TPM in normal GTEx v10 lung",
    ),
    "REG_436ff2a1af597e184676": (
        "PR #12",
        "YBX2 CTA shows no spliced sense-strand tumour mRNA (1 canonical spliced fragment, 39.7% sense) and substantial GTEx v10 normal expression (colon 22.9, small intestine 13.3, thyroid 8.1 TPM)",
    ),
    "REG_faac00cfb1186184893a": (
        "PR #12",
        "TEKT5 CTA shows FFPE gDNA-like signal (1 canonical spliced fragment, 51.2% sense)",
    ),
}

TJP2_VARIANT_ID = "mn_chr9_69246779_T_C"
TJP2_REGION_ID = "REG_ef71940c452b9b68a401"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def verify_single_jump_window(window_id: str) -> int:
    with gzip.open(SPLICE_WINDOWS, "rt", encoding="utf-8") as fh:
        for line in fh:
            rec = json.loads(line)
            if rec.get("window_id") == window_id:
                paths = rec.get("genomic_path_support") or []
                if not paths:
                    raise ValueError(f"Missing genomic_path_support for {window_id}")
                max_jumps = 0
                for p in paths:
                    pos = p["genomic_positions_0based"]
                    jumps = sum(1 for i in range(1, len(pos)) if abs(pos[i] - pos[i - 1]) != 1)
                    max_jumps = max(max_jumps, jumps)
                return max_jumps
    raise ValueError(f"Window not found in patient-windows.jsonl.gz: {window_id}")


def build_selection() -> tuple[list[dict[str, str]], list[dict[str, str]], dict]:
    d3_rows = read_tsv(D3_SELECTED)
    if len(d3_rows) != 30:
        raise ValueError(f"Expected 30 regions in Design #3, got {len(d3_rows)}")

    pr12_mut = {r["antigen_id"]: r for r in read_tsv(PR12_MUT)}
    pr9_strand = {r["variant_id"]: r for r in read_tsv(PR9_STRAND)}
    pr12_cta = {r["gene"]: r for r in read_tsv(PR12_CTA)}
    pr12_splice = {r["window_id"]: r for r in read_tsv(PR12_SPLICE)}

    # Locate TJP2 (AL358113.1 readthrough) in Design #2's paired mutation pool
    tjp2_row = None
    for r in read_tsv(D2_ALL_MUTS):
        if r["variant_id"] == TJP2_VARIANT_ID:
            tjp2_row = r
            break
    if tjp2_row is None:
        raise ValueError(f"Could not find {TJP2_VARIANT_ID} in {D2_ALL_MUTS}")

    tjp2_strand = pr9_strand.get(TJP2_VARIANT_ID)
    if not tjp2_strand or int(tjp2_strand["coding_strand_alt_fragments"]) < 2:
        raise ValueError("TJP2 coding-strand RNA evidence check failed")

    # Verify NBPF14 single-jump continuity directly from patient-windows.jsonl.gz
    nbpf14_jumps = verify_single_jump_window("RNA_SPLICE_63ad26a57e2e2b74ce43")
    if nbpf14_jumps != 1:
        raise ValueError(f"NBPF14 expected 1 genomic jump, found {nbpf14_jumps}")

    kept: list[dict[str, str]] = []
    audit: list[dict[str, str]] = []

    for r in d3_rows:
        rid = r["region_id"]
        gene = r["gene"]
        src = r["source"]
        if rid in EXCLUDED_FROM_D3:
            src_pr, reason = EXCLUDED_FROM_D3[rid]
            audit.append({
                "region_id": rid,
                "gene": gene,
                "source": src,
                "protein_change": r.get("protein_change", ""),
                "sequence": r["sequence"],
                "design3_antigen_id": r["antigen_id"],
                "decision": "EXCLUDED",
                "attribution": src_pr,
                "reason": reason,
            })
            continue

        row = dict(r)
        notes = []
        if r["antigen_id"] in pr12_mut:
            m = pr12_mut[r["antigen_id"]]
            row["coding_strand_alt_fragments"] = m["alt_coding_strand_fragments"]
            row["coding_strand_unique_molecules"] = m["alt_coding_strand_unique_molecules"]
            row["opposite_strand_alt_fragments"] = m["alt_opposite_strand_fragments"]
            if int(m["alt_coding_strand_unique_molecules"]) < 2:
                notes.append(f"shallow_or_dedup_rna_molecules={m['alt_coding_strand_unique_molecules']}")
        elif r.get("variant_id") in pr9_strand:
            s = pr9_strand[r["variant_id"]]
            row["coding_strand_alt_fragments"] = s["coding_strand_alt_fragments"]
            row["coding_strand_unique_molecules"] = ""
            row["opposite_strand_alt_fragments"] = s["opposite_strand_alt_fragments"]
        else:
            row["coding_strand_alt_fragments"] = ""
            row["coding_strand_unique_molecules"] = ""
            row["opposite_strand_alt_fragments"] = ""

        if src == "SPLICE":
            sp = pr12_splice[r["window_id"]]
            if sp["motif_agrees_with_gene"] != "True" or int(sp["genomic_jumps"]) != 1 or int(sp["unique_full_window_molecules_after_coord_dedup"]) < 2:
                raise ValueError(f"Retained splice {gene} failed PR #12 strict checks")
            row["design4_evidence_note"] = (
                f"Single-jump ({nbpf14_jumps}) canonical {sp['gene_strand_motif']} intron; "
                f"{sp['unique_full_window_molecules_after_coord_dedup']} unique coord-dedup full-window molecules"
            )
        elif src == "CTA/SELF":
            ct = pr12_cta[gene]
            if int(ct["canonical_spliced_unique_fragments"]) < 2 or float(ct["pct_sense"]) < 65.0:
                raise ValueError(f"Retained CTA {gene} failed spliced sense-strand check")
            row["design4_evidence_note"] = (
                f"Spliced sense-strand mRNA verified ({ct['canonical_spliced_unique_fragments']} unique spliced frags, "
                f"{ct['pct_sense']}% sense, GTEx v10 testis-restricted)"
            )
        elif src == "FUSION" and gene == "CDH1::NRG1":
            row["design4_evidence_note"] = (
                "Canonical in-frame driver fusion; 508.95 nM raw affinity but clears <=2% rank gate "
                "(0.711% on HLA-A*01:01; 246 nM allele-neutral per PR #8)"
            )
        elif gene == "TGFBR2":
            notes.append("single_allele_dependency=HLA-A*33:03_across_all_gates (PR #8)")
            row["design4_evidence_note"] = "; ".join(notes)
        elif gene == "PLEC":
            notes.append("weakest_predicted_binder_1.62pct_rank_single_allele_C*07:02 (PR #8)")
            row["design4_evidence_note"] = "; ".join(notes)
        else:
            row["design4_evidence_note"] = "; ".join(notes) if notes else "Retained from Design #3"

        kept.append(row)
        audit.append({
            "region_id": rid,
            "gene": gene,
            "source": src,
            "protein_change": r.get("protein_change", ""),
            "sequence": r["sequence"],
            "design3_antigen_id": r["antigen_id"],
            "decision": "SELECTED",
            "attribution": "Design #3 (retained)",
            "reason": row["design4_evidence_note"],
        })

    # Add rescued TJP2 p.S886P right after the paired-DNA/RNA mutations (before Guardant additions)
    tjp2_hydro = evaluate_sequence(tjp2_row["sequence"])
    if tjp2_hydro["status"] != "PASS":
        raise ValueError(f"TJP2 failed hydropathy gate: {tjp2_hydro}")

    tjp2_entry = {k: "" for k in kept[0].keys()}
    tjp2_entry.update({
        "variant_id": TJP2_VARIANT_ID,
        "protein_id": tjp2_row["protein_id"],
        "gene": "TJP2",
        "DNA_annotation_protein_change": "p.S886P",
        "DNA_annotation_transcript_id": tjp2_row["DNA_annotation_transcript_id"],
        "RNA_supported_transcript_ids": tjp2_row["RNA_supported_transcript_ids"],
        "sequence": tjp2_row["sequence"],
        "window_start_0based": tjp2_row["window_start_0based"],
        "window_end_exclusive": tjp2_row["window_end_exclusive"],
        "target_start_in_window": tjp2_row["target_start_in_window"],
        "target_end_in_window": tjp2_row["target_end_in_window"],
        "affinity_contribution_sum": tjp2_row["affinity_contribution_sum"],
        "best_target_affinity_nm": tjp2_row["best_target_affinity_nm"],
        "passes_500nm_gate": "True",
        "supplied_gene_value": "",
        "rna_alternate_fraction": tjp2_row["rna_alternate_fraction"],
        "expression_proxy": "",
        "weighted_score": "",
        "primary_DNA_eligible": "True",
        "gene_assignment_unambiguous": "False",
        "DNA_evidence_tier": "PAIRED_NORMAL_SUPPORTED",
        "somatic_status": "SUPPORTED_PAIRED_SOMATIC",
        "source": "MUTATION",
        "event_id": TJP2_VARIANT_ID,
        "region_id": TJP2_REGION_ID,
        "protein_change": "p.S886P",
        "normalized_allele": '["chr9", 69246779, "T", "C"]',
        "native_affinity_sum": tjp2_row["affinity_contribution_sum"],
        "primary_window_eligible": "True",
        "hydrophobicity": json.dumps(tjp2_hydro),
        "best_target_peptide": "EAVWVPEGK",
        "best_target_allele": "HLA-A*33:03",
        "hydrophobicity_pass": "True",
        "manual_inclusion": "True",
        "admission_exception": "RESCUED_OVERLAPPING_READTHROUGH_AL358113.1_WITH_29_CODING_RNA_FRAGMENTS",
        "patient_RNA_sequence_confirmed": "True",
        "sequence_basis": "Isovar paired-DNA/RNA reconstruction (Design #2 pool, rescued per PR #9)",
        "coding_strand_alt_fragments": tjp2_strand["coding_strand_alt_fragments"],
        "coding_strand_unique_molecules": "",
        "opposite_strand_alt_fragments": tjp2_strand["opposite_strand_alt_fragments"],
        "design4_evidence_note": (
            "Rescued paired somatic mutation (PR #9): 29 coding-strand / 0 opposite-strand mutant RNA fragments, "
            "805 coding-strand spliced reads in +-20kb, HLA-A*33:03 (212.5 nM); previously excluded only due to AL358113.1 readthrough label"
        ),
    })

    # Order cleanly: 13 paired-DNA/RNA mutations (incl. H2BC12 + TJP2), 5 Guardant plasma VUSs, 1 splice, 1 CTA, 2 fusions
    paired_muts = [r for r in kept if r["source"] == "MUTATION" and r.get("source_subtype") != "GUARDANT_REFERENCE_DERIVED"]
    guardant_muts = [r for r in kept if r["source"] == "MUTATION" and r.get("source_subtype") == "GUARDANT_REFERENCE_DERIVED"]
    splices = [r for r in kept if r["source"] == "SPLICE"]
    ctas = [r for r in kept if r["source"] == "CTA/SELF"]
    fusions = [r for r in kept if r["source"] == "FUSION"]

    final_rows = paired_muts + [tjp2_entry] + guardant_muts + splices + ctas + fusions
    audit.append({
        "region_id": TJP2_REGION_ID,
        "gene": "TJP2",
        "source": "MUTATION",
        "protein_change": "p.S886P",
        "sequence": tjp2_entry["sequence"],
        "design3_antigen_id": "",
        "decision": "ADDED",
        "attribution": "PR #9 (rescued from Design #2 paired pool)",
        "reason": tjp2_entry["design4_evidence_note"],
    })

    # Re-assign local AG01..AG22 IDs and validate hydropathy & uniqueness
    seen_ids: set[str] = set()
    seen_seqs: set[str] = set()
    for idx, row in enumerate(final_rows, start=1):
        row["antigen_id"] = f"AG{idx:02d}"
        if len(row["sequence"]) != 25:
            raise ValueError(f"Expected 25-aa window for {row['gene']}, got {len(row['sequence'])}")
        hydro = evaluate_sequence(row["sequence"])
        if hydro["status"] != "PASS":
            raise ValueError(f"Hydropathy fail for {row['gene']}: {hydro}")
        if row["region_id"] in seen_ids or row["sequence"] in seen_seqs:
            raise ValueError(f"Duplicate region or sequence: {row['region_id']}")
        seen_ids.add(row["region_id"])
        seen_seqs.add(row["sequence"])

    counts = dict(Counter(r["source"] for r in final_rows))
    summary = {
        "status": "SELECTION_VERIFIED",
        "design": "design-4",
        "regions": len(final_rows),
        "sources": counts,
        "added_vs_design3": ["TJP2 p.S886P (REG_ef71940c452b9b68a401)"],
        "excluded_vs_design3": [
            f"{a['gene']} ({a['source']}, {a['design3_antigen_id']})"
            for a in audit
            if a["decision"] == "EXCLUDED"
        ],
        "nbpf14_genomic_jumps_verified": nbpf14_jumps,
        "inputs_sha256": {
            str(p.relative_to(REPO)): sha(p)
            for p in [D3_SELECTED, D2_ALL_MUTS, SPLICE_WINDOWS, PR9_STRAND, PR12_MUT, PR12_CTA, PR12_SPLICE]
        },
        "new_raw_read_processing": False,
        "new_model_inference": False,
    }
    return final_rows, audit, summary


def encode_tsv(rows: list[dict[str, str]]) -> bytes:
    buf = io.StringIO(newline="")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    w = csv.DictWriter(buf, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode("utf-8")


def render_outputs(rows: list[dict[str, str]], audit: list[dict[str, str]], summary: dict) -> dict[str, bytes]:
    fasta_lines = "".join(f">{r['antigen_id']}|{r['source']}|{r['gene']}|{r['region_id']}\n{r['sequence']}\n" for r in rows)
    return {
        "selected.tsv": encode_tsv(rows),
        "selected.json": (json.dumps(rows, indent=2) + "\n").encode("utf-8"),
        "selected.fasta": fasta_lines.encode("utf-8"),
        "audit.tsv": encode_tsv(audit),
        "summary.json": (json.dumps(summary, indent=2) + "\n").encode("utf-8"),
    }


def main() -> None:
    require_assertions("design-4 selection")
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="Write selection outputs into designs/design-4/selection/")
    mode.add_argument("--verify", action="store_true", help="Verify recorded selection outputs byte-for-byte")
    p.add_argument("--output", type=Path, help="Write replay selection outputs to a fresh directory")
    args = p.parse_args()

    rows, audit, summary = build_selection()
    outputs = render_outputs(rows, audit, summary)

    if args.output:
        if args.output.exists() and any(args.output.iterdir()):
            raise ValueError(f"Output directory must be empty/fresh: {args.output}")
        args.output.mkdir(parents=True, exist_ok=True)
        for name, body in outputs.items():
            (args.output / name).write_bytes(body)
        print(json.dumps({"status": "REPLAY_WRITTEN", "output": str(args.output), "regions": len(rows), "sources": summary["sources"]}))
        return

    sel_dir = HERE / "selection"
    if args.write:
        sel_dir.mkdir(parents=True, exist_ok=True)
        for name, body in outputs.items():
            (sel_dir / name).write_bytes(body)
        print(json.dumps({"status": "SELECTION_WRITTEN", "regions": len(rows), "sources": summary["sources"]}))
        return

    # Default / --verify
    for name, expected in outputs.items():
        path = sel_dir / name
        if not path.is_file() or path.read_bytes() != expected:
            raise ValueError(f"Selection artifact mismatch: {path}")
    print(json.dumps({"status": "SELECTION_VERIFIED", "regions": len(rows), "sources": summary["sources"]}))


if __name__ == "__main__":
    main()
