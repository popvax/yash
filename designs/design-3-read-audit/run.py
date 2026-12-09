#!/usr/bin/env python3
"""Read-level and reference-integrity audit of Design #3 (popvax/yash).

This is an independent, read-only computational audit. It modifies no recorded
designs or shared evidence and proposes no assembled construct.

Modes:
  --offline  Uses only bundled repository files and Python's standard library.
             Verifies the multi-jump (extra-indel) bypass in Design #3's
             reference-join splice gate (89/167 passing windows, including AG20
             HLA-B), splice motif/strand flags, Illumina flowcell tile distances
             for unmarked optical duplicates, and liver-biopsy hepatocyte markers.
  --full     Runs --offline plus remote HTTP range-request inspections of the
             published tumor RNA, tumor DNA, and matched-normal WGS BAMs, plus
             Ensembl REST (GRCh38), IMGT/HLA (hla_nuc.fasta), and GTEx Portal
             API v2. Requires pysam, requests, and biopython.
  --verify   Re-runs --offline into a temporary directory, checks every offline
             artifact against recorded results/, and validates SHA-256 digests
             in results/manifest.json.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
DESIGN_DIR = Path(__file__).resolve().parent
DEFAULT_RESULTS_DIR = DESIGN_DIR / "outputs"

RNA_BAM_URL = "https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/RNA_TN25-112103.bam"
DNA_BAM_URL = "https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/DNA_TN25-112103.bam"
NORMAL_BAM_URL = "https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/normal/normal.recal.bam"
IMGT_HLA_NUC_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/fasta/hla_nuc.fasta"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def exact_binomial_two_sided_or_greater(k: int, n: int, p: float = 0.5) -> float:
    """Exact one-sided P(X >= k) for X ~ Binomial(n, p)."""
    if n <= 0:
        return 1.0
    total = 0.0
    for i in range(k, n + 1):
        total += math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i))
    return min(1.0, total)


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def load_expression_table(repo_root: Path) -> dict[str, float]:
    expr: dict[str, float] = {}
    path = repo_root / "data/expression/vendor-transformed-expression.tsv"
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("Gene\t") or line.startswith("gene\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                try:
                    expr[parts[0]] = float(parts[1])
                except ValueError:
                    pass
    return expr


def parse_illumina_coords(qname: str) -> tuple[str, str, int, int] | None:
    parts = qname.split(":")
    if len(parts) >= 7:
        try:
            return (parts[3], parts[4], int(parts[5]), int(parts[6]))
        except ValueError:
            return None
    return None


def find_genomic_jumps(gpos: list[int]) -> list[dict[str, int]]:
    jumps = []
    for i in range(1, len(gpos)):
        diff = gpos[i] - gpos[i - 1]
        if abs(diff) != 1:
            jumps.append(
                {
                    "window_nt_index": i,
                    "prev_pos_0based": gpos[i - 1],
                    "next_pos_0based": gpos[i],
                    "delta": diff,
                }
            )
    return jumps


def run_offline_audit(repo_root: Path, out_dir: Path) -> dict[str, Any]:
    """Run deterministic offline checks using only bundled repository files."""
    # 1. Load all 167 passing windows from junction-only/all-windows.tsv.gz
    passing_windows: dict[str, dict[str, str]] = {}
    all_win_path = repo_root / "data/shared-rna/splicing/junction-only/all-windows.tsv.gz"
    with gzip.open(all_win_path, "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("primary_window_eligible") == "True":
                passing_windows[row["window_id"]] = row

    # Load selected 5 splice windows
    selected_splice: dict[str, dict[str, str]] = {}
    sel_splice_path = repo_root / "data/shared-rna/splicing/junction-only/selected.tsv"
    with sel_splice_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            selected_splice[row["window_id"]] = row

    # Check genomic_positions_0based across all 167 passing windows
    multi_jump_rows: list[dict[str, Any]] = []
    multi_jump_by_gene: Counter[str] = Counter()
    pw_path = repo_root / "data/shared-rna/splicing/reconstruction/patient-windows.jsonl.gz"
    checked_passing = 0
    with gzip.open(pw_path, "rt", encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            wid = rec.get("window_id")
            if wid not in passing_windows:
                continue
            checked_passing += 1
            jumps = find_genomic_jumps(rec.get("genomic_positions_0based", []))
            if len(jumps) > 1:
                gene = rec["gene"]
                multi_jump_by_gene[gene] += 1
                multi_jump_rows.append(
                    {
                        "window_id": wid,
                        "gene": gene,
                        "selected_in_design3": wid in selected_splice,
                        "event_id": rec["event_id"],
                        "coordinates": rec["coordinates"],
                        "sequence": rec["sequence"],
                        "jump_count": len(jumps),
                        "jumps_json": json.dumps(jumps, separators=(",", ":")),
                    }
                )

    multi_jump_rows.sort(key=lambda r: (not r["selected_in_design3"], r["gene"], r["window_id"]))
    write_tsv(
        out_dir / "splice-multi-jump-audit.tsv",
        multi_jump_rows,
        [
            "window_id",
            "gene",
            "selected_in_design3",
            "event_id",
            "coordinates",
            "sequence",
            "jump_count",
            "jumps_json",
        ],
    )

    # 2. Offline checks for the 5 Design #3 splice windows: motifs, jumps, flowcell optical distances
    event_checks: dict[str, dict[str, str]] = {}
    ec_path = repo_root / "data/shared-rna/splicing/normal-screen/event-checks.tsv"
    with ec_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            event_checks[row["event_id"]] = row

    # Map window_id -> antigen_id in Design #3
    wid_to_ag: dict[str, str] = {}
    with (repo_root / "designs/design-3/selection/selected.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("window_id"):
                wid_to_ag[row["window_id"]] = row["antigen_id"]

    orig_win_path = repo_root / "data/shared-rna/splicing/junction-only/original-rna-windows.jsonl.gz"
    top5_offline: list[dict[str, Any]] = []
    with gzip.open(orig_win_path, "rt", encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            wid = rec["window_id"]
            ev = rec["event_id"]
            ec = event_checks.get(ev, {})
            jumps = find_genomic_jumps(rec.get("genomic_positions_0based", []))
            fnames = rec.get("fragment_names", [])
            parsed = [(fn, parse_illumina_coords(fn)) for fn in fnames]
            close_pairs = []
            for i in range(len(parsed)):
                for j in range(i + 1, len(parsed)):
                    c1, c2 = parsed[i][1], parsed[j][1]
                    if c1 and c2 and c1[0] == c2[0] and c1[1] == c2[1]:
                        dist = math.hypot(c1[2] - c2[2], c1[3] - c2[3])
                        close_pairs.append(
                            {
                                "lane_tile": f"{c1[0]}:{c1[1]}",
                                "distance_px": round(dist, 1),
                                "read_a": parsed[i][0],
                                "read_b": parsed[j][0],
                            }
                        )
            top5_offline.append(
                {
                    "antigen_id": wid_to_ag.get(wid, ""),
                    "gene": rec["gene"],
                    "window_id": wid,
                    "event_id": ev,
                    "coordinates": rec["coordinates"],
                    "sequence": rec["sequence"],
                    "recorded_fragment_count": rec["fragment_count"],
                    "gene_strand_motif": rec.get("motif", ""),
                    "genomic_plus_motif": ec.get("genomic_plus_motif", ""),
                    "motif_agrees_with_gene": ec.get("motif_agrees_with_gene", ""),
                    "native_flags": ",".join(rec.get("native_event_review_flags") or []),
                    "genomic_jump_count": len(jumps),
                    "genomic_jumps_json": json.dumps(jumps, separators=(",", ":")),
                    "same_tile_fragment_pairs_json": json.dumps(close_pairs, separators=(",", ":")),
                    "supplied_gene_tpm": rec.get("supplied_transformed_gene_tpm", ""),
                }
            )
    top5_offline.sort(key=lambda r: r["antigen_id"])
    write_tsv(
        out_dir / "splice-top5-offline-audit.tsv",
        top5_offline,
        [
            "antigen_id",
            "gene",
            "window_id",
            "event_id",
            "coordinates",
            "sequence",
            "recorded_fragment_count",
            "gene_strand_motif",
            "genomic_plus_motif",
            "motif_agrees_with_gene",
            "native_flags",
            "genomic_jump_count",
            "genomic_jumps_json",
            "same_tile_fragment_pairs_json",
            "supplied_gene_tpm",
        ],
    )

    # 3. Liver hepatocyte & antigen-presentation machinery expression check (offline)
    expr = load_expression_table(repo_root)
    marker_groups = [
        ("hepatocyte_liver", ["SERPINA1", "F5", "ALB", "APOB", "FGG", "FGB", "CRP", "TTR", "FGA", "HP"]),
        ("pdac_tumor", ["KLF5", "EPCAM", "MUC1", "ERBB3", "KRT19", "CDH1", "CEACAM5", "ERBB2", "NRG1", "CLDN18", "ERBB4"]),
        ("apm_mhc", ["B2M", "CD74", "HLA-DRA", "HLA-B", "HLA-A", "ERAP1", "HLA-C", "TAPBP", "HLA-DRB1", "PSMB9", "TAP2", "PSMB8", "NLRC5", "TAP1", "PSMB10", "CIITA"]),
        ("cta_design3", ["PRAME", "YBX2", "SPATA31A6", "LRRC36", "TEKT5"]),
    ]
    marker_rows = []
    for grp, genes in marker_groups:
        for g in genes:
            marker_rows.append(
                {
                    "group": grp,
                    "gene": g,
                    "supplied_vendor_tpm": expr.get(g, ""),
                }
            )
    write_tsv(out_dir / "expression-context-audit.tsv", marker_rows, ["group", "gene", "supplied_vendor_tpm"])

    offline_summary = {
        "mode": "offline",
        "passing_splice_windows_total": len(passing_windows),
        "passing_splice_windows_checked": checked_passing,
        "passing_splice_windows_with_extra_indels": len(multi_jump_rows),
        "passing_splice_windows_with_extra_indels_by_gene": dict(sorted(multi_jump_by_gene.items())),
        "design3_splice_motif_disagreements": sum(1 for r in top5_offline if r["motif_agrees_with_gene"] == "False"),
        "design3_splice_extra_indel_genes": [r["gene"] for r in top5_offline if r["genomic_jump_count"] > 1],
        "input_sha256": {
            "all-windows.tsv.gz": sha256_file(all_win_path),
            "patient-windows.jsonl.gz": sha256_file(pw_path),
            "original-rna-windows.jsonl.gz": sha256_file(orig_win_path),
            "event-checks.tsv": sha256_file(ec_path),
            "design3-selected.tsv": sha256_file(repo_root / "designs/design-3/selection/selected.tsv"),
        },
    }
    write_json(out_dir / "offline-summary.json", offline_summary)
    return offline_summary


def fetch_ensembl_json(path: str) -> Any:
    import requests

    url = f"https://rest.ensembl.org{path}"
    sep = "&" if "?" in url else "?"
    r = requests.get(f"{url}{sep}content-type=application/json", timeout=30)
    r.raise_for_status()
    return r.json()


def fetch_ensembl_text(path: str) -> str:
    import requests

    url = f"https://rest.ensembl.org{path}"
    sep = "&" if "?" in url else "?"
    r = requests.get(f"{url}{sep}content-type=text/plain", timeout=30)
    r.raise_for_status()
    return r.text.strip()


def fetch_gtex_top_tissues(symbol: str, gencode_id: str | None = None) -> tuple[str, list[tuple[str, float]]]:
    import requests

    if not gencode_id:
        r = requests.get(
            "https://gtexportal.org/api/v2/reference/gene",
            params={"geneId": symbol, "gencodeVersion": "v39"},
            timeout=30,
        )
        r.raise_for_status()
        data = r.json().get("data", [])
        exact = [d for d in data if d.get("geneSymbol") == symbol] or data
        if not exact:
            return ("", [])
        gencode_id = exact[0]["gencodeId"]

    r2 = requests.get(
        "https://gtexportal.org/api/v2/expression/medianGeneExpression",
        params={"gencodeId": gencode_id, "datasetId": "gtex_v10", "itemsPerPage": 100},
        timeout=30,
    )
    r2.raise_for_status()
    rows = r2.json().get("data", [])
    rows.sort(key=lambda x: -float(x.get("median", 0.0)))
    return (gencode_id, [(x["tissueSiteDetailId"], round(float(x["median"]), 3)) for x in rows])


def load_imgt_hla_nuc(cache_dir: Path) -> tuple[dict[str, str], str]:
    import requests

    cache_path = cache_dir / "hla_nuc.fasta"
    if not cache_path.exists():
        r = requests.get(IMGT_HLA_NUC_URL, timeout=60)
        r.raise_for_status()
        cache_path.write_bytes(r.content)
    digest = sha256_file(cache_path)
    seqs: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    for line in cache_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            parts = line[1:].split()
            cur = parts[1] if len(parts) > 1 else parts[0]
            buf = []
        else:
            buf.append(line.strip().upper())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs, digest


def run_full_audit(repo_root: Path, out_dir: Path, cache_dir: Path) -> dict[str, Any]:
    """Run full online audit (remote BAMs + GRCh38 + IMGT/HLA + GTEx v10)."""
    import pysam
    from Bio.Seq import Seq

    cache_dir.mkdir(parents=True, exist_ok=True)
    offline_summary = run_offline_audit(repo_root, out_dir)
    expr = load_expression_table(repo_root)

    # Keep htslib/pysam remote index cache inside cache_dir
    import os

    prev_cwd = Path.cwd()
    os.chdir(cache_dir)
    try:
        # ------------------------------------------------------------------
        # 1. IMGT/HLA + GRCh38 counterfactual for AG20 (HLA-B)
        # ------------------------------------------------------------------
        hla_seqs, hla_sha = load_imgt_hla_nuc(cache_dir)

        def pick_rep(prefix: str) -> tuple[str, str]:
            matches = sorted(k for k in hla_seqs if k.startswith(prefix + ":") or k == prefix)
            clean = [k for k in matches if not k.endswith("N")] or matches
            best = max(clean, key=lambda k: len(hla_seqs[k]))
            return best, hla_seqs[best]

        c0102_name, c0102_cds = pick_rep("C*01:02")
        c0102_aa = str(Seq(c0102_cds).translate())

        # Load recorded AG20 window
        ag20_rec = None
        orig_windows = []
        with gzip.open(repo_root / "data/shared-rna/splicing/junction-only/original-rna-windows.jsonl.gz", "rt", encoding="utf-8") as f:
            for line in f:
                rec = json.loads(line)
                orig_windows.append(rec)
                if rec["gene"] == "HLA-B":
                    ag20_rec = rec
        assert ag20_rec is not None

        gpos = ag20_rec["genomic_positions_0based"]
        hlab_coords = [p for p in gpos if p > 31350000]
        hlac_coords = [p for p in gpos if p < 31300000]
        hlab_ref = fetch_ensembl_text(f"/sequence/region/human/6:{min(hlab_coords)+1}..{max(hlab_coords)+1}:-1")
        hlac_ref = fetch_ensembl_text(f"/sequence/region/human/6:{min(hlac_coords)+1}..{max(hlac_coords)+1}:-1")
        joined_no_2d_75 = (hlab_ref + hlac_ref)[:75]
        aa_no_2d = str(Seq(joined_no_2d_75).translate())

        # Scan RNA BAM for AG20 85094N with vs without 2D
        hla_85k_with_2d_qnames: set[str] = set()
        hla_85k_no_2d_qnames: set[str] = set()
        hla_85k_with_2d_reads = 0
        hla_85k_no_2d_reads = 0
        with pysam.AlignmentFile(RNA_BAM_URL, "rb") as rna:
            for rd in rna.fetch("chr6", 31271100, 31271200):
                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                    continue
                if rd.cigarstring and "85094N" in rd.cigarstring:
                    if "2D" in rd.cigarstring:
                        hla_85k_with_2d_reads += 1
                        hla_85k_with_2d_qnames.add(rd.query_name)
                    else:
                        hla_85k_no_2d_reads += 1
                        hla_85k_no_2d_qnames.add(rd.query_name)

        # Exact 22-bp 2D-deleted string search in tumor DNA & normal DNA
        del2_fwd = "GAGCAGCGGAGCCTACCTGGAG"
        del2_rev = revcomp(del2_fwd)
        wt_fwd = "GAGCAGCGGAGAGCCTACCTGGAG"
        wt_rev = revcomp(wt_fwd)

        def scan_dna_hla_2d(url: str) -> dict[str, int]:
            seen = set()
            wt_hits = 0
            del2_hits = 0
            tot = 0
            with pysam.AlignmentFile(url, "rb") as bam:
                for chrom, s, e in [("chr6", 31271000, 31271300), ("chr6", 31356100, 31356400)]:
                    for rd in bam.fetch(chrom, s, e):
                        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                            continue
                        k = (rd.query_name, rd.is_read1)
                        if k in seen:
                            continue
                        seen.add(k)
                        seq = rd.query_sequence or ""
                        tot += 1
                        if del2_fwd in seq or del2_rev in seq:
                            del2_hits += 1
                        if wt_fwd in seq or wt_rev in seq:
                            wt_hits += 1
            return {"reads_scanned": tot, "wt_24bp_hits": wt_hits, "del2_22bp_hits": del2_hits}

        ag20_dna_tumor = scan_dna_hla_2d(DNA_BAM_URL)
        ag20_dna_normal = scan_dna_hla_2d(NORMAL_BAM_URL)

        ag20_cf = {
            "antigen_id": "AG20",
            "gene": "HLA-B",
            "window_id": ag20_rec["window_id"],
            "event_id": ag20_rec["event_id"],
            "coordinates": ag20_rec["coordinates"],
            "genomic_jumps": find_genomic_jumps(gpos),
            "recorded_coding_sequence_with_2D": ag20_rec["coding_sequence"],
            "recorded_protein_with_2D": ag20_rec["sequence"],
            "grch38_join_without_2D_75nt": joined_no_2d_75,
            "grch38_translation_without_2D": aa_no_2d,
            "imgt_hla_allele_checked": c0102_name,
            "imgt_hla_nuc_sha256": hla_sha,
            "without_2D_exact_nt_match_in_germline_HLA_C_01_02": joined_no_2d_75 in c0102_cds,
            "without_2D_exact_aa_match_in_germline_HLA_C_01_02": aa_no_2d in c0102_aa,
            "rna_85094N_no_2D_reads": hla_85k_no_2d_reads,
            "rna_85094N_no_2D_fragments": len(hla_85k_no_2d_qnames),
            "rna_85094N_with_2D_reads": hla_85k_with_2d_reads,
            "rna_85094N_with_2D_fragments": len(hla_85k_with_2d_qnames),
            "tumor_dna_exact_22bp_search": ag20_dna_tumor,
            "normal_dna_exact_22bp_search": ag20_dna_normal,
        }
        write_json(out_dir / "hla-b-ag20-counterfactual.json", ag20_cf)

        # ------------------------------------------------------------------
        # 2. Read-level BAM audit of all 5 Design #3 splice targets
        # ------------------------------------------------------------------
        wid_to_ag = {}
        with (repo_root / "designs/design-3/selection/selected.tsv").open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row.get("window_id"):
                    wid_to_ag[row["window_id"]] = row["antigen_id"]

        event_checks = {}
        with (repo_root / "data/shared-rna/splicing/normal-screen/event-checks.tsv").open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                event_checks[row["event_id"]] = row

        splice_rows: list[dict[str, Any]] = []
        with pysam.AlignmentFile(RNA_BAM_URL, "rb") as rna, \
             pysam.AlignmentFile(DNA_BAM_URL, "rb") as dna, \
             pysam.AlignmentFile(NORMAL_BAM_URL, "rb") as norm:
            for rec in orig_windows:
                gene = rec["gene"]
                wid = rec["window_id"]
                ev = rec["event_id"]
                coords = rec["coordinates"]
                chrom = coords.split(":")[0]
                jstart, jend = map(int, coords.split(":")[1].split("(")[0].split("-"))
                fset = set(rec["fragment_names"])

                frag_sigs: dict[str, set[tuple[Any, ...]]] = {}
                frag_dup_flags = 0
                all_junc_qnames: set[str] = set()
                mate_contradicts_recorded = 0
                polyc_recorded = 0
                by_q_all: dict[str, list[Any]] = {}
                q_has_junc: set[str] = set()

                for rd in rna.fetch(chrom, max(0, jstart - 150), jstart + 150):
                    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                        continue
                    by_q_all.setdefault(rd.query_name, []).append(rd)
                    has_j = False
                    pos = rd.reference_start
                    for op, ln in (rd.cigartuples or []):
                        if op == 3:
                            if abs(pos - jstart) <= 5 and abs((pos + ln) - jend) <= 5:
                                has_j = True
                            pos += ln
                        elif op in (0, 2, 7, 8):
                            pos += ln
                    if has_j:
                        all_junc_qnames.add(rd.query_name)
                        q_has_junc.add(rd.query_name)
                    if rd.query_name in fset:
                        if rd.is_duplicate:
                            frag_dup_flags += 1
                        sig = (
                            rd.reference_start,
                            rd.reference_end,
                            rd.cigarstring,
                            rd.next_reference_start,
                            rd.template_length,
                            rd.is_read1,
                            rd.is_reverse,
                        )
                        frag_sigs.setdefault(rd.query_name, set()).add(sig)

                unique_recorded_molecules = len({frozenset(s) for s in frag_sigs.values()})

                all_mate_contradict = 0
                all_polyc = 0
                for qn in q_has_junc:
                    rds = by_q_all.get(qn, [])
                    no_j = [
                        r
                        for r in rds
                        if not any(
                            op == 3 and abs(p - jstart) <= 5 and abs((p + ln) - jend) <= 5
                            for op, ln, p in _iter_cigar_pos(r)
                        )
                    ]
                    contradicts = any(r.reference_start < jend - 1 and r.reference_end > jstart + 1 for r in no_j)
                    has_pc = any("CCCCCCCCCC" in (r.query_sequence or "") for r in rds)
                    if contradicts:
                        all_mate_contradict += 1
                        if qn in fset:
                            mate_contradicts_recorded += 1
                    if has_pc:
                        all_polyc += 1
                        if qn in fset:
                            polyc_recorded += 1

                gap_len = jend - jstart - 1
                if gene == "HLA-B":
                    tdna_tot_val: Any = ag20_dna_tumor["reads_scanned"]
                    tdna_del_val: Any = ag20_dna_tumor["del2_22bp_hits"]
                    ndna_tot_val: Any = ag20_dna_normal["reads_scanned"]
                    ndna_del_val: Any = ag20_dna_normal["del2_22bp_hits"]
                    dna_scope = "exact_22bp_2D_sequence_in_HLA-B+C_exon3"
                elif gap_len <= 1000:
                    tdna_tot, tdna_exact_del = 0, 0
                    ndna_tot, ndna_exact_del = 0, 0
                    for rd in dna.fetch(chrom, jstart - 30, jend + 30):
                        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                            continue
                        tdna_tot += 1
                        if any(op == 2 and abs(p - jstart) <= 5 and abs(ln - gap_len) <= 2 for op, ln, p in _iter_cigar_pos(rd)):
                            tdna_exact_del += 1
                    for rd in norm.fetch(chrom, jstart - 30, jend + 30):
                        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                            continue
                        ndna_tot += 1
                        if any(op == 2 and abs(p - jstart) <= 5 and abs(ln - gap_len) <= 2 for op, ln, p in _iter_cigar_pos(rd)):
                            ndna_exact_del += 1
                    tdna_tot_val, tdna_del_val = tdna_tot, tdna_exact_del
                    ndna_tot_val, ndna_del_val = ndna_tot, ndna_exact_del
                    dna_scope = f"exact_coord_del_{gap_len}bp"
                else:
                    tdna_tot_val, tdna_del_val = "", ""
                    ndna_tot_val, ndna_del_val = "", ""
                    dna_scope = f"not_applicable_intron_{gap_len}bp"

                ec = event_checks.get(ev, {})
                splice_rows.append(
                    {
                        "antigen_id": wid_to_ag.get(wid, ""),
                        "gene": gene,
                        "window_id": wid,
                        "coordinates": coords,
                        "gap_bp": gap_len,
                        "gene_strand_motif": rec.get("motif", ""),
                        "motif_agrees_with_gene": ec.get("motif_agrees_with_gene", ""),
                        "genomic_jumps": len(find_genomic_jumps(rec.get("genomic_positions_0based", []))),
                        "recorded_full_window_fragments": len(fset),
                        "unique_full_window_molecules_after_coord_dedup": unique_recorded_molecules,
                        "bam_duplicate_flags_on_recorded": frag_dup_flags,
                        "all_junction_fragments_in_bam": len(all_junc_qnames),
                        "recorded_mate_contradicts_gap": mate_contradicts_recorded,
                        "all_junc_mate_contradicts_gap": all_mate_contradict,
                        "all_junc_polyC_10plus": all_polyc,
                        "dna_check_scope": dna_scope,
                        "tumor_dna_reads_scanned": tdna_tot_val,
                        "tumor_dna_matching_del": tdna_del_val,
                        "normal_dna_reads_scanned": ndna_tot_val,
                        "normal_dna_matching_del": ndna_del_val,
                    }
                )
        splice_rows.sort(key=lambda r: r["antigen_id"])
        write_tsv(
            out_dir / "splice-top5-read-audit.tsv",
            splice_rows,
            list(splice_rows[0].keys()),
        )

        # ------------------------------------------------------------------
        # 3. CTA gDNA-contamination + GTEx v10 normal-tissue audit
        # ------------------------------------------------------------------
        cta_peps = {
            "PRAME": "SYEDIHGTLHLERLAYLHARLRELL",
            "SPATA31A6": "SLSASQPPEPSLPLEHPSPEPPALF",
            "LRRC36": "GSYAGKIHSIGDAFRNFKNLRSLDL",
            "YBX2": "PNRRKSRRFIPRPPSVAPPPMVAEI",
            "TEKT5": "FTIDDTLQTLKLRLRETQDTLQLLV",
        }
        audit_genes = [
            ("CTA_DESIGN3", "PRAME"),
            ("CTA_DESIGN3", "SPATA31A6"),
            ("CTA_DESIGN3", "LRRC36"),
            ("CTA_DESIGN3", "YBX2"),
            ("CTA_DESIGN3", "TEKT5"),
            ("POS_CTRL", "KLF5"),
            ("POS_CTRL", "CDH1"),
            ("POS_CTRL", "SF1"),
            ("POS_CTRL", "PPIC"),
            ("NEG_CTRL_TESTIS", "PRM1"),
            ("NEG_CTRL_TESTIS", "PRM2"),
            ("NEG_CTRL_TESTIS", "TNP1"),
            ("NEG_CTRL_TESTIS", "DDX4"),
            ("NEG_CTRL_TESTIS", "SYCP1"),
            ("NEG_CTRL_TESTIS", "CTAG1B"),
            ("SPLICE_LIVER_REF", "F5"),
        ]
        cta_rows: list[dict[str, Any]] = []
        with pysam.AlignmentFile(RNA_BAM_URL, "rb") as rna:
            for grp, sym in audit_genes:
                info = fetch_ensembl_json(f"/lookup/symbol/homo_sapiens/{sym}?expand=1")
                chrom = "chr" + str(info["seq_region_name"])
                gstrand = "+" if info["strand"] == 1 else "-"
                txs = info.get("Transcript", [])
                tx = ([t for t in txs if t.get("is_canonical")] or txs)[0]
                exons = sorted((e["start"] - 1, e["end"]) for e in tx.get("Exon", []))
                ex_lens = [b - a for a, b in exons]
                canon_juncs = {(exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1)}

                seen = set()
                ex_sense = 0
                ex_anti = 0
                canon_spliced_reads = 0
                canon_spliced_qnames: set[str] = set()
                boundary_unspliced = 0
                nh1 = 0
                nhgt1 = 0
                for es, ee in exons:
                    for rd in rna.fetch(chrom, es, ee):
                        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                            continue
                        key = (rd.query_name, rd.is_read1, rd.reference_start)
                        if key in seen:
                            continue
                        seen.add(key)
                        nh = rd.get_tag("NH") if rd.has_tag("NH") else 1
                        if nh == 1:
                            nh1 += 1
                        else:
                            nhgt1 += 1
                        ts = "+" if ((rd.is_read1 and rd.is_reverse) or (rd.is_read2 and not rd.is_reverse)) else "-"
                        if ts == gstrand:
                            ex_sense += 1
                        else:
                            ex_anti += 1
                        pos = rd.reference_start
                        has_n = False
                        has_canon = False
                        for op, ln in (rd.cigartuples or []):
                            if op == 3:
                                has_n = True
                                if (pos, pos + ln) in canon_juncs:
                                    has_canon = True
                                pos += ln
                            elif op in (0, 2, 7, 8):
                                pos += ln
                        if has_canon:
                            canon_spliced_reads += 1
                            canon_spliced_qnames.add(rd.query_name)
                        if not has_n and len(exons) > 1:
                            for idx_e, (a, b) in enumerate(exons):
                                if idx_e > 0 and rd.reference_start <= a - 10 and rd.reference_end >= a + 10:
                                    boundary_unspliced += 1
                                    break
                                if idx_e < len(exons) - 1 and rd.reference_start <= b - 10 and rd.reference_end >= b + 10:
                                    boundary_unspliced += 1
                                    break

                tot_ex = ex_sense + ex_anti
                pct_sense = round(100.0 * ex_sense / tot_ex, 1) if tot_ex else 0.0
                binom_p = exact_binomial_two_sided_or_greater(ex_sense, tot_ex, 0.5) if tot_ex <= 1000 else (0.0 if pct_sense > 60 else 1.0)

                # Target 25-aa window coverage for the 5 Design #3 CTAs
                win_sense_nh1 = ""
                win_anti_nh1 = ""
                win_total_sense = ""
                win_total_anti = ""
                win_spliced = ""
                if sym in cta_peps and tx.get("Translation"):
                    pid = tx["Translation"]["id"]
                    pseq = fetch_ensembl_text(f"/sequence/id/{pid}")
                    idx = pseq.find(cta_peps[sym])
                    if idx != -1:
                        mp_json = fetch_ensembl_json(f"/map/translation/{pid}/{idx+1}..{idx+25}")
                        ws, wa, ws1, wa1, wsp = 0, 0, 0, 0, 0
                        wseen = set()
                        for mp in mp_json.get("mappings", []):
                            for rd in rna.fetch(chrom, mp["start"] - 1, mp["end"]):
                                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                                    continue
                                k = (rd.query_name, rd.is_read1, rd.reference_start)
                                if k in wseen:
                                    continue
                                wseen.add(k)
                                nh = rd.get_tag("NH") if rd.has_tag("NH") else 1
                                ts = "+" if ((rd.is_read1 and rd.is_reverse) or (rd.is_read2 and not rd.is_reverse)) else "-"
                                if ts == gstrand:
                                    ws += 1
                                    if nh == 1:
                                        ws1 += 1
                                else:
                                    wa += 1
                                    if nh == 1:
                                        wa1 += 1
                                if rd.cigarstring and "N" in rd.cigarstring:
                                    wsp += 1
                        win_total_sense, win_total_anti = ws, wa
                        win_sense_nh1, win_anti_nh1, win_spliced = ws1, wa1, wsp

                # GTEx v10 top tissues for CTAs and F5
                gtex_id, gtex_top_non_testis, gtex_testis = "", "", ""
                if grp in ("CTA_DESIGN3", "SPLICE_LIVER_REF"):
                    gid, tissues = fetch_gtex_top_tissues(sym)
                    gtex_id = gid
                    t_dict = dict(tissues)
                    gtex_testis = t_dict.get("Testis", "")
                    non_t = [(t, v) for t, v in tissues if t != "Testis"][:6]
                    gtex_top_non_testis = "; ".join(f"{t}={v}" for t, v in non_t)

                cta_rows.append(
                    {
                        "group": grp,
                        "gene": sym,
                        "canonical_transcript": tx["id"],
                        "strand": gstrand,
                        "exon_count": len(exons),
                        "max_exon_bp": max(ex_lens) if ex_lens else 0,
                        "supplied_caris_tpm": expr.get(sym, ""),
                        "exon_sense_reads": ex_sense,
                        "exon_antisense_reads": ex_anti,
                        "pct_sense": pct_sense,
                        "sense_binom_p_gt_0_5": f"{binom_p:.3e}",
                        "canonical_spliced_reads": canon_spliced_reads,
                        "canonical_spliced_unique_fragments": len(canon_spliced_qnames),
                        "unspliced_exon_intron_boundary_reads": boundary_unspliced,
                        "nh1_reads": nh1,
                        "multimap_nh_gt1_reads": nhgt1,
                        "target_window_sense_total": win_total_sense,
                        "target_window_sense_nh1": win_sense_nh1,
                        "target_window_anti_total": win_total_anti,
                        "target_window_anti_nh1": win_anti_nh1,
                        "target_window_spliced": win_spliced,
                        "gtex_v10_gencode_id": gtex_id,
                        "gtex_v10_testis_tpm": gtex_testis,
                        "gtex_v10_top_non_testis_tpm": gtex_top_non_testis,
                    }
                )
        write_tsv(out_dir / "cta-gdna-and-gtex-audit.tsv", cta_rows, list(cta_rows[0].keys()))

        # ------------------------------------------------------------------
        # 4. HLA-I allele-specific LOH check (Normal DNA vs Tumor DNA vs Tumor RNA)
        # ------------------------------------------------------------------
        pairs = [
            ("HLA-A", "A*01:01", "A*33:03", [("chr6", 29940760, 29946384)]),
            ("HLA-B", "B*08:01", "B*15:08", [("chr6", 31268200, 31272600), ("chr6", 31353300, 31357700)]),
            ("HLA-C", "C*01:02", "C*07:02", [("chr6", 31268200, 31272600), ("chr6", 31353300, 31357700)]),
        ]
        klen = 25
        yash_reps = {}
        for _, a1, a2, _ in pairs:
            yash_reps[a1] = pick_rep(a1)
            yash_reps[a2] = pick_rep(a2)
        all_k = {a: {seq[i : i + klen] for i in range(len(seq) - klen + 1)} for a, (_, seq) in yash_reps.items()}
        diag_k = {}
        diag_k_count = {}
        for a in all_k:
            others = set().union(*(all_k[o] for o in all_k if o != a))
            uniq = all_k[a] - others
            diag_k_count[a] = len(uniq)
            diag_k[a] = uniq | {revcomp(x) for x in uniq}

        loh_rows: list[dict[str, Any]] = []
        for sample_label, bam_url in [("NORMAL_WBC_DNA", NORMAL_BAM_URL), ("TUMOR_DNA_JAN2025", DNA_BAM_URL), ("TUMOR_RNA_JAN2025", RNA_BAM_URL)]:
            with pysam.AlignmentFile(bam_url, "rb") as bam:
                for locus, a1, a2, regions in pairs:
                    c1_frags, c2_frags, both_frags = set(), set(), set()
                    seen_r = set()
                    for rc, rs, re_ in regions:
                        for rd in bam.fetch(rc, rs, re_):
                            if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
                                continue
                            rk = (rd.query_name, rd.is_read1)
                            if rk in seen_r:
                                continue
                            seen_r.add(rk)
                            seq = rd.query_sequence
                            if not seq or len(seq) < klen:
                                continue
                            h1 = any(seq[i : i + klen] in diag_k[a1] for i in range(0, len(seq) - klen + 1, 3))
                            h2 = any(seq[i : i + klen] in diag_k[a2] for i in range(0, len(seq) - klen + 1, 3))
                            if h1 and not h2:
                                c1_frags.add(rd.query_name)
                            elif h2 and not h1:
                                c2_frags.add(rd.query_name)
                            elif h1 and h2:
                                both_frags.add(rd.query_name)
                    n1 = len(c1_frags - c2_frags)
                    n2 = len(c2_frags - c1_frags)
                    frac1 = round(n1 / (n1 + n2), 4) if (n1 + n2) else 0.0
                    loh_rows.append(
                        {
                            "sample": sample_label,
                            "locus": locus,
                            "allele_1": a1,
                            "allele_1_rep": yash_reps[a1][0],
                            "allele_1_diag_25mers": diag_k_count[a1],
                            "allele_1_fragments": n1,
                            "allele_2": a2,
                            "allele_2_rep": yash_reps[a2][0],
                            "allele_2_diag_25mers": diag_k_count[a2],
                            "allele_2_fragments": n2,
                            "allele_1_fraction": frac1,
                            "ratio_a1_over_a2": round(n1 / max(1, n2), 3),
                            "ambiguous_fragments": len(both_frags),
                        }
                    )
        write_tsv(out_dir / "hla-loh-audit.tsv", loh_rows, list(loh_rows[0].keys()))

        # ------------------------------------------------------------------
        # 5. Strand + coordinate-dedup audit of all 13 paired-DNA/RNA mutations
        # ------------------------------------------------------------------
        sel_rows = list(csv.DictReader((repo_root / "designs/design-3/selection/selected.tsv").open("r", encoding="utf-8"), delimiter="\t"))
        mut_rows = [r for r in sel_rows if r["source"] == "MUTATION" and r.get("source_subtype") != "GUARDANT_REFERENCE_DERIVED"]
        mut_audit: list[dict[str, Any]] = []
        with pysam.AlignmentFile(RNA_BAM_URL, "rb") as rna:
            for m in mut_rows:
                gene = m["gene"]
                tid = m["DNA_annotation_transcript_id"]
                tx_info = fetch_ensembl_json(f"/lookup/id/{tid}")
                gstrand = "+" if tx_info["strand"] == 1 else "-"
                chrom, pos1, ref, alt = json.loads(m["normalized_allele"])
                pos0 = int(pos1) - 1

                alt_frags: dict[str, list[tuple[str, tuple[int, int]]]] = {}
                ref_frags: set[str] = set()
                for rd in rna.fetch(chrom, pos0, pos0 + 1):
                    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                        continue
                    is_alt = False
                    is_ref = False
                    if len(ref) == 1 and len(alt) == 1:
                        for qp, rp in rd.get_aligned_pairs(matches_only=True):
                            if rp == pos0:
                                b = rd.query_sequence[qp].upper()
                                if b == alt:
                                    is_alt = True
                                elif b == ref:
                                    is_ref = True
                                break
                    else:
                        cur_r = rd.reference_start
                        for op, ln in (rd.cigartuples or []):
                            if op == 1 and abs(cur_r - (pos0 + 1)) <= 3 and ln == len(alt) - len(ref):
                                is_alt = True
                            if op in (0, 2, 3, 7, 8):
                                cur_r += ln
                        if not is_alt and rd.reference_start <= pos0 < rd.reference_end:
                            is_ref = True
                    if is_alt:
                        ts = "+" if ((rd.is_read1 and rd.is_reverse) or (rd.is_read2 and not rd.is_reverse)) else "-"
                        sig = (min(rd.reference_start, rd.next_reference_start), abs(rd.template_length))
                        alt_frags.setdefault(rd.query_name, []).append((ts, sig))
                    elif is_ref:
                        ref_frags.add(rd.query_name)

                sense_frags = 0
                anti_frags = 0
                unique_coords = set()
                unique_sense_coords = set()
                for qn, recs in alt_frags.items():
                    strands = {x[0] for x in recs}
                    s = next(iter(strands)) if len(strands) == 1 else "MIX"
                    coord_sig = recs[0][1]
                    unique_coords.add(coord_sig)
                    if s == gstrand:
                        sense_frags += 1
                        unique_sense_coords.add(coord_sig)
                    elif s in ("+", "-"):
                        anti_frags += 1

                mut_audit.append(
                    {
                        "antigen_id": m["antigen_id"],
                        "gene": gene,
                        "protein_change": m["protein_change"],
                        "transcript_id": tid,
                        "gene_strand": gstrand,
                        "allele": f"{chrom}:{pos1}:{ref}>{alt}",
                        "alt_rna_fragments": len(alt_frags),
                        "alt_rna_unique_coord_molecules": len(unique_coords),
                        "alt_coding_strand_fragments": sense_frags,
                        "alt_coding_strand_unique_molecules": len(unique_sense_coords),
                        "alt_opposite_strand_fragments": anti_frags,
                        "ref_rna_fragments": len(ref_frags),
                    }
                )
        write_tsv(out_dir / "paired-mutation-rna-audit.tsv", mut_audit, list(mut_audit[0].keys()))

        full_summary = {
            "mode": "full",
            "offline": offline_summary,
            "ag20_hla_b_counterfactual": ag20_cf,
            "imgt_hla_nuc_sha256": hla_sha,
            "bam_urls": {
                "tumor_rna": RNA_BAM_URL,
                "tumor_dna": DNA_BAM_URL,
                "normal_wbc_dna": NORMAL_BAM_URL,
            },
        }
        write_json(out_dir / "summary.json", full_summary)

        # Write SHA-256 manifest of all output artifacts
        manifest_files = {}
        for p in sorted(out_dir.iterdir()):
            if p.is_file() and p.name != "manifest.json":
                manifest_files[p.name] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
        write_json(out_dir / "manifest.json", {"status": "COMPLETED", "files": manifest_files})
        return full_summary
    finally:
        os.chdir(prev_cwd)


def _iter_cigar_pos(rd: Any):
    pos = rd.reference_start
    for op, ln in (rd.cigartuples or []):
        yield op, ln, pos
        if op in (0, 2, 3, 7, 8):
            pos += ln


def verify_recorded(repo_root: Path, recorded_dir: Path) -> None:
    manifest_path = recorded_dir / "manifest.json"
    if not manifest_path.exists():
        raise SystemExit(f"Missing manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for name, meta in manifest["files"].items():
        p = recorded_dir / name
        if not p.exists():
            raise SystemExit(f"Missing recorded artifact: {p}")
        if p.stat().st_size != meta["bytes"] or sha256_file(p) != meta["sha256"]:
            raise SystemExit(f"Checksum/size mismatch for recorded artifact: {p}")

    # Replay offline checks into a temp dir and verify byte-exact match
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        run_offline_audit(repo_root, tdir)
        for name in [
            "splice-multi-jump-audit.tsv",
            "splice-top5-offline-audit.tsv",
            "expression-context-audit.tsv",
            "offline-summary.json",
        ]:
            if (tdir / name).read_bytes() != (recorded_dir / name).read_bytes():
                raise SystemExit(f"Offline replay mismatch for {name}")
    print(json.dumps({"status": "VERIFIED", "checked_files": len(manifest["files"]), "offline_replay_exact": True}, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--offline", action="store_true", help="Run stdlib-only offline checks on bundled repo files")
    mode.add_argument("--full", action="store_true", help="Run full audit including remote BAM/Ensembl/IMGT-HLA/GTEx checks")
    mode.add_argument("--verify", action="store_true", help="Verify recorded results/ checksums and replay offline checks")
    parser.add_argument("--output", type=Path, default=DEFAULT_RESULTS_DIR, help="Output directory")
    parser.add_argument("--cache", type=Path, default=REPO_ROOT / "work/design-3-read-audit-cache", help="Cache dir for remote BAM indexes and IMGT/HLA FASTA")
    args = parser.parse_args()

    if args.verify:
        verify_recorded(REPO_ROOT, args.output)
        return
    if args.offline:
        summary = run_offline_audit(REPO_ROOT, args.output)
        print(json.dumps(summary, indent=2))
        return
    if args.full:
        summary = run_full_audit(REPO_ROOT, args.output, args.cache)
        print(json.dumps({"status": "FULL_AUDIT_COMPLETE", "output": str(args.output), "ag20_without_2D_in_C0102": summary["ag20_hla_b_counterfactual"]["without_2D_exact_aa_match_in_germline_HLA_C_01_02"]}, indent=2))


if __name__ == "__main__":
    main()
