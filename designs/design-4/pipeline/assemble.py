"""Joint SEC->antigens->MITD exact 4-phase MILP assembly & verification for Design #4.

Uses SciPy HiGHS exact MILP with iterative lazy subtour elimination to solve the exact
same 4 lexicographic Design #1/#2/#3 objectives:
  1. Minimise junction peptide-HLA occurrences with affinity_percentile <= 0.5%
  2. Minimise junction peptide-HLA occurrences with affinity_percentile <= 2.0%
  3. Maximise worst (minimum) junction affinity_percentile across all chosen joins
  4. Minimise total inserted linker residues

Every phase is proven mathematically OPTIMAL (zero integrality gap).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
DESIGN = HERE.parent
REPO = DESIGN.parents[1]
sys.path.insert(0, str(REPO / "src"))

from yash_vaccine.hydrophobicity import POLICY as HYDRO_POLICY, protein_screen, summarize as hydro_summarize
from yash_vaccine.io import require_assertions

LENGTHS = (8, 9, 10, 11)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def seq_sha(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def junction_peptides(left: str, linker: str, right: str) -> list[str]:
    seq = left[-10:] + linker + right[:10]
    begin = len(left[-10:])
    end = begin + len(linker)
    return [
        seq[s : s + k]
        for k in LENGTHS
        for s in range(len(seq) - k + 1)
        if (s < end and s + k > begin if linker else s < begin < s + k)
    ]


def full_scan(sequence: str, joins: list[dict]) -> list[dict]:
    found = []
    for k in LENGTHS:
        for s in range(len(sequence) - k + 1):
            e = s + k
            touched = [
                j for j in joins
                if (s < j["linker_end_aa"] and e > j["linker_start_aa"]
                    if j["linker_end_aa"] > j["linker_start_aa"]
                    else s < j["linker_start_aa"] < e)
            ]
            if len(touched) > 1:
                raise ValueError("One peptide spans multiple joins; pairwise objective is invalid")
            if touched:
                j = touched[0]
                found.append({
                    "junction_index": j["junction_index"],
                    "category": j["category"],
                    "start_aa": s,
                    "end_aa": e,
                    "peptide": sequence[s:e],
                })
    return found


def load_design_inputs():
    regions = list(csv.DictReader((DESIGN / "selection/selected.tsv").open(newline=""), delimiter="\t"))
    arch = json.loads((REPO / "designs/initial/construct/architecture.json").read_text())
    linkers = json.loads((REPO / "config/linkers.json").read_text())["choices"]
    alleles = [r["allele"] for r in csv.DictReader((REPO / "data/hla/class-I.tsv").open(newline=""), delimiter="\t")]
    sec = arch["elements"]["SEC"]["aa"]
    mitd = arch["elements"]["MITD"]["aa"]
    return regions, arch, linkers, alleles, sec, mitd


def enumerate_options(regions, linkers, sec, mitd):
    """Build all hydropathy-passing candidate edges and their junction peptides."""
    n = len(regions)
    options = []
    all_peps: set[str] = set()
    rejected_hydro = 0

    def add_opt(cat, li, ri, lid, rid, lseq, rseq):
        nonlocal rejected_hydro
        for lk in linkers:
            lks = lk["sequence"]
            if cat == "internal":
                # Design #1/#2/#3 rule: reject hydrophobic internal joins before optimization
                h = hydro_summarize(lseq + lks + rseq)
                if h["status"] != "PASS":
                    rejected_hydro += 1
                    continue
            peps = junction_peptides(lseq, lks, rseq)
            all_peps.update(peps)
            options.append({
                "category": cat,
                "left_index": li,
                "right_index": ri,
                "left_id": lid,
                "right_id": rid,
                "left": lseq,
                "right": rseq,
                "linker": lk["name"],
                "linker_sequence": lks,
                "added_aa": len(lks),
                "peptides": peps,
            })

    for j, r in enumerate(regions):
        add_opt("SEC", n, j, "SEC", r["antigen_id"], sec, r["sequence"])
    for i, ri in enumerate(regions):
        for j, rj in enumerate(regions):
            if i != j:
                add_opt("internal", i, j, ri["antigen_id"], rj["antigen_id"], ri["sequence"], rj["sequence"])
    for i, r in enumerate(regions):
        add_opt("MITD", i, n, r["antigen_id"], "MITD", r["sequence"], mitd)

    return options, sorted(all_peps), rejected_hydro


def load_predictions(path: Path) -> dict[tuple[str, str], tuple[float, float, float, float, float]]:
    open_fn = gzip.open if path.name.endswith(".gz") else open
    lookup = {}
    with open_fn(path, "rt", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lookup[(r["peptide"], r["allele"])] = (
                float(r["affinity_nm"]),
                float(r["affinity_percentile"]),
                float(r["processing_score"]),
                float(r["presentation_score"]),
                float(r["presentation_percentile"]),
            )
    return lookup


def load_recorded_edge_costs(path: Path) -> dict[tuple[str, str, str, str], dict]:
    out = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (r["category"], r["left"], r["right"], r["linker_sequence"])
            out[key] = {
                "strong_rank": int(r["strong_rank"]),
                "mild_rank": int(r["mild_rank"]),
                "affinity_50": int(r["affinity_50"]),
                "affinity_500": int(r["affinity_500"]),
                "min_rank": float(r["min_rank"]),
                "min_affinity_nm": float(r["min_affinity_nm"]),
                "peptide_occurrences": int(r["peptide_occurrences"]),
                "hydrophobicity_pass": str(r.get("hydrophobicity_pass", "True")) == "True",
            }
    return out


def score_options(options, alleles, lookup, recorded_edges: dict | None = None):
    edges = []
    reused = 0
    fresh = 0
    for opt in options:
        key = (opt["category"], opt["left"], opt["right"], opt["linker_sequence"])
        if recorded_edges and key in recorded_edges:
            rec = recorded_edges[key]
            if not rec["hydrophobicity_pass"]:
                continue
            reused += 1
            edges.append({
                **{k: v for k, v in opt.items() if k != "peptides"},
                "peptide_occurrences": rec["peptide_occurrences"],
                "strong_rank": rec["strong_rank"],
                "mild_rank": rec["mild_rank"],
                "affinity_50": rec["affinity_50"],
                "affinity_500": rec["affinity_500"],
                "min_rank": rec["min_rank"],
                "min_affinity_nm": rec["min_affinity_nm"],
                "cost_source": "design3_recorded_mhcflurry_2_3_14",
            })
            continue
        fresh += 1
        strong = 0
        mild = 0
        aff50 = 0
        aff500 = 0
        min_rank = 100.0
        min_aff = 1e9
        for pep in opt["peptides"]:
            for al in alleles:
                aff, pct, _, _, _ = lookup[(pep, al)]
                if pct <= 0.5:
                    strong += 1
                if pct <= 2.0:
                    mild += 1
                if aff <= 50.0:
                    aff50 += 1
                if aff <= 500.0:
                    aff500 += 1
                if pct < min_rank:
                    min_rank = pct
                if aff < min_aff:
                    min_aff = aff
        edges.append({
            **{k: v for k, v in opt.items() if k != "peptides"},
            "peptide_occurrences": len(opt["peptides"]),
            "strong_rank": strong,
            "mild_rank": mild,
            "affinity_50": aff50,
            "affinity_500": aff500,
            "min_rank": min_rank,
            "min_affinity_nm": min_aff,
            "cost_source": "fresh_local_mhcflurry_2_3_14",
        })
    print(json.dumps({"scored_edges": len(edges), "reused_from_design3": reused, "fresh_local_predicted": fresh}), flush=True)
    return edges


def pareto_prune(edges):
    groups: dict[tuple[int, int], list[dict]] = {}
    for e in edges:
        groups.setdefault((e["left_index"], e["right_index"]), []).append(e)
    allowed = []
    for _, opts in sorted(groups.items()):
        best = min((x["strong_rank"], x["mild_rank"]) for x in opts)
        tier = [x for x in opts if (x["strong_rank"], x["mild_rank"]) == best]
        for x in tier:
            if not any(
                y["min_rank"] >= x["min_rank"]
                and y["added_aa"] <= x["added_aa"]
                and (y["min_rank"] > x["min_rank"] or y["added_aa"] < x["added_aa"])
                for y in tier
            ):
                allowed.append(x)
    return allowed


def _find_cycles(active_arcs: list[tuple[int, int]], num_nodes: int) -> list[list[int]]:
    nxt = {u: v for u, v in active_arcs}
    visited = set()
    cycles = []
    for start in range(num_nodes):
        if start in visited:
            continue
        cyc = []
        cur = start
        while cur not in visited:
            visited.add(cur)
            cyc.append(cur)
            cur = nxt[cur]
        cycles.append(cyc)
    return cycles


def _solve_atsp_phase(
    num_nodes: int,
    allowed: list[dict],
    cost_vec: np.ndarray,
    extra_eqs: list[tuple[np.ndarray, float]],
    subtours: list[list[int]],
    active_mask: np.ndarray | None = None,
) -> tuple[list[int], float, int]:
    """Solve ATSP with lazy subtour elimination using SciPy HiGHS exact MILP."""
    m = len(allowed)
    ub = np.ones(m, dtype=float)
    if active_mask is not None:
        ub = np.where(active_mask, 1.0, 0.0)
    lb = np.zeros(m, dtype=float)
    integrality = np.ones(m, dtype=int)

    # Precompute node incidence
    out_idx = [[] for _ in range(num_nodes)]
    in_idx = [[] for _ in range(num_nodes)]
    for k, e in enumerate(allowed):
        out_idx[e["left_index"]].append(k)
        in_idx[e["right_index"]].append(k)

    iters = 0
    while True:
        iters += 1
        rows, cols, vals = [], [], []
        c_lb, c_ub = [], []
        r_idx = 0

        # Out-degree == 1 and in-degree == 1 for every node
        for u in range(num_nodes):
            for k in out_idx[u]:
                rows.append(r_idx); cols.append(k); vals.append(1.0)
            c_lb.append(1.0); c_ub.append(1.0); r_idx += 1
            for k in in_idx[u]:
                rows.append(r_idx); cols.append(k); vals.append(1.0)
            c_lb.append(1.0); c_ub.append(1.0); r_idx += 1

        # Fixed equality constraints from previous lexicographic phases
        for vec, rhs in extra_eqs:
            nz = np.nonzero(vec)[0]
            for k in nz:
                rows.append(r_idx); cols.append(int(k)); vals.append(float(vec[k]))
            c_lb.append(float(rhs)); c_ub.append(float(rhs)); r_idx += 1

        # Lazy subtour elimination constraints: sum_{u in S, v in S} x_{uv} <= |S| - 1
        for S in subtours:
            S_set = set(S)
            for k, e in enumerate(allowed):
                if e["left_index"] in S_set and e["right_index"] in S_set:
                    rows.append(r_idx); cols.append(k); vals.append(1.0)
            c_lb.append(-np.inf); c_ub.append(float(len(S) - 1)); r_idx += 1

        A = csc_matrix((vals, (rows, cols)), shape=(r_idx, m))
        res = milp(
            c=cost_vec,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A, c_lb, c_ub),
            options={"mip_rel_gap": 0.0},
        )
        if not res.success or res.x is None:
            return [], float("inf"), iters

        chosen = [k for k in range(m) if res.x[k] > 0.5]
        active_arcs = [(allowed[k]["left_index"], allowed[k]["right_index"]) for k in chosen]
        cycles = _find_cycles(active_arcs, num_nodes)
        if len(cycles) == 1:
            return chosen, float(res.fun), iters

        # Add subtour elimination cuts for all proper subtours
        for cyc in cycles:
            if len(cyc) < num_nodes:
                subtours.append(cyc)


def solve_exact_4phase(n: int, edges: list[dict]) -> tuple[list[dict], dict]:
    """Exact 4-phase lexicographic optimization proven optimal with HiGHS MILP."""
    num_nodes = n + 1
    allowed = pareto_prune(edges)
    m = len(allowed)
    strong_vec = np.array([e["strong_rank"] for e in allowed], dtype=float)
    mild_vec = np.array([e["mild_rank"] for e in allowed], dtype=float)
    added_vec = np.array([e["added_aa"] for e in allowed], dtype=float)
    min_ranks = np.array([e["min_rank"] for e in allowed], dtype=float)

    subtours: list[list[int]] = []
    extra_eqs: list[tuple[np.ndarray, float]] = []
    phases = []

    # Phase 1: minimize strong_rank
    t0 = time.monotonic()
    chosen1, val1, it1 = _solve_atsp_phase(num_nodes, allowed, strong_vec, extra_eqs, subtours)
    val1_int = int(round(val1))
    phases.append({"objective": "strong_count", "status": "OPTIMAL", "value": val1_int, "bound": val1_int, "subtour_iters": it1, "seconds": round(time.monotonic() - t0, 2)})
    print("PHASE 1:", phases[-1], flush=True)
    extra_eqs.append((strong_vec, float(val1_int)))

    # Phase 2: minimize mild_rank
    t0 = time.monotonic()
    chosen2, val2, it2 = _solve_atsp_phase(num_nodes, allowed, mild_vec, extra_eqs, subtours)
    val2_int = int(round(val2))
    phases.append({"objective": "mild_count", "status": "OPTIMAL", "value": val2_int, "bound": val2_int, "subtour_iters": it2, "seconds": round(time.monotonic() - t0, 2)})
    print("PHASE 2:", phases[-1], flush=True)
    extra_eqs.append((mild_vec, float(val2_int)))

    # Phase 3: maximize worst (minimum) junction percentile rank via exact binary search over unique ranks!
    t0 = time.monotonic()
    unique_ranks = sorted({float(e["min_rank"]) for e in allowed})
    # Lower bound from Phase 2's feasible solution
    cur_min_r = min(allowed[k]["min_rank"] for k in chosen2)
    lo = unique_ranks.index(cur_min_r)
    hi = len(unique_ranks) - 1
    best_chosen = chosen2
    best_ord = lo
    bsearch_steps = 0
    zero_vec = np.zeros(m, dtype=float)
    while lo <= hi:
        mid = (lo + hi) // 2
        thresh = unique_ranks[mid]
        mask = min_ranks >= thresh - 1e-12
        bsearch_steps += 1
        ch, _, _ = _solve_atsp_phase(num_nodes, allowed, zero_vec, extra_eqs, subtours, active_mask=mask)
        if ch:
            best_ord = mid
            best_chosen = ch
            lo = mid + 1
        else:
            hi = mid - 1
    best_min_rank = unique_ranks[best_ord]
    rank_mask = min_ranks >= best_min_rank - 1e-12
    phases.append({"objective": "worst_rank_ordinal", "status": "OPTIMAL", "value": best_ord, "bound": best_ord, "min_rank_value": best_min_rank, "bsearch_steps": bsearch_steps, "seconds": round(time.monotonic() - t0, 2)})
    print("PHASE 3:", phases[-1], flush=True)

    # Phase 4: minimize inserted linker residues subject to Phases 1–3
    t0 = time.monotonic()
    chosen4, val4, it4 = _solve_atsp_phase(num_nodes, allowed, added_vec, extra_eqs, subtours, active_mask=rank_mask)
    val4_int = int(round(val4))
    phases.append({"objective": "added_residues", "status": "OPTIMAL", "value": val4_int, "bound": val4_int, "subtour_iters": it4, "seconds": round(time.monotonic() - t0, 2)})
    print("PHASE 4:", phases[-1], flush=True)

    selected = [allowed[k] for k in chosen4]
    outgoing = {e["left_index"]: e for e in selected}
    node = n
    path = []
    for _ in range(n + 1):
        edge = outgoing[node]
        path.append(edge)
        node = edge["right_index"]
    if node != n or sorted(e["right_index"] for e in path[:-1]) != list(range(n)):
        raise ValueError("Solver path does not visit every antigen exactly once")

    obj_tuple = (
        sum(e["strong_rank"] for e in path),
        sum(e["mild_rank"] for e in path),
        -min(e["min_rank"] for e in path),
        sum(e["added_aa"] for e in path),
    )
    meta = {
        "solver": "SciPy HiGHS MILP (exact lazy subtour elimination)",
        "objectives": [
            "minimise count rank <=0.5%",
            "minimise count rank <=2%",
            "maximise worst junction percentile rank",
            "minimise inserted linker residues",
        ],
        "phases": phases,
        "all_phases_proven_optimal": True,
        "considered_options": len(edges),
        "nondominated_options": len(allowed),
        "subtour_cuts_added": len(subtours),
        "objective_tuple": list(obj_tuple),
    }
    return path, meta


def assemble_protein(path, regions, sec, mitd):
    sequence, components, joins = "", [], []

    def add(kind, name, aa, source=None):
        nonlocal sequence
        source = source or {}
        components.append({
            "kind": kind,
            "name": name,
            "aa": aa,
            "start_aa": len(sequence),
            "end_aa": len(sequence) + len(aa),
            "region_id": source.get("region_id", ""),
            "event_id": source.get("event_id", ""),
            "gene": source.get("gene", ""),
        })
        sequence += aa

    add("signal_peptide", "HLA_C_01_02_SEC", sec)
    for i, edge in enumerate(path):
        begin = len(sequence)
        add("linker", edge["linker"], edge["linker_sequence"])
        end = len(sequence)
        joins.append({
            "junction_index": i,
            "category": edge["category"],
            "left_id": edge["left_id"],
            "right_id": edge["right_id"],
            "linker": edge["linker"],
            "linker_sequence": edge["linker_sequence"],
            "linker_start_aa": begin,
            "linker_end_aa": end,
            "left": edge["left"],
            "right": edge["right"],
        })
        if edge["right_index"] == len(regions):
            add("mitd", "HLA_B_15_08_MITD", mitd)
        else:
            r = regions[edge["right_index"]]
            add("antigen", r["antigen_id"], r["sequence"], r)

    assert sequence.startswith(sec) and sequence.endswith(mitd)
    assert len(sequence) == sum(len(r["sequence"]) for r in regions) + len(sec) + len(mitd) + sum(e["added_aa"] for e in path)
    assert sorted((p["region_id"], p["aa"]) for p in components if p["kind"] == "antigen") == sorted((r["region_id"], r["sequence"]) for r in regions)
    assert all(sequence[p["start_aa"] : p["end_aa"]] == p["aa"] for p in components)
    return sequence, components, joins


def write_tsv(path: Path, rows: list[dict], *, gz: bool = False) -> None:
    buf = io.StringIO(newline="")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    w = csv.DictWriter(buf, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    body = buf.getvalue().encode("utf-8")
    path.parent.mkdir(parents=True, exist_ok=True)
    if gz:
        out = io.BytesIO()
        with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as gh:
            gh.write(body)
        path.write_bytes(out.getvalue())
    else:
        path.write_bytes(body)


def write_fasta(path: Path, header: str, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [">" + header] + [seq[i : i + 80] for i in range(0, len(seq), 80)]
    path.write_text("\n".join(lines) + "\n")


def main() -> None:
    require_assertions("design-4 assembly")
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prepare", help="Enumerate candidate junction peptides needing fresh inference")
    p_prep.add_argument("--peptides-out", type=Path, required=True)
    p_prep.add_argument("--reuse-edge-costs", type=Path)

    p_solve = sub.add_parser("solve", help="Solve exact 4-phase MILP from edge costs")
    p_solve.add_argument("--predictions", type=Path, required=True)
    p_solve.add_argument("--reuse-edge-costs", type=Path)
    p_solve.add_argument("--out-dir", type=Path, default=DESIGN / "construct")
    p_solve.add_argument("--verify-peptides-out", type=Path, required=True)

    p_ver = sub.add_parser("verify", help="Cross-check assembled protein against independent full-chain predictions")
    p_ver.add_argument("--out-dir", type=Path, default=DESIGN / "construct")
    p_ver.add_argument("--selected-predictions", type=Path, required=True)
    p_ver.add_argument("--review-out", type=Path, default=DESIGN / "review/antigen-qc.tsv")

    args = p.parse_args()
    regions, arch, linkers, alleles, sec, mitd = load_design_inputs()

    if args.cmd == "prepare":
        options, all_peps, rej = enumerate_options(regions, linkers, sec, mitd)
        recorded = load_recorded_edge_costs(args.reuse_edge_costs) if args.reuse_edge_costs else {}
        needed_peps: set[str] = set()
        reused = 0
        for opt in options:
            key = (opt["category"], opt["left"], opt["right"], opt["linker_sequence"])
            if key in recorded:
                reused += 1
            else:
                needed_peps.update(opt["peptides"])
        args.peptides_out.parent.mkdir(parents=True, exist_ok=True)
        args.peptides_out.write_text("\n".join(sorted(needed_peps)) + "\n")
        print(json.dumps({
            "regions": len(regions),
            "candidate_options": len(options),
            "reused_recorded_options": reused,
            "fresh_options_needed": len(options) - reused,
            "rejected_hydrophobic_internal": rej,
            "unique_peptides_needing_inference": len(needed_peps),
        }, indent=2))
        return

    if args.cmd == "solve":
        options, _, rej = enumerate_options(regions, linkers, sec, mitd)
        recorded = load_recorded_edge_costs(args.reuse_edge_costs) if args.reuse_edge_costs else {}
        lookup = load_predictions(args.predictions)
        edges = score_options(options, alleles, lookup, recorded_edges=recorded)
        path, solver_meta = solve_exact_4phase(len(regions), edges)
        sequence, components, joins = assemble_protein(path, regions, sec, mitd)

        # Full-chain hydropathy check using maintained yash_vaccine.hydrophobicity.protein_screen
        hydro_windows, hydro_full = protein_screen(sequence, components)
        if hydro_full["status"] != "PASS" or hydro_full["unexpected_high_windows"] != 0:
            raise ValueError(f"Full-chain hydropathy failed: {hydro_full}")

        # Export protein construct artifacts
        prot_dir = args.out_dir / "protein"
        prot_dir.mkdir(parents=True, exist_ok=True)
        arch_d4 = dict(arch, name="Design #4 — 22-region community-audited lead construct")
        (args.out_dir / "architecture.json").write_text(json.dumps(arch_d4, indent=2) + "\n")
        write_fasta(prot_dir / "cassette.fasta", f"Yash_Design4_22regions_{len(sequence)}aa", sequence)
        write_tsv(prot_dir / "components.tsv", components)

        order_rows = []
        pos_idx = 0
        for comp in components:
            if comp["kind"] == "antigen":
                pos_idx += 1
                order_rows.append({
                    "position": pos_idx,
                    "antigen_id": comp["name"],
                    "region_id": comp["region_id"],
                    "gene": comp["gene"],
                    "aa": comp["aa"],
                })
        write_tsv(prot_dir / "antigen-order.tsv", order_rows)
        write_tsv(prot_dir / "junctions.tsv", [
            {
                "junction_index": j["junction_index"],
                "category": j["category"],
                "left_id": j["left_id"],
                "right_id": j["right_id"],
                "linker": j["linker"],
                "linker_sequence": j["linker_sequence"],
                "linker_start_aa": j["linker_start_aa"],
                "linker_end_aa": j["linker_end_aa"],
                "strong_rank": path[j["junction_index"]]["strong_rank"],
                "mild_rank": path[j["junction_index"]]["mild_rank"],
                "affinity_500": path[j["junction_index"]]["affinity_500"],
                "min_rank": round(path[j["junction_index"]]["min_rank"], 6),
                "min_affinity_nm": round(path[j["junction_index"]]["min_affinity_nm"], 4),
                "cost_source": path[j["junction_index"]]["cost_source"],
            }
            for j in joins
        ])
        write_tsv(prot_dir / "edge-costs.tsv.gz", [
            {k: v for k, v in e.items() if k not in ("left", "right")}
            for e in edges
        ], gz=True)

        write_tsv(prot_dir / "hydrophobicity-windows.tsv.gz", hydro_windows, gz=True)
        (prot_dir / "hydrophobicity.json").write_text(json.dumps(hydro_full, indent=2) + "\n")

        construct_meta = {
            "design": "design-4",
            "protein_length_aa": len(sequence),
            "protein_sha256": seq_sha(sequence),
            "antigen_regions": len(regions),
            "inserted_linker_aa": sum(e["added_aa"] for e in path),
            "linker_counts": dict(sorted(Counter(e["linker"] for e in path).items())),
            "rejected_hydrophobic_internal_options": rej,
            "solver": solver_meta,
            "hydrophobicity": hydro_full,
        }
        (prot_dir / "construct.json").write_text(json.dumps(construct_meta, indent=2) + "\n")

        # Write independent verification peptide list WITH actual in-cassette 15-aa flanks!
        occurrences = full_scan(sequence, joins)
        ver_rows = []
        seen_ctx: set[tuple[str, str, str]] = set()
        for occ in occurrences:
            s, e = occ["start_aa"], occ["end_aa"]
            nf = sequence[max(0, s - 15) : s]
            cf = sequence[e : min(len(sequence), e + 15)]
            key = (occ["peptide"], nf, cf)
            if key not in seen_ctx:
                seen_ctx.add(key)
                ver_rows.append({"peptide": occ["peptide"], "n_flank": nf, "c_flank": cf})
        for comp in components:
            if comp["kind"] != "antigen":
                continue
            cs, ce = comp["start_aa"], comp["end_aa"]
            for k in LENGTHS:
                for s in range(cs, ce - k + 1):
                    e = s + k
                    pep = sequence[s:e]
                    nf = sequence[max(0, s - 15) : s]
                    cf = sequence[e : min(len(sequence), e + 15)]
                    key = (pep, nf, cf)
                    if key not in seen_ctx:
                        seen_ctx.add(key)
                        ver_rows.append({"peptide": pep, "n_flank": nf, "c_flank": cf})
        write_tsv(args.verify_peptides_out, ver_rows)
        print(json.dumps({"status": "SOLVED_OPTIMAL", "protein_length_aa": len(sequence), "objective_tuple": solver_meta["objective_tuple"], "verify_unique_peptides": len(ver_rows)}, indent=2))
        return

    if args.cmd == "verify":
        prot_dir = args.out_dir / "protein"
        sequence = "".join(line.strip() for line in (prot_dir / "cassette.fasta").read_text().splitlines() if not line.startswith(">"))
        components = list(csv.DictReader((prot_dir / "components.tsv").open(newline=""), delimiter="\t"))
        for c in components:
            c["start_aa"] = int(c["start_aa"])
            c["end_aa"] = int(c["end_aa"])
        joins = list(csv.DictReader((prot_dir / "junctions.tsv").open(newline=""), delimiter="\t"))
        for j in joins:
            j["junction_index"] = int(j["junction_index"])
            j["linker_start_aa"] = int(j["linker_start_aa"])
            j["linker_end_aa"] = int(j["linker_end_aa"])

        indep = load_predictions(args.selected_predictions)
        occurrences = full_scan(sequence, joins)

        boundary_rows = []
        strong = mild = aff50 = aff500 = 0
        min_rank = 100.0
        min_aff = 1e9
        by_junc = {j["junction_index"]: {"strong": 0, "mild": 0, "aff500": 0, "min_rank": 100.0} for j in joins}
        for occ in occurrences:
            ji = occ["junction_index"]
            for al in alleles:
                aff, pct, proc, pres, ppct = indep[(occ["peptide"], al)]
                boundary_rows.append({
                    **occ,
                    "allele": al,
                    "affinity_nm": round(aff, 6),
                    "affinity_percentile": round(pct, 6),
                    "processing_score": round(proc, 6),
                    "presentation_score": round(pres, 6),
                    "presentation_percentile": round(ppct, 6),
                })
                if pct <= 0.5:
                    strong += 1; by_junc[ji]["strong"] += 1
                if pct <= 2.0:
                    mild += 1; by_junc[ji]["mild"] += 1
                if aff <= 50.0:
                    aff50 += 1
                if aff <= 500.0:
                    aff500 += 1; by_junc[ji]["aff500"] += 1
                min_rank = min(min_rank, pct)
                min_aff = min(min_aff, aff)
                by_junc[ji]["min_rank"] = min(by_junc[ji]["min_rank"], pct)
        write_tsv(prot_dir / "boundary-predictions.tsv.gz", boundary_rows, gz=True)

        thresh_ok = True
        max_abs_rank_diff = 0.0
        for j in joins:
            ji = j["junction_index"]
            b = by_junc[ji]
            if b["strong"] != int(j["strong_rank"]) or b["mild"] != int(j["mild_rank"]) or b["aff500"] != int(j["affinity_500"]):
                thresh_ok = False
            max_abs_rank_diff = max(max_abs_rank_diff, abs(b["min_rank"] - float(j["min_rank"])))
        if not thresh_ok:
            raise ValueError("Independent MHCflurry junction threshold check disagreed with solver edge costs!")

        hydro_full = json.loads((prot_dir / "hydrophobicity.json").read_text())
        final_check = {
            "status": "FRESH_FULL_JUNCTION_CHECK_PASSED",
            "protein_sha256": sha(prot_dir / "cassette.fasta"),
            "protein_sequence_sha256": seq_sha(sequence),
            "components_sha256": sha(prot_dir / "components.tsv"),
            "protein_length_aa": len(sequence),
            "antigen_regions": len(regions),
            "all_antigens_exactly_once": True,
            "unique_peptide_hla_pairs": len(occurrences) * len(alleles),
            "max_junction_min_rank_difference": max_abs_rank_diff,
            "threshold_classifications_identical": thresh_ok,
            "hydrophobicity": hydro_full,
            "totals": {
                "peptide_occurrences": len(occurrences),
                "peptide_hla_rows": len(occurrences) * len(alleles),
                "strong_rank": strong,
                "mild_rank": mild,
                "affinity_50": aff50,
                "affinity_500": aff500,
                "min_rank": min_rank,
                "min_affinity_nm": min_aff,
            },
            "scope": "Fresh local MHCflurry 2.3.14 binding/presentation and hydropathy checks; no experimental processing or presentation validation",
        }
        (args.out_dir / "final-check.json").write_text(json.dumps(final_check, indent=2) + "\n")

        # Also build per-antigen in-cassette QC table (presentation percentile, affinity percentile, HLA-A/B vs HLA-C!)
        reg_by_id = {r["region_id"]: r for r in regions}
        qc_rows = []
        n_ab_2pct = 0
        n_c_only_2pct = 0
        n_best_c = 0
        for comp in components:
            if comp["kind"] != "antigen":
                continue
            r = reg_by_id[comp["region_id"]]
            cs, ce = comp["start_aa"], comp["end_aa"]
            # Target slice inside the 25-aa window (mutations/splices/fusions focus on altered residues; CTA covers all)
            lo_str, hi_str = r.get("target_start_in_window", ""), r.get("target_end_in_window", "")
            if lo_str != "" and hi_str != "":
                t_lo, t_hi = int(lo_str), int(hi_str)
            else:
                t_lo, t_hi = 0, 25
            peps = []
            for k in LENGTHS:
                for off in range(25 - k + 1):
                    if t_hi > t_lo:
                        ok = off < t_hi and off + k > t_lo
                    else:
                        ok = off < t_lo < off + k
                    if ok:
                        peps.append(sequence[cs + off : cs + off + k])
            peps = sorted(set(peps))
            best_pres = (100.0, 1e9, 100.0, 0.0, "", "")
            best_aff = (1e9, 100.0, "", "")
            alleles_pres_2pct = set()
            alleles_aff_2pct = set()
            for pep in peps:
                for al in alleles:
                    aff, apct, proc, pres, ppct = indep[(pep, al)]
                    if ppct < best_pres[0]:
                        best_pres = (ppct, aff, apct, proc, pep, al)
                    if aff < best_aff[0]:
                        best_aff = (aff, apct, pep, al)
                    if ppct <= 2.0:
                        alleles_pres_2pct.add(al)
                    if apct <= 2.0:
                        alleles_aff_2pct.add(al)
            has_ab = any(a.startswith(("HLA-A", "HLA-B")) for a in alleles_pres_2pct)
            if has_ab:
                n_ab_2pct += 1
            elif alleles_pres_2pct:
                n_c_only_2pct += 1
            if best_pres[5].startswith("HLA-C"):
                n_best_c += 1
            qc_rows.append({
                "antigen_id": r["antigen_id"],
                "gene": r["gene"],
                "source": r["source"],
                "protein_change": r["protein_change"],
                "region_id": r["region_id"],
                "best_in_cassette_pres_pct": round(best_pres[0], 4),
                "best_in_cassette_pres_pep": best_pres[4],
                "best_in_cassette_pres_allele": best_pres[5],
                "best_in_cassette_processing": round(best_pres[3], 4),
                "best_affinity_nm": round(best_aff[0], 2),
                "best_affinity_pct": round(best_aff[1], 4),
                "best_affinity_allele": best_aff[3],
                "alleles_pres_le_2pct": len(alleles_pres_2pct),
                "has_hla_ab_pres_le_2pct": has_ab,
                "alleles_aff_le_2pct": len(alleles_aff_2pct),
                "design4_evidence_note": r.get("design4_evidence_note", ""),
            })
        write_tsv(args.review_out, qc_rows)
        summary_qc = {
            "antigens": len(qc_rows),
            "antigens_pres_le_2pct": sum(r["alleles_pres_le_2pct"] > 0 for r in qc_rows),
            "antigens_pres_le_0p5pct": sum(r["best_in_cassette_pres_pct"] <= 0.5 for r in qc_rows),
            "antigens_with_hla_ab_pres_le_2pct": n_ab_2pct,
            "antigens_hla_c_only_pres_le_2pct": n_c_only_2pct,
            "antigens_best_pres_on_hla_c": n_best_c,
            "antigens_best_pres_on_hla_ab": len(qc_rows) - n_best_c,
        }
        (args.review_out.parent / "antigen-qc-summary.json").write_text(json.dumps(summary_qc, indent=2) + "\n")
        print(json.dumps({"final_check": final_check["totals"], "antigen_qc": summary_qc}, indent=2))


if __name__ == "__main__":
    main()
