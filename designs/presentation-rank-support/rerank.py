"""Select competing antigen windows before looking up the published Design 4 results."""
import argparse
import csv
import gzip
import hashlib
import io
import math
from collections import defaultdict, Counter
from pathlib import Path

from candidates import digest, load, panel, require, rows, windows

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ORDER = ("paired", "plasma", "splice", "CTA", "fusion")
# Pooled, overlap-filtered external cohort. Used only for a descriptive flag.
PS_REFERENCE = 0.24936537777925172


def encode(records):
    stream = io.StringIO()
    out = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
    out.writeheader()
    out.writerows(records)
    return stream.getvalue().encode()


def key_for(q, model):
    p, left, right = q
    if model == "net":
        return p, "", ""
    if model == "munis":
        return p, left[-5:], right[:5]
    return q


def predictions(path, model, queries, alleles):
    expected = {(key_for(q, model), h) for q in queries for h in alleles}
    scores, affinities = {}, {}
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        for r in csv.DictReader(f):
            key = (r["pep"], r.get("left", ""), r.get("right", "")), r["mhc"]
            value = float(r["score"])
            require(key in expected and key not in scores and 0 <= value <= 1,
                    f"Unexpected, repeated or invalid {model} record")
            scores[key] = value
            if model == "flurry":
                a = float(r["affinity_nm"])
                require(math.isfinite(a) and a > 0, "Invalid comparison affinity")
                affinities[key] = a
    require(expected == scores.keys(), f"Incomplete {model} scores")
    return {(q, h): scores[key_for(q, model), h] for q in queries for h in alleles}, affinities


def twice_ranks(values):
    """Integer twice the descending one-based midrank, so tied means stay exact."""
    ordered = sorted(values, key=values.get, reverse=True)
    result = {}
    i = 0
    while i < len(ordered):
        j = i + 1
        while j < len(ordered) and values[ordered[j]] == values[ordered[i]]:
            j += 1
        for q in ordered[i:j]:
            result[q] = i+1+j
        i = j
    return result


def contribution(nm):
    if nm >= 5000:
        return 0.0
    value = (1 + math.exp(-350/150)) / (1 + math.exp((nm-350)/150))
    return value if value >= 1e-5 else 0.0


def rank_targets(queries, alleles, models, affinity):
    ranks = {(m, h): twice_ranks({q: scores[q, h] for q in queries})
             for m, scores in models.items() for h in alleles}
    scale = 2 * len(models)
    points, baseline, best_nm, best_ps, pairs, peps = {}, {}, {}, {}, [], []
    ids = {q: f"Q{i:04d}" for i, q in enumerate(queries, 1)}
    for q in queries:
        by_allele = {}
        for h in alleles:
            r = dict(query=ids[q], peptide=q[0], allele=h)
            for m, scores in models.items():
                r[m+"_score"] = scores[q, h]
                r[m+"_rank"] = ranks[m, h][q] / 2
            by_allele[h] = sum(ranks[m, h][q] for m in models)
            pairs.append(dict(r, mean_rank=by_allele[h]/scale, comparison_nm=affinity[q, h]))
        best = min(by_allele.values())
        points[q] = len(queries)*scale - best
        baseline[q] = math.fsum(contribution(affinity[q, h]) for h in alleles)
        best_nm[q] = min(affinity[q, h] for h in alleles)
        best_ps[q] = max(models["flurry"][q, h] for h in alleles)
        peps.append(dict(query=ids[q], peptide=q[0], n_flank=q[1], c_flank=q[2],
                         best_alleles=",".join(h for h in alleles if by_allele[h] == best),
                         best_rank=best/scale, reverse_points=points[q]/scale,
                         max_flurry_ps=best_ps[q], comparison_ba=baseline[q]))
    peps.sort(key=lambda r: (r["best_rank"], r["query"]))
    return points, scale, baseline, best_nm, best_ps, ids, pairs, peps


def tiebreak(w):
    if w["source"] in ("paired", "plasma"):
        distance = abs(w["target_start"] - 12)
        return distance, w["context"], w["start"]
    return (w["window"],)


def choose(candidates, details):
    points, scale, binding, nm, ps, ids, _, _ = details
    groups = defaultdict(list)
    ledger = []
    for w in candidates:
        qs = w["options"]
        item = {k: v for k, v in w.items() if k != "options"}
        item.update(targets=len(qs), query_ids="", points="", weighted_points="",
                    max_flurry_ps="", comparison_best_nm="", comparison_ba="", chosen=False)
        if not w["exclusion"]:
            require(len(qs) == len(set(qs)), "Repeated query in one window")
            raw = sum(points[q] for q in qs) / scale
            proxy = w["expression_proxy"]
            item.update(query_ids=",".join(ids[q] for q in qs), points=raw,
                        weighted_points=raw*math.sqrt(float(proxy)) if proxy != "" else "",
                        max_flurry_ps=max(ps[q] for q in qs),
                        comparison_best_nm=min(nm[q] for q in qs),
                        comparison_ba=math.fsum(binding[q] for q in qs))
            groups[w["event"]].append(item)
        ledger.append(item)
    selected = []
    for options in groups.values():
        # Expression is constant within an event. All qualifying events are retained.
        require(len({float(x["expression_proxy"] or 0) for x in options}) == 1, "Inconsistent expression")
        winner = min(options, key=lambda r: (-r["points"], tiebreak(r)))
        winner["chosen"] = True
        selected.append(winner)
    require(len({r["sequence"] for r in selected}) == len(selected), "Duplicate selected sequences")
    return selected, ledger, groups


def summarize(selected, groups, reference):
    by_event = {r["event_id"]: r for r in reference}
    require(len(by_event) == len(reference) == 22, "Unexpected Design 4 comparison")
    regions = []
    for r in selected:
        event, seq = r["event"], r["sequence"]
        old = by_event.get(event)
        change = "added" if not old else ("same" if old["sequence"] == seq else "different window")
        region_id = old["region_id"] if change == "same" else r["prior_id"]
        if not region_id:
            region_id = "PS_" + hashlib.sha256((event+"|"+seq).encode()).hexdigest()[:20]
        # These diagnostics are calculated only after selection. They never control admission.
        ba = min(groups[event], key=lambda w: (-w["comparison_ba"], tiebreak(w)))
        comparable = [x for x in selected if x["source"] == r["source"] and x["weighted_points"] != ""]
        rank = ""
        if len(comparable) > 1 and r["weighted_points"] != "":
            rank = 1 + sum(x["weighted_points"] > r["weighted_points"] for x in comparable)
        regions.append(dict(source=r["source"], gene=r["gene"], change=change, region_id=region_id,
                            design4_id=old["region_id"] if old else "", event=event, window=r["window"],
                            sequence=seq, design4_sequence=old["sequence"] if old else "",
                            eligible_windows=len(groups[event]), targets=r["targets"], points=r["points"],
                            expression_proxy=r["expression_proxy"], weighted_points=r["weighted_points"],
                            within_source_rank=rank, max_flurry_ps=r["max_flurry_ps"],
                            below_ps_reference=r["max_flurry_ps"] < PS_REFERENCE,
                            best_nm_in_chosen_window=r["comparison_best_nm"],
                            ba_window_same_sequence=ba["sequence"] == seq,
                            ba_pick_best_nm=ba["comparison_best_nm"], evidence=r["evidence"]))
    require(set(by_event) <= groups.keys(), "An upstream event was lost. Review its exclusion.")
    return sorted(regions, key=lambda r: (ORDER.index(r["source"]), r["within_source_rank"] or 999, r["gene"]))


def comparisons(selected, groups, reference):
    """Separate membership under paired BA admission from window and expression effects."""
    old = {r["event_id"]: r for r in reference}
    data = []
    for w in selected:
        event = w["event"]
        base = min(groups[event], key=lambda r: (-r["comparison_ba"], tiebreak(r)))
        orig = old.get(event)
        weighted = (base["comparison_ba"]*math.sqrt(float(base["expression_proxy"]))
                    if base["expression_proxy"] != "" else "")
        original = [x for x in groups[event] if orig and x["sequence"] == orig["sequence"]]
        require(not orig or original, f"Lost published window {event}")
        published = next((x for x in original if x["prior_id"] == orig["region_id"]),
                         original[0] if original else None)
        data.append(dict(source=w["source"], gene=w["gene"], event=event,
                         design4_id=orig["region_id"] if orig else "",
                         design4_targets=published["targets"] if published else "",
                         design4_window_points=published["points"] if published else "",
                         selected_window=w["window"], selected_targets=w["targets"],
                         selected_window_points=w["points"], weighted_points=w["weighted_points"],
                         comparison_ba_window=base["window"], comparison_ba_sum=base["comparison_ba"],
                         weighted_ba=weighted, ba_pick_best_nm=base["comparison_best_nm"],
                         paired_pass_500nm=(base["comparison_best_nm"] <= 500
                                            if w["source"] == "paired" else ""),
                         same_window_as_ba=base["sequence"] == w["sequence"],
                         top_ties=sum(x["points"] == w["points"] for x in groups[event]),
                         chosen_points_per_target=w["points"]/w["targets"],
                         design4_points_per_target=(published["points"]/published["targets"]
                                                    if published else "")))
    for w in data:
        for field, key in [("weighted_points", "rank"), ("weighted_ba", "ba_rank")]:
            eligible = [x[field] for x in data if x["source"] == w["source"] and x[field] != ""]
            w[key] = (1+sum(v > w[field] for v in eligible)
                      if w[field] != "" and len(eligible) > 1 else "")
        w["event"] = w.pop("event")
    return sorted(data, key=lambda r: (ORDER.index(r["source"]), r["rank"] or 999, r["gene"]))


def compute(folder, ensemble=False, fresh=None):
    candidates, audit, blocked = windows(ROOT)
    queries = panel(candidates, audit, blocked, load(HERE/"self-hits.json"))
    alleles = [r["allele"] for r in rows(ROOT/"data/hla/class-I.tsv")]
    require(len(queries) == 3136 and len({q[0] for q in queries}) == 2914
            and len(set(alleles)) == len(alleles) == 6, "Unexpected pool or HLA set")
    models = {}
    for m in (["flurry", "net", "munis"] if ensemble else ["flurry"]):
        directory = HERE if m == "flurry" else folder
        path = fresh/f"{m}.csv" if fresh else directory/f"{m}.csv.gz"
        scores, a = predictions(path, m, queries, alleles)
        models[m] = scores
        if m == "flurry":
            affinity = a
    details = rank_targets(queries, alleles, models, affinity)
    selected, ledger, groups = choose(candidates, details)
    # The published final list is used only to label differences.
    reference = list(rows(ROOT/"designs/design-4/selection/selected.tsv"))
    regions = summarize(selected, groups, reference)
    contrast = comparisons(selected, groups, reference)
    counts = Counter(x["change"] for x in regions)
    print(f"{len(queries)} contexts, {len(details[-2])} HLA comparisons, {len(ledger)} windows")
    print(f"{len(regions)} selected regions: {dict(counts)}")
    return {"regions.tsv": encode(regions), "comparison.tsv": encode(contrast), "windows.tsv": encode(ledger),
            "excluded.tsv": encode(audit), "peptide-hla.tsv": encode(details[-2]),
            "peptides.tsv": encode(details[-1])}


def cli(folder, *, ensemble):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write results to a new directory")
    parser.add_argument("--fresh", type=Path, help="Use newly generated model files")
    args = parser.parse_args()
    if args.fresh and not args.output:
        parser.error("Use --output with --fresh")
    for place in [HERE, folder]:
        for line in (place/"checksums.sha256").read_text().splitlines():
            sha, path = line.split("  ", 1)
            if args.fresh and (path.endswith(".csv.gz") or "/tables/" in path):
                continue
            require(digest(ROOT/path) == sha, f"Changed file: {path}")
    outputs = compute(folder, ensemble, args.fresh)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
        for name, content in outputs.items():
            (args.output/name).write_bytes(content)
    else:
        for name, content in outputs.items():
            require((folder/"tables"/name).read_bytes() == content, f"Replay mismatch: {name}")
        print("Verified all six selection tables.")
