"""Build pre-scoring windows from published contexts and non-affinity evidence."""
from collections import defaultdict, Counter
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def load(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        return json.load(f)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def overlaps(i, j, lo, hi):
    return i < hi and j > lo if hi > lo else i < lo < j


def targets(seq, lo, hi):
    for k in (8, 9, 10, 11):
        for i in range(len(seq) - k + 1):
            if overlaps(i, i+k, lo, hi):
                yield i, seq[i:i+k]


def windows(root):
    """Retrieve non-BA metadata only. Return windows, exclusion ledger and known self hits."""
    sys.path.insert(0, str(root / "src"))
    from yash_vaccine.hydrophobicity import summarize
    d2 = root / "designs/design-2/inputs"
    d3 = root / "designs/design-3/inputs"
    audit = root / "designs/design-3-read-audit/outputs"
    rna = root / "data/shared-rna"
    pr9 = root / "designs/community-hxrdxkxvxd"
    contexts, rejected, blocked = [], [], defaultdict(set)

    def exclude(source, key, gene, reason):
        rejected.append(dict(source=source, candidate=key, gene=gene, reason=reason))

    def add(source, gene, event, context, seq, lo, hi, weight, *, origin=0,
            starts=None, recorded=None, evidence="", allowed=None):
        starts = range(len(seq)-24) if starts is None else starts
        for start in starts:
            if not overlaps(start, start+25, lo, hi):
                continue
            piece = seq[start:start+25]
            require(len(piece) == 25, context)
            key = f"{context}:{origin+start}"
            options = []
            for offset, p in targets(piece, lo-start, hi-start):
                if allowed is not None and p not in allowed:
                    continue
                i = start+offset
                options.append((p, seq[max(i-15, 0):i], seq[i+len(p):i+len(p)+15]))
            contexts.append(dict(source=source, gene=gene, event=event, context=context,
                                 window=key, start=origin+start, sequence=piece,
                                 target_start=max(0, lo-start), target_end=min(25, hi-start),
                                 expression_proxy=weight, evidence=evidence,
                                 prior_id=(recorded or {}).get(key, ""),
                                 hydro=summarize(piece)["status"], options=options))

    strand = {r["variant_id"]: r for r in rows(pr9/"exports/rna-strand-audit.tsv")}
    # Source file contains all 16 length-compatible events, including prior BA failures.
    metadata = {r["variant_id"]: r for r in rows(d2/"predictions/mutations/all-ranked-regions.tsv")}
    proteins = list(rows(d2/"rna/primary-proteins.tsv"))
    ref = load(pr9/"references/peptide-matches.json.gz")
    norm = load(pr9/"references/patient-normal-matches.json.gz")
    unique = set()
    for r in proteins:
        event, seq = r["variant_id"], r["sequence"]
        gene = strand[event]["gene"]
        lo, hi = int(r["mutation_start_0based"]), int(r["mutation_end_0based_exclusive"])
        for _, p in targets(seq, lo, hi):
            unique.add(p)
            if ref[p]["occurs"] or norm[p]["occurs"]:
                blocked["paired"].add(p)
        if len(seq) < 25:
            exclude("paired", event, gene, "insufficient RNA sequence for a 25-aa window")
            continue
        m = metadata[event]
        require(r["primary_DNA_eligible"] == r["usable_mutant_context"] == "True", event)
        require(r["gene_assignment_unambiguous"] == "True" or gene == "TJP2", event)
        proxy = m["expression_proxy"]
        if proxy:
            require(math.isclose(float(proxy), float(m["supplied_gene_value"]) *
                                 float(m["rna_alternate_fraction"])), event)
        else:
            require(gene in ("TJP2", "H2BC12"), event)
        coding = int(strand[event]["coding_strand_alt_fragments"])
        note = f"{coding} coding-strand ALT fragments"
        if gene == "SERPINA1":
            note += " | signal peptide variant (S22Y), absent from the mature chain"
        if gene == "TJP2":
            note += " | PR 9 reassignment from AL358113.1"
        if gene in ("AQP3", "SYT12"):
            note += " | shallow unique RNA support"
        if not proxy:
            note += " | recorded missing-expression exception"
        add("paired", gene, event, r["protein_id"], seq, lo, hi, proxy, evidence=note)
        if not coding:
            exclude("paired", event, gene, "no coding-strand ALT fragments")
    require(len(unique) == 604 and len(contexts) == 262, "paired reconstruction")

    ref = load(d3/"predictions/reference-matches.json")
    normal = load(d3/"predictions/patient-normal-matches.json")
    for p in ref:
        if ref[p]["occurs"] or normal[p]["occurs_in_searched_models"]:
            blocked["plasma"].add(p)
    observed = set()
    for r in rows(d3/"contexts/contexts.tsv"):
        seq = r["sequence"]
        lo, hi = int(r["mutation_start"]), int(r["mutation_end"])
        observed.update(p for _, p in targets(seq, lo, hi))
        note = "reference-derived Guardant VUS, no reconstructed RNA"
        if r["gene"] == "AR":
            note += " | borderline normal coverage"
        add("plasma", r["gene"], r["variant_id"], r["context_id"], seq, lo, hi, "", evidence=note)
    require(observed == set(ref) and len(observed) == 190 and len(contexts) == 387,
            "plasma reconstruction")

    # Limit splice selection to windows with the detailed Design 4 read audit.
    screen = rna/"splicing/sequence-screen"
    request = {r["window_id"]: r for r in load(screen/"request.json.gz")["windows"]}
    primary = defaultdict(set)
    ref = load(screen/"reference-matches.json.gz")
    normal = load(rna/"splicing/independent-assessment/protein-screen/protein-matches.json.gz")
    for r in rows(screen/"peptides.tsv.gz"):
        p = r["peptide"]
        if r["tier"] == "PRIMARY" and not ref[p]["self_match"] and not normal[p]["self_match"]:
            primary[r["window_id"]].add(p)
    for r in rows(audit/"splice-top5-read-audit.tsv"):
        wid = r["window_id"]
        if (r["genomic_jumps"] != "1" or r["motif_agrees_with_gene"] != "True" or
                int(r["unique_full_window_molecules_after_coord_dedup"]) < 2 or
                int(r["recorded_mate_contradicts_gap"])):
            exclude("splice", wid, r["gene"], "failed Design 4 splice read audit")
            continue
        w = request[wid]
        require(w["gene"] == "NBPF14" and len(primary[wid]) == 12, "splice scope")
        add("splice", w["gene"], w["event_id"], wid, w["sequence"],
            int(w["target_start_in_window"]), int(w["target_end_in_window"]),
            w["supplied_transformed_gene_tpm"], recorded={wid+":0": w["region_id"]},
            allowed=primary[wid], evidence="single audited join, four distinct molecules")

    cta = set()
    for r in rows(audit/"cta-gdna-and-gtex-audit.tsv"):
        if r["group"] != "CTA_DESIGN3":
            continue
        if (int(r["canonical_spliced_unique_fragments"]) >= 2 and float(r["pct_sense"]) >= 65
                and r["gene"] == "PRAME"):  # Design 4's recorded tissue review
            cta.add(r["gene"])
        else:
            exclude("CTA", r["gene"], r["gene"], "failed Design 4 transcript/tissue audit")
    require(cta == {"PRAME"}, "CTA scope")
    # Assemble contiguous source spans, including starts missing from the old score export.
    seqs, meta, recorded = defaultdict(dict), {}, {}
    for r in rows(rna/"checkpoints/lens-scored-windows.tsv.gz"):
        if r["gene"] not in cta and r["source"] != "FUSION":
            continue
        cid, start = r["context_id"], int(r["window_start"])
        recorded[r["window_id"]] = r["region_id"]
        for i, aa in enumerate(r["sequence"], start):
            require(seqs[cid].setdefault(i, aa) == aa, cid)
        meta[cid] = r
    for r in rows(rna/"checkpoints/target-occurrences.tsv.gz"):
        if r["context_id"] in seqs and r["excluded_exact_self"] == "True":
            blocked["CTA" if r["source"] == "CTA/SELF" else "fusion"].add(r["peptide"])
    for cid in sorted(seqs):
        chars, r = seqs[cid], meta[cid]
        origin = min(chars)
        seq = "".join(chars[t] for t in range(origin, max(chars)+1))
        is_cta = r["gene"] in cta
        if not is_cta:
            require(r["gene"] == "CDH1--NRG1" and origin == 499 and len(seq) == 69, cid)
        add("CTA" if is_cta else "fusion", r["gene"], r["event_id"], cid, seq,
            0 if is_cta else 521-origin, len(seq), r["expression_proxy_left"], origin=origin,
            recorded=recorded, evidence="intentional CTA self target" if is_cta else "alternative frameshift tail")
    req = load(rna/"fusions/inframe-request.json")
    adm = load(rna/"fusions/inframe-selection.json")
    start, end = adm["source_protein_window_0based"]
    j = req["junction_codon_0based"]
    require(end-start == 25 and {p for _, p in targets(req["source_sequence"][start:end],
            j-start, j-start+1)} == set(req["peptides"]), "in-frame junction targets")
    blocked["fusion"].update(req["reference_matching_peptides"])
    for p, record in load(d2/"integrated/rna-source-self-matches.json").items():
        if record["occurs_in_searched_models"]:
            blocked["fusion"].add(p)
    add("fusion", "CDH1::NRG1", "CDH1::NRG1:chr16:68819425:+--chr8:32727949:+:INFRAME",
        "CDH1_NRG1_INFRAME", req["source_sequence"], j, j+1, "", starts=[start],
        evidence="fixed driver junction, no expression proxy")
    return contexts, rejected, blocked


def fasta_hits(path, peptides, ignore_prame=False):
    """Exact multi-pattern scan of complete protein records, with no cross-record matches."""
    prefixes = defaultdict(list)
    for p in peptides:
        prefixes[p[:8]].append(p)
    hits = set()
    def visit(parts):
        seq = "".join(parts)
        for i in range(len(seq)-7):
            for p in prefixes.get(seq[i:i+8], ()):
                if seq.startswith(p, i):
                    hits.add(p)
    with gzip.open(path, "rt") as f:
        parts = []
        for line in f:
            if line.startswith(">"):
                visit(parts)
                parts = []
                skip = ignore_prame and "gene_symbol:PRAME" in line.split()
            elif not skip:
                parts.append(line.strip())
        visit(parts)
    return hits


def screen_new(root, candidates, reference):
    require(digest(reference) == "f8df3d7cfc85718e9161579bd9168a3598547ee50022b5e1c272ed66293f0505",
            "Expected Ensembl release 103 protein FASTA")
    normal = root/"designs/community-hxrdxkxvxd/references/patient-normal-and-hla-contexts.fasta.gz"
    require(digest(normal) == "2ffbfd58d764469d1a19865cd00f7691076ee593581b2f1d6819455589337a68", "normal reference")
    def pool(kind):
        return {q[0] for r in candidates if r["source"] == kind for q in r["options"]}
    f, c = pool("fusion"), pool("CTA")
    return {"fusion": sorted(fasta_hits(reference, f) | fasta_hits(normal, f)),
            "CTA": sorted(fasta_hits(reference, c, ignore_prame=True))}


def panel(wins, excluded, blocked, additional):
    for source, hits in additional.items():
        blocked[source].update(hits)
    omitted = {(x["source"], x["candidate"]) for x in excluded}
    queries = set()
    for w in wins:
        w["options"] = [q for q in w["options"] if q[0] not in blocked[w["source"]]]
        reason = ""
        if (w["source"], w["event"]) in omitted:
            reason = "failed evidence"
        elif w["hydro"] != "PASS":
            reason = "hydropathy"
        elif not w["options"]:
            reason = "no eligible target"
        w["exclusion"] = reason
        if not reason:
            queries.update(w["options"])
    return sorted(queries)


def export(folder, queries, alleles):
    folder.mkdir(exist_ok=True, parents=True)
    for name, width in [("flurry", 15), ("munis", 5)]:
        unique = sorted({(p, n[-width:], c[:width]) for p, n, c in queries})
        with (folder/f"{name}-input.csv").open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(["pep","mhc","left","right"])
            out.writerows((p, h, n, c) for p, n, c in unique for h in alleles)
    peps = sorted({q[0] for q in queries})
    for i in range(0, len(peps), 500):
        (folder/f"net-{i//500}.txt").write_text("".join(p+"\n" for p in peps[i:i+500]))
    (folder/"alleles.txt").write_text(",".join(alleles)+"\n")
    print(len(peps), "unique peptides,", len(queries), "contexts,", len(alleles), "alleles")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    candidates, audit, blocked = windows(args.root)
    print(Counter(x["source"] for x in candidates), flush=True)
    if args.reference:
        hits = screen_new(args.root, candidates, args.reference)
        args.out.mkdir(exist_ok=True, parents=True)
        (args.out/"self-hits.json").write_text(json.dumps(hits, sort_keys=True, indent=2)+"\n")
    else:
        hits = load(Path(__file__).with_name("self-hits.json"))
    inputs = panel(candidates, audit, blocked, hits)
    print(Counter((x["source"], x["exclusion"]) for x in candidates), flush=True)
    export(args.out, inputs, [r["allele"] for r in rows(args.root/"data/hla/class-I.tsv")])
