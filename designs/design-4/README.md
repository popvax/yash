# Design #4 — lead design

**22 antigen regions in a 673-amino-acid protein:** 18 mutation-derived,
one splice-derived, one CTA/self and two `CDH1::NRG1` fusion regions.
Design #4 refines [Design #3](../design-3/README.md) by incorporating the verified findings from community PRs **#8**, **#9**, and **#12**—removing 9 compromised or unconfirmed slots (`KCTD19`, four splice artifacts including the `HLA-B` multi-jump bug, and four gDNA-like/somatic-tissue CTAs including `YBX2`) and rescuing `TJP2 p.S886P` (`29/0` coding-strand mutant RNA fragments).

[Changes from Design #3](CHANGES.md) · [Selected antigens](selection/selected.tsv) · [Selection audit](selection/audit.tsv) · [Methods](methods.md) · [In-cassette antigen QC](review/antigen-qc.tsv) ·
[Protein](construct/protein/cassette.fasta) · [Antigen order](construct/protein/antigen-order.tsv) ·
[Known RNA segment](construct/mrna/mrna-segments.fasta) · [Coding DNA](construct/mrna/cds.fasta) · [GenBank](construct/mrna/template-segments.gb)

![Lead candidate (Design #4): 22 antigen regions and linkers in a 673-aa protein, with unspecified PolyA.](preview.png)

## What changed from Design #3 (and why)

| Change | Regions | Source / Rationale |
|---|---|---|
| **Excluded `KCTD19 p.G920R`** (`AG08` in Design #3) | −1 mutation | **PR #9 & PR #12:** `0` coding-strand vs `2` opposite-strand mutant RNA fragments in `97.6%` reverse-stranded `RNA_TN25-112103.bam`. |
| **Rescued `TJP2 p.S886P`** (`mn_chr9_69246779_T_C`) | +1 mutation | **PR #9:** Paired-normal confirmed somatic mutation with `29` coding-strand / `0` opposite-strand mutant RNA fragments (`HLA-A*33:03`, `212.5 nM`); excluded in Designs #2/#3 solely due to overlapping readthrough `AL358113.1`. |
| **Excluded 4 compromised splice slots** (`F5`, `HLA-B`, `HSF1`, `KMT2D`) | −4 splices | **PR #12:** `HLA-B` (`AG20`) bypassed Design #3's `reference-join` gate via an extra 2-bp deletion (`2` jumps; reverts to 100% germline `HLA-C*01:02` without `2D`, `0` tumour DNA reads); `F5`, `HSF1`, `KMT2D` fail canonical strand-agreeing motif, mate/poly-C, or coordinate-dedup (`3→1`) checks. **`NBPF14`** (`GT-AG`, `1` jump, `4` unique molecules) is retained. |
| **Excluded 4 gDNA-like / somatic-risk CTAs** (`YBX2`, `SPATA31A6`, `LRRC36`, `TEKT5`) | −4 CTAs | **PR #12:** `YBX2` has `1` canonical spliced fragment (`39.7%` sense) alongside high GTEx v10 healthy-tissue expression (colon `22.9`, small intestine `13.3`, thyroid `8.1` TPM); `SPATA31A6`, `LRRC36`, `TEKT5` match FFPE gDNA background (`0–1` spliced fragments). **`PRAME`** (`9` unique spliced fragments, `69.4%` sense, GTEx testis-restricted) is retained. |
| **Allele-calibrated rank & locus awareness** | QC + breadth | **PR #8:** `CDH1::NRG1` clears `≤2%` rank (`0.711%` on `HLA-A*01:01`); dropping 8 HLA-C-skewed compromised slots and adding `TJP2` (`HLA-A*33:03`) raises HLA-A/B best-presentation share from `23.3%` (`7/30`) to `36.4%` (`8/22`), with `18/22` (`81.8%`) antigens covered on HLA-A/B at `≤2%` presentation. `TGFBR2` (single-allele `A*33:03`) and `PLEC` (weakest rank) remain explicitly flagged. |

## Recorded results

- **Protein:** **673 aa** (`26 aa` SEC + `22 × 25 aa` antigens + `42 aa` inserted linkers + `55 aa` MITD) — `212 aa` (`24%`) shorter than Design #3 (`885 aa`).
- **Joint order/linker assembly:** All four lexicographic objectives proven mathematically optimal (SciPy HiGHS exact MILP with lazy subtour elimination over `5,566` hydropathy-passing options; `5,082` exact edge costs reused from Design #3's recorded MHCflurry 2.3.14 table + `484` `TJP2`-touching options freshly predicted with local MHCflurry 2.3.14).
- **Independent full-chain junction check:** `5,700` junction peptide–HLA occurrences freshly predicted with MHCflurry 2.3.14: **`0` strong (`≤0.5%`), `28` mild (`≤2.0%`, down `33%` from Design #3's `42`), `25` at `≤500 nM` (down `29%` from `35`), `min_rank = 0.5117%`**, `100%` threshold match to solver, and **`0` unexpected high-hydropathy windows** (`kyte_doolittle_19_gt_1_6`).
- **In-cassette presentation QC:** **`22/22` (`100%`)** antigens predicted at `≤2.0%` presentation percentile (`14/22` at `≤0.5%`), **`18/22` (`81.8%`)** on `HLA-A` or `HLA-B` ([review/antigen-qc.tsv](review/antigen-qc.tsv)).
- **Known RNA & DNA segments:** **`2,162 nt`** known RNA segment (`2,019 nt` sense coding, `2,022 nt` CDS with first stop, `4,103 bp` known DNA template, `60` verified GenBank features) encoded with pinned PopRNA (`CAI = 0.7806`, `GC = 54.98%`, `0` rare codons, `0` forbidden motifs, `0` repeated 12-nt pairs, coding MFE `-739.5 kcal/mol`, `85` alternative-frame stop codons). PolyA, cap chemistry, nucleoside modification, and downstream extension remain unspecified.

## Explore the files

| What | Files |
|---|---|
| Antigens | [Selection](selection/selected.tsv) · [FASTA](selection/selected.fasta) · [Audit](selection/audit.tsv) · [Summary](selection/summary.json) |
| Protein | [Sequence](construct/protein/cassette.fasta) · [Order](construct/protein/antigen-order.tsv) · [Components](construct/protein/components.tsv) · [Junctions](construct/protein/junctions.tsv) |
| RNA and DNA | [Coding DNA](construct/mrna/cds.fasta) · [Known RNA](construct/mrna/mrna-segments.fasta) · [Known DNA template](construct/mrna/template-segments.fasta) · [GenBank](construct/mrna/template-segments.gb) |
| Checks & QC | [Junction check](construct/final-check.json) · [In-cassette antigen QC](review/antigen-qc.tsv) · [mRNA verification](construct/mrna/verification.json) · [Policy](policy.json) |

## Verify and replay

```sh
python designs/design-4/selection.py --verify
python designs/design-4/verify_results.py
python designs/design-4/run.py --replay --output work/design-4-replay
```

Offline verification checks selection derivation, protein tiling, full-chain hydropathy, fresh junction check parity, and all mRNA/GenBank SHA-256 digests without starting cloud jobs. These computational checks do not establish presentation, safety, or T-cell responses.
