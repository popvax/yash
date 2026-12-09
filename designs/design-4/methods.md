# Design #4 — Methods

Design #4 is a 22-region, 673-aa personalized mRNA cancer vaccine candidate for Yash that starts from [Design #3](../design-3/methods.md) and incorporates verified scientific findings from three community pull requests merged into this repository:

- **PR #8 ([designs/allele-calibration/](../allele-calibration/README.md)):** Per-allele MHCflurry nM-to-percentile calibration (`6.7×` spread at `2%` rank), HLA-C concentration analysis, and single-allele dependence flags (`TGFBR2`, `PLEC`).
- **PR #9 ([designs/community-hxrdxkxvxd/](../community-hxrdxkxvxd/README.md)):** Strand-specific RNA audit of `RNA_TN25-112103.bam` (`97.6%` reverse-stranded) discovering `KCTD19`'s `0` coding-strand vs `2` opposite-strand mutant RNA fragments and highlighting paired somatic `TJP2 p.S886P` (`29/0` coding-strand mutant RNA fragments).
- **PR #12 ([designs/design-3-read-audit/](../design-3-read-audit/README.md)):** Read-level BAM, IMGT/HLA, and GTEx v10 audit exposing Design #3's `reference-join` multi-jump (`2D` indel) bug in `89/167` splice windows (including `AG20` `HLA-B`), non-canonical/duplicate splice artifacts (`F5`, `HSF1`, `KMT2D`), FFPE gDNA background and GTEx v10 healthy GI/thyroid risk in CTAs (`YBX2`, `SPATA31A6`, `LRRC36`, `TEKT5` vs spliced sense-strand `PRAME`), unmarked RNA duplicate counts, and intact Jan 2025 HLA-I alleles (no somatic HLA-I LOH detected across `HLA-A/B/C`).

## 1. Selection policy (`selection.py`)

Starting from Design #3's 30 regions and Design #2's paired somatic mutation pool:

1. **Paired-DNA/RNA mutations (13 regions):**
   - Retain 12 coding-strand-confirmed paired somatic mutations from Design #3 (`KLF5`, `SF1`, `AQP3`, `RXRA`, `HSPG2`, `TGFBR2`, `PPIC`, `VPS11`, `ARHGAP40`, `PLEC`, `SYT12`, and `H2BC12` with supplied expression explicitly left missing).
   - **Exclude `KCTD19 p.G920R`** (`REG_9dde223e9bf58444173b`): `0` coding-strand vs `2` opposite-strand mutant RNA fragments in reverse-stranded `RNA_TN25-112103.bam` (PR #9, corroborated by PR #12).
   - **Rescue `TJP2 p.S886P`** (`mn_chr9_69246779_T_C`, `REG_ef71940c452b9b68a401`, `IQHQQGEAVWVPEGKMEGMDDDPED`): paired-normal confirmed somatic mutation (`DNA_model_AF = 0.289`, `0` normal ALT fragments) with `29` coding-strand / `0` opposite-strand mutant RNA fragments and `805` coding-strand spliced reads in `±20 kb` (PR #9). Previously excluded in Designs #2/#3 solely because `gene_assignment_unambiguous = False` due to overlapping readthrough annotation `AL358113.1`.
   - `FES p.R804W` remains excluded under the 25-aa window rule (only 15 aa RNA-reconstructed).
   - Shallow or coordinate-deduplicated RNA depth (`AQP3` `2→1` unique molecule, `SYT12` `1` coding + `1` opposite) and PR #8 flags (`TGFBR2` single-allele `A*33:03`, `PLEC` weakest predicted rank) are explicitly annotated in `selection/selected.tsv` and `review/antigen-qc.tsv`.
2. **Guardant360 October 2025 plasma VUS hypotheses (5 regions):**
   - Retain all five reference-derived plasma additions (`AR p.P555S`, `DHX36 p.R160K`, `ERBB4 p.D113V`, `KMT2D p.R2789Q`, `RAF1 p.G535S`) because they represent the only available genomic observations from Yash's October 2025 progressing disease, keeping their reference-derived VUS and `AR` borderline normal-coverage (`19/0`) exceptions explicit.
3. **RNA splice targets (1 region):**
   - Enforce single-jump coordinate continuity (`len(genomic_jumps) == 1` verified directly against `data/shared-rna/splicing/reconstruction/patient-windows.jsonl.gz`), strand-agreeing canonical motif (`motif_agrees_with_gene == True`), and `>= 2` coordinate-deduplicated full-window molecules with no mate contradictions.
   - This excludes `F5`, `HLA-B` (`AG20`, `2` jumps: `2D` + `85094N`), `HSF1` (poly-C/contradicting mates), and `KMT2D` (`3→1` molecule collapse), retaining **`NBPF14`** (`REG_0a914a772ba5bd2a7738`, `GT-AG`, `6,297-bp` canonical intron, `1` jump, `4` unique molecules).
4. **CTA/self targets (1 region):**
   - Require canonical spliced sense-strand mRNA (`>= 2` unique canonical spliced fragments, `>= 65%` sense) and absence of substantial GTEx v10 healthy somatic-tissue expression.
   - This excludes `YBX2` (`1` spliced fragment, `39.7%` sense; GTEx colon `22.9`, small intestine `13.3`, thyroid `8.1` TPM) and FFPE gDNA-like `SPATA31A6`, `LRRC36` (`4.67` TPM lung), and `TEKT5`, retaining **`PRAME`** (`REG_8389833c12d42dfd778f`, `9` unique canonical spliced fragments, `69.4%` sense, `p = 2.2e-7`, testis-restricted in GTEx v10).
5. **Fusions (2 regions):**
   - Retain both `CDH1::NRG1` driver fusion hypotheses (`REG_1f7babf47bbafeebeedc` in-frame canonical driver, which PR #8 confirmed clears `≤2%` rank at `0.711%` on `HLA-A*01:01` despite `508.95 nM` raw affinity; and `REG_98875bfa1d09b7fab791` alternate `CDH1--NRG1` hypothesis on `HLA-B*08:01`).

## 2. Fresh MHCflurry 2.3.14 inference & exact 4-phase assembly (`pipeline/assemble.py`)

- **Routing & linkers:** Same patient-supported `SEC` (`HLA-C*01:02`, `26 aa`), `MITD` (`HLA-B*15:08`, `55 aa`), and `11` linker choices (`config/linkers.json`).
- **Candidate edge costs (`5,566` options):** `5,082` exact `(category, left, right, linker)` options among the 21 regions shared identically with Design #3 are reused from Design #3's recorded MHCflurry 2.3.14 `edge-costs.tsv`; all `484` `TJP2`-touching options (`11,323` unique 8–11-mers × `6` alleles = `67,938` rows) were freshly predicted locally with `MHCflurry 2.3.14` (`models_class1_presentation`, Apache 2.0; receipt in `construct/tjp2-inference-receipt.json`). All internal joins pass `kyte_doolittle_19_gt_1_6` (`0` hydrophobic internal rejections).
- **Exact solver:** SciPy HiGHS exact MILP with iterative lazy subtour elimination solved all four lexicographic Design #1/#2/#3 objectives to proven zero-gap optimality:
  1. Strong junction occurrences (`affinity_percentile <= 0.5%`): **`0`**
  2. Mild junction occurrences (`affinity_percentile <= 2.0%`): **`28`**
  3. Worst (minimum) junction percentile: **`0.5117%`**
  4. Total inserted linker residues: **`42 aa`**
- **Independent full-chain verification:** All `2,402` unique junction and in-cassette antigen 8–11-mers were freshly predicted with actual `15-aa` in-cassette N/C flanks using local `MHCflurry 2.3.14` (`construct/selected-inference/predictions.tsv.gz`, `14,412` rows). Every junction threshold count (`0` strong, `28` mild, `25` `<=500 nM` across `5,700` junction occurrences) matched the solver identically (`threshold_classifications_identical = true`), and full-chain `kyte_doolittle_19_gt_1_6` reported `0` unexpected high-hydropathy windows.

## 3. PopRNA mRNA encoding & GenBank export (`construct/mrna/`)

The fixed 673-aa protein was encoded using the exact pinned PopRNA optimizer (`seed = 0`, `h_sapiens_9606`, `cutoff = 0.1`, `ViennaRNA 2.7.2`) inside the immutable upstream T7 promoter, `Fibalpha` 5' UTR (`63 nt`), `TAATAGTGA` triple stop (`9 nt`), and `HBA1` 3' UTR (`71 nt`). PolyA, cap chemistry, nucleoside modification, and any post-PolyA template extension remain unspecified. Exact translation, motif avoidance (`0` forbidden motifs, `0` rare codons, `0` repeated 12-nt pairs, `0` internal XbaI sites), and all `60` GenBank features round-trip verify cleanly (`construct/mrna/verification.json`).

## 4. Scope & limitations

- All predictions are computational (`MHCflurry 2.3.14`, `ViennaRNA 2.7.2`) and do not establish tumour protein translation, HLA ligandome presentation, safety, or T-cell immunogenicity.
- Tissue sequencing reflects the January 2025 liver core biopsy; the five October 2025 Guardant360 plasma VUS hypotheses are reference-derived without tumour RNA reconstruction.
- Online BAM, IMGT/HLA, and GTEx v10 findings cited from PR #9 and PR #12 are attributed to those merged community audits; Design #4's offline verification checks all bundled artifacts and checksums deterministically.
