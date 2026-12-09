# Design #3 Read-Level, CTA Expression/Safety, and HLA-I LOH Audit

**Scope:** Independent, read-only computational audit of lead [Design #3](../design-3/README.md) (`30` antigen regions, `885 aa`). This directory modifies no recorded designs, predictions, or shared evidence and does not propose an assembled construct.

## Questions

1. **Splice `reference-join` gate integrity (`AG19–AG23`):** Does Design #3's new full-window reference-join identity filter (`tools/rna_evidence/normal_peptides.py` / `window-evidence.json.gz`) catch extra **indels** in `genomic_positions_0based`, and what do the underlying alignments in `RNA_TN25-112103.bam`, `DNA_TN25-112103.bam`, and `normal.recal.bam` show for all five selected splice regions?
2. **CTA/self expression & normal-tissue safety (`AG24–AG28`):** Do the five selected CTA/self regions (`PRAME`, `SPATA31A6`, `LRRC36`, `YBX2`, `TEKT5`) show spliced, coding-strand mRNA expression above FFPE genomic-DNA (gDNA) background in `RNA_TN25-112103.bam`, and what does GTEx v10 report for their healthy-tissue expression?
3. **Somatic HLA-I LOH (open question from PR #9):** Are all six germline class-I HLA alleles (`A*01:01`, `A*33:03`, `B*08:01`, `B*15:08`, `C*01:02`, `C*07:02`) retained in tumor DNA and expressed in tumor RNA in the January 2025 biopsy?
4. **Paired-DNA/RNA mutation strand & coordinate-deduplication check (`AG01–AG12`, `AG18`):** Because `RNA_TN25-112103.bam` carries no BAM duplicate flags (`0x400`), how many unique coordinate-deduplicated coding-strand molecules support each of the 13 paired somatic mutations?

---

## Key Findings

### 1. Multi-jump (`2D` indel) bug in Design #3's `reference-join` gate — `AG20 (HLA-B)` reverts to wild-type `HLA-C*01:02`

- **Code mechanism:** `data/shared-rna/splicing/sequence-screen/window-evidence.json.gz` (gated by `tools/rna_evidence/normal_peptides.py`) translates GRCh38 bases at each recorded coordinate in `genomic_positions_0based`, which checks nucleotide substitutions but does **not** verify that `genomic_positions_0based` contains only a single discontinuity (the nominated splice join).
- **Pool-wide scope:** **89 of the 167** passing splice windows (`53.3%`) in `data/shared-rna/splicing/junction-only/all-windows.tsv.gz` contain `>1` non-contiguous genomic jump (`F5`: 46, `MUC5B`: 17, `MUC5AC`: 16, `HLA-B`: 10). See [`outputs/splice-multi-jump-audit.tsv`](outputs/splice-multi-jump-audit.tsv).
- **Impact on Design #3 `AG20` (`HLA-B`, `RNA_SPLICE_de2328085e66ea5701c0`, `chr6:31271142-31356237(-)`):**
  - `genomic_positions_0based` contains **two** jumps: an extra 2-bp deletion (`31356243 → 31356240`, delta `-3`, `2D` of `AG` at `chr6:31356241–31356242`) at window nt index 29, followed 5 nt later by the 85,094-bp jump (`31356236 → 31271141`, delta `-85095`) from `HLA-B` exon 3 to `HLA-C` exon 3 (`CT-AC`, non-canonical on `-` strand).
  - **Counterfactual verified against GRCh38 & IMGT/HLA (`C*01:02:01:01`):** Translating GRCh38 across `chr6:31271142–31356237(-)` *without* the extra `2D` deletion yields `EAAREAEQRRAYLEGTCVEWLRRYL`, which is a **100% nucleotide and amino-acid exact match to Yash's own germline `HLA-C*01:02:01:01`** (**0 nonself peptides**).
  - In `RNA_TN25-112103.bam`, **699 reads (363 fragments)** carry `85094N` *without* `2D` (STAR cross-aligning normal unspliced `HLA-C*01:02` between GRCh38 `HLA-B*07:02` and `HLA-C*07:02`), whereas only **6 reads (3 fragment names → 2 unique molecules)** carry `85094N + 2D` (`4:2519:23493:32690` and `4:2519:24641:32737` share identical coordinates/CIGAR `44M85094N5M2D87M` and sit `1,149 px` apart on NovaSeq tile `4:2519`).
  - Exact 22-bp substring search (`GAGCAGCGGAGCCTACCTGGAG`) across `HLA-B` + `HLA-C` exon 3 finds **`0 / 598` WT-hit reads** (`6,316` scanned) in `DNA_TN25-112103.bam` and **`0 / 22` WT-hit reads** (`427` scanned) in `normal.recal.bam`. See [`outputs/hla-b-ag20-counterfactual.json`](outputs/hla-b-ag20-counterfactual.json).

### 2. Read-level BAM audit of all 5 Design #3 splice regions (`AG19–AG23`)

`RNA_TN25-112103.bam` carries no BAM duplicate flags (`0` flagged across all recorded splice reads), and four of five regions have `motif_agrees_with_gene = False`:

| Antigen | Gene | Coordinates | Motif (gene strand) | Recorded Full-Window Frags → Unique Molecules | Key BAM / Biopsy Evidence |
|---|---|---|---|---:|---|
| **AG19** | `F5` | `chr1:169541117-169541199(-)` | `CT-AC` (invalid) | `2 → 2` | 81-bp (`3×27 bp`) intra-exonic gap in Factor V B-domain tandem repeats; 1/2 fragments carries two gaps (`12M108N42M81N70M`); `0` matching deletions in tumor/normal DNA. GTEx v10 `F5` is **29.83 TPM in normal liver vs 0.38 TPM in pancreas (78×)** in a liver core biopsy with strong hepatocyte markers (`SERPINA1=1660`, `ALB=254`, `APOB=153`, `FGG=151`). |
| **AG20** | `HLA-B` | `chr6:31271142-31356237(-)` | `CT-AC` (invalid) | `3 → 2` (`1,149 px` optical dup) | **Filter bug (`2` genomic jumps):** STAR cross-alignment of germline `HLA-C*01:02` + `2D` deletion in 2/365 fragments (`0` in tumor/normal DNA); without `2D`, 100% wild-type `HLA-C*01:02`. |
| **AG21** | `HSF1` | `chr8:144313640-144313717(+)` | `CT-GC` (invalid) | `2 → 2` | **Contradictory poly-C failure mates:** In **2/2 recorded fragments** (and **16/17** total `76N` fragments in the BAM), the R2 mate lacks `76N`, aligns straight into the gap, and collapses into a `10+`-nt poly-C tail (`CCCCCCCC...`); R1 carries `nM=10` and `37–39S` soft-clips across a GC-rich intronic repeat (`0` matching 76-bp DNA deletions). |
| **AG22** | `NBPF14` | `chr1:148586249-148592547(-)` | `GT-AG` (valid) | `6 → 4` (`3` exp / `1` opp) | Only canonical motif of the five, but 2/4 unique molecules carry `14–23S` soft-clipped adapter/chimeric tails inside the hyper-paralogous chr1q21.1 Olduvai repeat family. |
| **AG23** | `KMT2D` | `chr12:49051335-49051363(-)` | `CT-GC` (invalid) | `3 → 1` (all 3 identical!) | **Single unique molecule:** All 3 recorded full-window fragments share identical `pos=49051214`, `end=49051382`, `CIGAR=121M27N20M`, `tlen=168`, and 141-bp sequence (two are `62.3 px` apart on lane 2 tile 1134). Non-canonical 27-bp gap in a 27-bp proline repeat (`READ_END_BIAS` already noted; `0` exact-coordinate 27-bp deletions in tumor/normal DNA). |

Full table: [`outputs/splice-top5-read-audit.tsv`](outputs/splice-top5-read-audit.tsv).

### 3. FFPE gDNA-contamination & GTEx v10 normal-tissue safety audit of the 5 CTAs (`AG24–AG28`)

In hybrid-capture FFPE RNA-seq, residual double-stranded gDNA yields ~50/50 sense/antisense exonic reads, near-zero canonical exon–exon spliced reads, and unspliced reads crossing exon–intron boundaries:

- **`PRAME` (`AG24`) — corroborated tumor mRNA:** `69.4%` sense (`118/170`, one-sided binomial $p = 2.25 \times 10^{-7}$), `9` unique canonical spliced fragments (`12` reads), `0` multimappers, Caris 92nd percentile in PDAC, and testis-restricted in GTEx v10 males (top non-testis male tissue: adrenal `2.41` TPM, kidney `0.88` TPM).
- **`YBX2` (`AG27`) — unexpressed (gDNA/antisense) AND normal GI/thyroid safety flag:** `39.7%` sense (`48` sense vs `73` antisense; `46` vs `74` even outside the 3′ `SLC2A4` overlap), only `1` canonical spliced fragment across 9 exons vs `33` unspliced exon–intron boundary reads, and `0` spliced reads over the selected 25-aa window (`6` sense, `28` antisense of which `26` are multimappers). In **GTEx v10**, `YBX2` is **not** testis-only (contradicting LENS's `cta_normal_tissue_names = "testis"`): **Colon Transverse `22.89` TPM, Small Intestine `13.27` TPM, Thyroid `8.11` TPM, Minor Salivary Gland `7.60` TPM, Esophagus Muscularis `7.30` TPM, Adipose `7.09` TPM** (HPA also classifies `YBX2` RNA distribution as *"Detected in many"*).
- **`SPATA31A6` (`AG25`) — weak/gDNA + multimapping:** `57.3%` sense (`268/468`), `0` canonical spliced fragments across 4 exons (caveat: exon 4 is `3,877 bp`, though `55` unspliced reads cross exon–intron boundaries), `59%` multimappers (`276/468`), and only **`1` uniquely mapped (`NH=1`) sense read** covering the selected 25-aa window (`0` spliced).
- **`LRRC36` (`AG26`) — weak/gDNA + normal lung expression:** `61.0%` sense (`47/77`), only `1` canonical spliced fragment across 14 exons (`17` unspliced boundary reads), `3` sense reads (`1` spliced) over the 25-aa window; GTEx v10 **Lung `4.67` TPM**, Pituitary `1.72` TPM.
- **`TEKT5` (`AG28`) — indistinguishable from 50/50 gDNA:** `51.2%` sense (`44/86`, $p = 0.457$), only `1` canonical spliced fragment across 7 exons, `4` sense / `4` antisense / `0` spliced reads over the 25-aa window.

Full table including 4 expressed positive controls (`KLF5`, `CDH1`, `SF1`, `PPIC`: `89.9%–98.6%` sense) and 6 silent testis-only negative controls (`PRM1`, `PRM2`, `TNP1`, `DDX4`, `SYCP1`, `CTAG1B`): [`outputs/cta-gdna-and-gtex-audit.tsv`](outputs/cta-gdna-and-gtex-audit.tsv).

### 4. HLA-I LOH quantification (no somatic LOH in Jan 2025 biopsy)

Using `387–577` allele-unique diagnostic 25-mers per allele from IMGT/HLA across `normal.recal.bam`, `DNA_TN25-112103.bam`, and `RNA_TN25-112103.bam`, allele-1 fractions remain balanced between matched-normal WBC DNA and Jan 2025 tumor DNA (`HLA-A`: `0.542 → 0.513`; `HLA-B`: `0.549 → 0.547`; `HLA-C`: `0.424 → 0.498`), and all six class-I alleles are robustly expressed in tumor RNA. See [`outputs/hla-loh-audit.tsv`](outputs/hla-loh-audit.tsv). This does not rule out acquired HLA LOH in later (Oct 2025) progressing lesions.

### 5. Paired-DNA/RNA mutation RNA strand & deduplication check (`AG01–AG12`, `AG18`)

See [`outputs/paired-mutation-rna-audit.tsv`](outputs/paired-mutation-rna-audit.tsv). Confirms `H2BC12` (`AG18`) is `-`-strand coding (`11/12` unique coding-strand ALT molecules), independently corroborates PR #9's `KCTD19` (`AG08`) finding (`0` coding-strand vs `2` opposite-strand ALT fragments), notes `AQP3` (`AG03`) has `2` ALT RNA fragments that collapse to `1` unique coding-strand molecule (exact PCR duplicates), and `SYT12` (`AG12`) has `1` coding-strand + `1` opposite-strand ALT fragment.

---

## Reproduce

### Offline verification (Python 3.11+ stdlib only, no downloads)

```sh
python designs/design-3-read-audit/run.py --verify
# Or regenerate offline tables into a scratch directory:
python designs/design-3-read-audit/run.py --offline --output work/design-3-read-audit-offline
```

### Full online reproduction (remote BAM range requests + Ensembl + IMGT/HLA + GTEx v10)

```sh
pip install -r designs/design-3-read-audit/requirements.txt
python designs/design-3-read-audit/run.py --full --output work/design-3-read-audit-full
```

## Limitations & Scope

- These are computational read-level and public-atlas audits; they do not measure actual tumor protein translation, HLA ligandome presentation, or T-cell immunogenicity.
- GTEx v10 measures healthy-tissue bulk mRNA rather than MHC-I surface peptide presentation; HPA IHC did not detect `YBX2` protein outside testis, though single-antibody IHC sensitivity is limited and GTEx/HPA RNA both show substantial GI/thyroid transcription.
- HLA-I LOH and CTA expression measurements reflect the January 2025 liver core biopsy and cannot measure subsequent tumor evolution in progressing lung or peritoneal lesions.
