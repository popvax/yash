# Does replacing binding affinity with MHCflurry presentation change the ranking of Design #4 regions?

## Why use presentation for this task?

I want to prioritize peptides that cells display on HLA class I. Binding affinity (BA) describes one step in that process. Antigen processing also affects which peptides are available to bind. [MHCflurry's presentation model](https://pubmed.ncbi.nlm.nih.gov/32711842/) combines predicted binding with a processing score that uses the peptide and its surrounding sequence.

I compared the methods on **20 MULTIALLELIC-RECENT experiments** from [MHCflurry 2.0 Data S1](https://data.mendeley.com/public-files/datasets/zx3kjzc3yx/files/19c1eded-67da-468a-a3d2-4bc18a778bd3/file_downloaded). Each sample expresses several HLA alleles. Mass spectrometry identified the observed ligands, so the benchmark measures how well each method ranks those peptides ahead of decoys. Average precision (AP) summarizes retrieval across the ranking. Precision at K (P@K) measures the fraction of observed ligands among the first K predictions. Each experiment contributes equally to the means below.

### Unfiltered candidates

The unfiltered set contains **2,678,188 experiment–peptide pairs**, including **25,309 observed ligands**.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| Random selection | 0.97% | 0.95% | 0.95% | 0.95% | 0.95% |
| MHCflurry BA (sum of transformed affinities across alleles) | 19.50% | 51.00% | 51.50% | 45.50% | 41.30% |
| NetMHCpan 4.2 EL | 27.36% | 69.25% | 64.12% | 63.19% | 57.44% |
| MUNIS | 32.79% | 73.00% | 72.60% | 68.39% | 63.86% |
| **MHCflurry presentation** | **34.91%** | **79.50%** | **79.58%** | **75.15%** | **70.50%** |

### Known training overlaps removed

I removed a peptide from every method's pool if its exact sequence appeared in any audited training set, regardless of HLA allele or label. I then recalculated ranks within each allele. That left **2,214,517 pairs**, including **3,849 observed ligands**. The separate MHCflurry presentation-combiner training table was unavailable, so some overlap may remain. Filtering also lowers the fraction of positives. Compare methods within each table.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| Random selection | 0.22% | 0.18% | 0.18% | 0.18% | 0.18% |
| MHCflurry BA (sum of transformed affinities across alleles) | 4.14% | 15.00% | 13.00% | 12.50% | 11.10% |
| NetMHCpan 4.2 EL | 10.42% | 38.42% | 35.15% | 31.71% | 27.19% |
| MUNIS | 12.86% | 39.83% | 37.82% | 35.35% | 29.00% |
| **MHCflurry presentation** | **14.05%** | **47.90%** | **46.03%** | **41.57%** | **32.19%** |

**I chose MHCflurry presentation because it had the highest mean AP and precision at every reported cutoff among the individual predictors in both tables.** At the primary cutoff of 10, it improved on the binding-affinity baseline by **28.08 percentage points** before filtering and **33.03 points** after filtering. It beat BA in 17 of 20 filtered experiments, tied in two and lost in one (Holm-adjusted p = 0.00122). On that same filtered comparison, P@10 was 46.03% for MHCflurry presentation, 37.82% for MUNIS and 35.15% for NetMHCpan EL.

The [benchmark methods and results](../presentation-rank-support/benchmark/README.md) compare complete ranking rules. BA sums transformed affinities across alleles, while the presentation predictors use the best allele rank. Both the predictor and the way alleles are combined change. The benchmark supports the peptide-ranking choice.

## How I scored the Design #4 candidates

The benchmark used the same within-allele ranking and best-allele rule described below.

I reconstructed 3,317 candidate windows from the published source sequences and audits. After the evidence and hydropathy checks, 3,301 windows remained. I chose the winning windows before comparing them with the 22 published regions. The [reconstruction notes](../presentation-rank-support/README.md) describe the limits of the available RNA spans and earlier splice and cancer-testis antigen reviews.

1. **Rank within each allele.** I ran MHCflurry 2.5.38 with the 2.3.0 presentation bundle on 2,914 peptide sequences. Keeping distinct source flanks gives 3,136 peptide contexts and 18,816 predictions across six alleles. For each allele, the highest presentation score gets rank 1. Ties share their average rank.
2. **Use the best allele.** A peptide can be presented by any one of the six alleles. I take its lowest numerical rank and calculate `points = 3,136 − best rank`. A context ranked first on one allele contributes 3,135 points even if it ranks poorly on the others.
3. **Choose a window per event.** I sum the points for eligible 8–11-residue targets in each 25-residue window and keep the highest sum for that event. Every eligible event contributes a window in this analysis.
4. **Apply expression.** The final score is `window points × √(expression proxy)`. For paired variants, the proxy is the supplied gene expression value times the RNA alternate fraction. The weight is constant across an event's competing windows, so it changes the ordering between events.

To isolate changes in ranking, I also let the [BA control](tables/comparison.tsv) choose its own windows from the same pool, with the same expression weights and no admission cutoff. I recalculated the BA ranks below for this comparison. The published Design #4 list serves as the reference for which events and sequences changed.

## How the final ranking changed

**Of the 16 regions with expression weights, 14 changed position.** SERPINA1 moved from 14th to 1st and PLEC from 13th to 6th. The two methods agreed on the last two positions, SYT12 and CTDSP2.

### All 16 regions with expression weights

For an overview across sources, I sorted the 16 available values of `weighted_points` and `weighted_ba` separately, highest first. These positions are descriptive because the expression measurements differ by source. Restricting the comparison to the 13 weighted paired DNA/RNA regions, 11 changed [within-source rank](tables/comparison.tsv). Scores are rounded for display after sorting.

| Presentation rank | BA rank | Region | Source | Window points | Expression proxy | Final presentation score |
|---:|---:|---|---|---:|---:|---:|
| 1 | 14 | SERPINA1 | Paired DNA/RNA | 63,814 | 702.65 | 1,691,558 |
| 2 | 1 | KLF5 | Paired DNA/RNA | 82,171 | 335.49 | 1,505,083 |
| 3 | 8 | HSPG2 | Paired DNA/RNA | 93,025 | 93.12 | 897,676 |
| 4 | 2 | PRAME | Cancer-testis antigen | 172,412 | 17.01 | 711,173 |
| 5 | 3 | SF1 | Paired DNA/RNA | 84,810 | 50.09 | 600,210 |
| 6 | 13 | PLEC | Paired DNA/RNA | 74,500 | 46.14 | 506,068 |
| 7 | 6 | CDH1–NRG1 (frameshift) | Fusion | 156,115 | 7.96 | 440,354 |
| 8 | 4 | NBPF14 | Splice | 29,189 | 133.82 | 337,662 |
| 9 | 5 | AQP3 | Paired DNA/RNA | 96,653 | 9.82 | 302,848 |
| 10 | 9 | TGFBR2 | Paired DNA/RNA | 56,213 | 23.00 | 269,593 |
| 11 | 7 | RXRA | Paired DNA/RNA | 74,658 | 12.60 | 265,045 |
| 12 | 10 | PPIC | Paired DNA/RNA | 53,282 | 16.01 | 213,167 |
| 13 | 11 | VPS11 | Paired DNA/RNA | 75,092 | 4.78 | 164,180 |
| 14 | 12 | ARHGAP40 | Paired DNA/RNA | 87,988 | 2.82 | 147,814 |
| 15 | 15 | SYT12 | Paired DNA/RNA | 60,969 | 1.98 | 85,801 |
| 16 | 16 | CTDSP2 | Paired DNA/RNA | 38,976 | 3.13 | 68,939 |

### Eight regions without expression weights

These [regions](tables/regions.tsv) remain in the analysis. Their final scores and ranks are undefined. Assigning zero would incorrectly put them at the bottom. The values below are unweighted sums.

| Region | Source | Window points before expression |
|---|---|---:|
| H2BC12 | Paired DNA/RNA | 76,406 |
| TJP2 | Paired DNA/RNA | 74,346 |
| AR | Plasma | 83,641 |
| DHX36 | Plasma | 86,743 |
| ERBB4 | Plasma | 101,315 |
| KMT2D | Plasma | 70,670 |
| RAF1 | Plasma | 72,489 |
| CDH1–NRG1 (in-frame) | Fusion | 46,810 |

### Which windows changed?

All 22 published events remain, and 21 retain the same sequence. The CDH1–NRG1 frameshift window moves from zero-based start 511 to 543. Its sum rises from 133,930 to 156,115 as the target count increases from 52 to 66, even though mean points per target fall from 2,576 to 2,365. Summing points can favor windows with more eligible peptides. The in-frame fusion stays fixed.

## Issues to sort

### What cutoff should replace 500 nM?

**I have not established a presentation cutoff equivalent to the 500 nM binding criterion.** Affinity has physical units. A presentation score combines several signals, and a rank also depends on the candidate pool. This draft therefore uses no score cutoff. Choosing and validating a threshold remains open.

SERPINA1 and CTDSP2 enter under both scoring rules when the affinity cutoff is removed. Their inclusion follows from that choice. SERPINA1 illustrates the risk of relying on the final rank alone. Its maximum presentation score is only 0.1111, yet its expression proxy of 702.65 puts it first. Its [S22Y variant](../community-hxrdxkxvxd/references/serpina1-signal-receipt.json) lies in the cleaved signal peptide. CTDSP2's maximum presentation score is 0.0379.

Matching the number of peptides admitted by the BA rule is a useful sensitivity check, but it cannot establish which peptides to admit. A future analysis should choose a threshold on separate development data and test how many observed ligands it retains and how many decoys it admits on independent experiments.

## Reproduce the analysis

Run from the repository root using Python 3.11 or 3.12. The first two commands use only the standard library and work offline. The third adds paired statistics with NumPy. The selection replay checks input and score hashes, reconstructs the candidates, selects winners, then compares all six outputs byte for byte.

```sh
python3 -B designs/mhcflurry-presentation/run.py
python3 -B designs/presentation-rank-support/benchmark/replay.py
python3 -B designs/presentation-rank-support/benchmark/replay.py --stats
```

* [Regions](tables/regions.tsv) and [controls](tables/comparison.tsv) show membership, sequences, expression weights, ranks and the matched affinity comparison.
* The [window table](tables/windows.tsv) shows each start, its target IDs and the selection decision. The [evidence ledger](tables/excluded.tsv) includes candidates with no usable window.
* The [peptide context table](tables/peptides.tsv) lists flanks, tied best alleles and points. The [peptide–HLA table](tables/peptide-hla.tsv) lists all 18,816 comparisons. Join by query ID because some peptides occur with different source flanks.

### Fresh inference

First follow the [input and MHCflurry instructions](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference). The saved case predictions were generated specifically for this candidate pool. Replay uses those files. A new inference run can differ slightly by platform or service version.

Use a new output directory for a fresh run. Compare its regions and windows to the checked-in tables.

```sh
python3 -B designs/mhcflurry-presentation/run.py --fresh work/selection-run --output work/mhcflurry-presentation-fresh
diff -u designs/mhcflurry-presentation/tables/regions.tsv work/mhcflurry-presentation-fresh/regions.tsv
```
