# External validation on MULTIALLELIC-RECENT

Across 20 multiallelic experiments, MHCflurry presentation leads the individual predictors on all five mean metrics. The three-model average leads on all five filtered means. The clearest filtered gain over MHCflurry presentation is in AP. The primary P@10 comparison remains inconclusive.

These observations do not establish immune responses, tumour specificity or clinical benefit for Yash. The benchmark tests **peptide ordering**. It does not test the proposed reverse-rank sums over regions or their expression multipliers.

## Recompute the reported metrics offline

Run from the repository root with Python 3.11 or 3.12. The first command uses only the standard library. It recomputes all 240 rows and the 12 equal-experiment means from compressed score-group counts. The second also checks every paired comparison, with NumPy installed. Neither contacts a service.

```sh
B=designs/presentation-rank-support/benchmark
python3 "$B/replay.py"
python3 "$B/replay.py" --stats
```

[Per-experiment metrics](per_experiment_metrics.csv) · [Means](mean_metrics.csv) · [Paired comparisons](paired_statistics.csv) · [Counts](overlap_counts.csv) · [Overlap categories](overlap_breakdown.csv)

### Results

Each experiment has the same weight. The first table uses all candidates. The second removes known training-sequence matches and reranks the remaining scores separately within each allele. Values are percentages.

| All candidates | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| Random | 0.973 | 0.947 | 0.947 | 0.947 | 0.947 |
| MHCflurry affinity aggregation | 19.50 | 51.00 | 51.50 | 45.50 | 41.30 |
| NetMHCpan 4.2 EL | 27.36 | 69.25 | 64.12 | 63.19 | 57.44 |
| MUNIS | 32.79 | 73.00 | 72.60 | 68.39 | 63.86 |
| MHCflurry presentation | 34.91 | 79.50 | **79.58** | **75.15** | **70.50** |
| Three-model rank mean | **36.16** | **80.17** | 78.25 | 74.96 | 69.38 |

| Known overlaps removed | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| Random | 0.215 | 0.183 | 0.183 | 0.183 | 0.183 |
| MHCflurry affinity aggregation | 4.14 | 15.00 | 13.00 | 12.50 | 11.10 |
| NetMHCpan 4.2 EL | 10.42 | 38.42 | 35.15 | 31.71 | 27.19 |
| MUNIS | 12.86 | 39.83 | 37.82 | 35.35 | 29.00 |
| MHCflurry presentation | 14.05 | 47.90 | 46.03 | 41.57 | 32.19 |
| Three-model rank mean | **16.31** | **52.70** | **49.43** | **43.65** | **35.48** |

P@10 was the primary comparison. After filtering, presentation exceeded the affinity baseline by 33.03 percentage points (17 wins, 2 ties and 1 loss, Holm-adjusted p = 0.00122). The ensemble exceeded presentation by 3.40 points (10 wins, 4 ties and 6 losses, pointwise 95% interval −1.57 to +8.27, adjusted p = 1.00). The latter comparison is inconclusive. The ensemble's secondary AP gain was 2.26 points (16 wins, interval +1.38 to +3.16, adjusted p = 0.00410). With all candidates, presentation had the higher mean P@10.

### What replay verifies

The [compressed sufficient statistics](positive-blocks.json.gz) store each experiment's candidate and positive counts and, per method, each score group containing a positive. A triple `[a, b, h]` means `a` candidates scored strictly higher, `b` tied here and `h` of those were positives. Gaps encode groups containing only decoys. This preserves the information needed for non-interpolated AP and tie-aware P@K without distributing the 15.36 million raw peptide–allele predictions.

* Each group contributes its share of all positives times cumulative precision at its end to AP. For a cutoff that intersects a tie, count the expected fraction of hits in the slots remaining. Five filtered experiments have fewer than 50 positives. The per-experiment table includes ceilings.
* For a uniform random permutation with P positives among N entries, expected P@K is P/N. Expected AP is `(P − 1 + (N − P) H_N / N) / (N − 1)`, where H_N is the Nth harmonic number.
* Resample 20 paired experiment differences with replacement 20,000 times (NumPy seed 20261211, sorted sample IDs). Report percentile intervals and exact two-sided sign-flip tests. Apply Holm correction jointly across 50 tests. Intervals are pointwise. The unit of comparison is the experiment. Repeated study sources and adaptive method development limit generalization.

Offline replay starts **after** model inference, filtering and ranking. It independently checks the metrics and statistical comparisons. The steps below also let a reviewer regenerate the inputs and rankings.

## Rebuild the cohorts from public data

The reproduction environment used Python 3.12, NumPy 2.5.5, pandas 3.1.2 and SciPy 1.18.1. Keep inference dependencies in separate environments. Obtain these files from their providers and check [SHA-256 digests](sources.sha256). Unpack the MHCflurry and NetMHCpan archives locally.

| Local name | Source |
|---|---|
| Data_S1.csv.gz | [MHCflurry 2.0 supplementary Data S1](https://data.mendeley.com/public-files/datasets/zx3kjzc3yx/files/19c1eded-67da-468a-a3d2-4bc18a778bd3/file_downloaded) |
| el_train.csv | [MUNIS EL training](https://data.mendeley.com/public-files/datasets/5w2zg5jn27/files/81cee1d6-151d-49de-a32c-e8ef13b2e7fb/file_downloaded) |
| models_class1_presentation.20260928.tar.bz2 | [MHCflurry release 2.3.0](https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2) |
| NetMHCpan_train.tar.gz | [NetMHCpan 4.2 training partitions](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/training_data/NetMHCpan_train.tar.gz) |

Place the four downloads and extracted directories under `work/validation`. Adjust the two directory arguments to point directly at the training tables and partition files.

```sh
B=designs/presentation-rank-support/benchmark
W=work/validation
(cd "$W" && sha256sum -c ../../"$B"/sources.sha256)
python3 "$B/prepare.py" "$W/Data_S1.csv.gz" "$W/models" "$W/NetMHCpan_train" "$W/el_train.csv" "$W/prepared"
```

The script selects MULTIALLELIC-RECENT, checks duplicate-label consistency and keeps the first row per experiment and peptide in source order, including the corresponding flanks. The 2,700,700 source rows yield 2,678,188 experiment–peptide entries and 25,309 positives. Repeated HLA alleles are counted once per genotype.

Remove exact peptide matches regardless of allele or training label in any of eight released components. These are MHCflurry affinity and processing with and without flanks, NetMHCpan BA, EL, IEDB and CEDAR across all five partitions, and MUNIS EL. Filtering removes 21,460 positives and 442,211 decoys, leaving 3,849 positives and 2,210,668 decoys. We could not audit the separate MHCflurry presentation-combiner table or fully trace training-study lineage. No claim of complete independence is made. The prevalence change also affects precision.

## Rebuild rankings from prediction matrices

For an independent full rerun, generate new model scores per prepared file. Ignore the older model columns in Data S1. No web jobs start automatically.

1. Use [MHCflurry](https://github.com/openvax/mhcflurry) 2.5.38 with the 2.3.0 presentation release. Request each allele separately with the supplied `n_flank` and `c_flank`. Retain the presentation score and predicted affinity in nM.
2. Use [NetMHCpan 4.2](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/) in peptide-only EL mode under the provider's terms. Retain raw EL scores. The original benchmark used DTU and IEDB. An identical 500-peptide, six-allele pilot matched all 3,000 raw scores but only six percentiles. Do not combine service percentiles.
3. Use [MUNIS at bff4e92](https://github.com/jwohlwend/munis/tree/bff4e92f665631f088617a8e34c143ed1378489e) with all five flanked checkpoints. Use the prepared `left` and `right` columns (nearest five residues on each side, stripping X padding). Average the five sigmoid outputs. Retain exact allele and experiment keys. The original run reused verified MUNIS predictions on these same benchmark rows. The region scores use only predictions generated for this candidate pool.

Write one gzip CSV per experiment, named `00.csv.gz` through `19.csv.gz` in prepared-file order. Each row must have `peptide,allele,ps,net,munis,affinity_nm`. Use one row per peptide and distinct allele. Preserve full precision. The packer aligns by key and rejects missing or duplicated pairs.

```sh
python3 "$B/pack.py" "$W/prepared" "$W/predictions" "$W/matrices"
python3 "$B/from_scores.py" "$W/matrices" "$W/rebuilt.json.gz"
python3 "$B/replay.py" --blocks "$W/rebuilt.json.gz" --stats
```

The comparator transforms each affinity with the [binding-affinity formula from Design #3](../../design-3/methods.md#4-hla-i-prediction-and-25-aa-selection) and sums over distinct alleles. This is only the peptide-level affinity aggregation. For each presentation model rank raw scores in descending order per allele, averaging ties. Take the lowest rank per peptide for individual methods. For the ensemble, first average ranks **on the same allele**, then take the lowest mean. Filtering happens before ranking. Small inference differences across devices and service versions can change near-ties. The last command checks agreement with the recorded experiment results and reports mismatches.
