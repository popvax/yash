# Can we improve on MHCflurry presentation when peptides have no known training match?

The [single-model analysis](https://github.com/somay-jalan/yash/blob/8b35fbd27c8507af6ac4011482c48bfc6236e7da/designs/mhcflurry-presentation/README.md) used MHCflurry presentation to rank candidate peptides. It had the highest mean average precision and precision at 5, 10, 20 and 50 among individual models in both versions of the MULTIALLELIC-RECENT benchmark. My next question is whether combining predictors helps when we remove peptides that appear in the available training data.

## Why the filtered comparison matters

**17.64% of the candidate peptides for Yash (514 of 2,914) had an exact sequence match in the available training data for at least one model.** The other 82.36% had no known match. That makes performance on the filtered benchmark especially relevant.

The [audit](training_overlap.py) includes all training labels and matches sequences regardless of allele. Some training data, including the separate MHCflurry presentation-combiner table, were unavailable. I applied the filter only to the external benchmark and kept all candidate peptides in the region analysis.

## Approach

I combined **MHCflurry presentation, NetMHCpan 4.2 EL and flanked MUNIS**. All three return scores between 0 and 1. I have not established that the same score corresponds to the same likelihood of presentation across models. Averaging ranks gives each model equal weight based on how it orders the candidates.

1. Rank peptides within each HLA allele for each model, highest score first. Ties share their average rank.
2. Average the three ranks **on the same allele**. For example, ranks 2, 5 and 8 on one allele give a mean rank of 5.
3. Take the best (lowest) allele mean for each peptide. This lets one allele support a peptide while requiring the three models to be compared on that allele.
4. Apply the single-model analysis’s region scoring and expression weighting to the new ranks. Each context contributes `3,136 − best mean rank` points. Multiply the winning region's sum by the square root of its expression proxy wherever available.

The [candidate reconstruction](../presentation-rank-support/README.md) uses the same source spans, evidence checks and six HLA alleles as the single-model analysis. The only change to the ranking rule is the average across models.

## Results on 20 MULTIALLELIC-RECENT experiments

Each experiment receives equal weight. Average precision (AP) measures how well the full ranking retrieves observed HLA-I ligands. Precision at K (P@K) measures the fraction of observed ligands in the first K positions.

### Known training overlaps removed

I removed exact training-sequence matches from every method's candidate pool, then recalculated ranks within each allele. The filtered benchmark contains 2,214,517 experiment–peptide pairs, including 3,849 observed ligands.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| MHCflurry presentation | 14.05% | 47.90% | 46.03% | 41.57% | 32.19% |
| NetMHCpan 4.2 EL | 10.42% | 38.42% | 35.15% | 31.71% | 27.19% |
| MUNIS | 12.86% | 39.83% | 37.82% | 35.35% | 29.00% |
| Three-model ensemble | **16.31%** | **52.70%** | **49.43%** | **43.65%** | **35.48%** |

**The ensemble had the highest filtered mean on all five metrics.** The clearest evidence was for AP, which rose from 14.05% to 16.31% (+2.26 percentage points). It improved in 16 of 20 experiments. The paired 95% interval was +1.38 to +3.16 points and the Holm-adjusted p-value was 0.0041.

At the primary cutoff, P@10 rose from 46.03% to 49.43% (+3.40 points). The ensemble won 10 experiments, tied four and lost six. The 95% interval ranged from −1.57 to +8.27 points, so the gain at 10 remains uncertain. None of the four precision gains cleared the 5% significance threshold after adjustment.

### All candidates

The unfiltered benchmark contains 2,678,188 experiment–peptide pairs, including 25,309 observed ligands.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| MHCflurry presentation | 34.91% | 79.50% | **79.58%** | **75.15%** | **70.50%** |
| NetMHCpan 4.2 EL | 27.36% | 69.25% | 64.12% | 63.19% | 57.44% |
| MUNIS | 32.79% | 73.00% | 72.60% | 68.39% | 63.86% |
| Three-model ensemble | **36.16%** | **80.17%** | 78.25% | 74.96% | 69.38% |

With all candidates, the ensemble led on AP and P@5. MHCflurry presentation led on P@10, P@20 and P@50. Filtering removes many observed ligands and changes their prevalence, so the useful comparison is between methods within each table. The [full benchmark](../presentation-rank-support/benchmark/README.md) includes the affinity and random baselines, [per-experiment metrics](../presentation-rank-support/benchmark/per_experiment_metrics.csv) and [paired tests](../presentation-rank-support/benchmark/paired_statistics.csv).

## How did the region rankings change?

Among the 13 paired DNA/RNA regions with expression weights, three changed rank. The table compares [MHCflurry presentation](https://github.com/somay-jalan/yash/blob/8b35fbd27c8507af6ac4011482c48bfc6236e7da/designs/mhcflurry-presentation/tables/regions.tsv) with [the ensemble](tables/regions.tsv) within that group, using unrounded scores for sorting.

| Region | MHCflurry rank | Ensemble rank | MHCflurry weighted score | Ensemble weighted score |
|---|---:|---:|---:|---:|
| RXRA | 8 | 7 | 265,045 | 271,997 |
| PPIC | 9 | 8 | 213,167 | 254,508 |
| TGFBR2 | 7 | 9 | 269,593 | 245,292 |

The other ten paired ranks were unchanged. In the descriptive ordering across all 16 weighted regions used in MHCflurry presentation, the same three moved. RXRA went from 11th to 10th, PPIC from 12th to 11th and TGFBR2 from 10th to 12th. Expression proxies differ by source, so the table above compares only paired variants.

PRAME, NBPF14 and the frameshift fusion have expression weights but no other weighted event in their respective source groups. Eight further regions lack comparable weights and remain unranked. The external benchmark tests peptide retrieval. It does not validate the window sums, expression weights or clinical benefit.

## The cutoff question remains open

**I still have no validated ensemble threshold corresponding to the 500 nM binding-affinity criterion.** An average rank depends on which candidates compete. A high rank alone cannot tell us whether any peptide in a region is likely enough to be presented.

SERPINA1 and CTDSP2 enter both proposals when the original affinity cutoff is removed. The [affinity control](tables/comparison.tsv) also retains them without that cutoff. Choosing a threshold and validating it on independent data remains open.

## Reproduce the work

From the repository root, use Python 3.11 or 3.12. The first two commands verify all six selection tables and the external metrics offline with the standard library. The third checks the paired statistics with NumPy.

```sh
python3 -B designs/presentation-ensemble/run.py
python3 -B designs/presentation-rank-support/benchmark/replay.py
python3 -B designs/presentation-rank-support/benchmark/replay.py --stats
```

[Peptide contexts](tables/peptides.tsv) and [allele-level scores](tables/peptide-hla.tsv) show the inputs to the ranking. The [candidate table](tables/windows.tsv) and [exclusion ledger](tables/excluded.tsv) record the selection decisions.

### Recompute training overlap for the candidate peptides

Obtain the MHCflurry, NetMHCpan and MUNIS training files listed in the [benchmark instructions](../presentation-rank-support/benchmark/README.md#rebuild-the-cohorts-from-public-data). Check their [SHA-256 digests](../presentation-rank-support/benchmark/sources.sha256) and unpack both archives. With the extracted directories and MUNIS CSV under `work/validation`, run the following local scan.

```sh
W=work/validation
python3 -B designs/presentation-ensemble/training_overlap.py "$W/models" "$W/NetMHCpan_train" "$W/el_train.csv"
```

### Reproduce the single-model comparison

The same MHCflurry predictions and inputs are included here. To regenerate the single-model analysis’s single-model tables locally, use a new output directory and compare the result with [the single-model baseline](https://github.com/somay-jalan/yash/blob/8b35fbd27c8507af6ac4011482c48bfc6236e7da/designs/mhcflurry-presentation/tables/regions.tsv).

```sh
python3 -B - <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, "designs/presentation-rank-support")
from rerank import compute
out = Path("work/single-model-replay")
out.mkdir(parents=True, exist_ok=False)
for name, data in compute(Path("designs/presentation-ensemble"), ensemble=False).items():
    (out / name).write_bytes(data)
PY
```

Join the two region tables by `event` and compare `window`, `sequence` and `within_source_rank`. For the descriptive cross-source ordering, sort the nonempty `weighted_points` values in descending numeric order separately for each method.

## Fresh inference

First follow the [input and MHCflurry instructions](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference). The saved case predictions were generated specifically for this candidate pool. Replay uses those files. A new inference run can differ slightly by platform or service version.

### NetMHCpan 4.2 EL

The [raw EL scores](net.csv.gz) came from six fresh IEDB Next-Gen requests, five of 500 peptides and one of 414. One sequence receives one score for each allele regardless of flanks, giving 17,484 rows. Generate the request bodies offline.

```sh
E=designs/presentation-ensemble
W=work/selection-run
python3 "$E/iedb_requests.py" "$W"
```

For external inference, review the six JSON files and follow the [provider's terms](https://nextgen-tools.iedb.org/) for human-derived data. Each request contains only peptide sequences and allele names. No included script submits data. Submit each body sequentially to `POST https://api-nextgen-tools.iedb.org/api/v1/pipeline`. For each returned `result_id`, retrieve `GET https://api-nextgen-tools.iedb.org/api/v1/results/{result_id}` until complete. Save the JSON responses in matching batch order. The importer checks complete peptides and unique keys and extracts `netmhcpan_el-4.2_score`. Service percentiles are ignored.

```sh
python3 "$E/import_iedb.py" "$W" "$W/result-0.json" "$W/result-1.json" "$W/result-2.json" "$W/result-3.json" "$W/result-4.json" "$W/result-5.json"
```

### MUNIS

The [MUNIS scores](munis.csv.gz) average the sigmoid outputs from five [flanked checkpoints](https://github.com/jwohlwend/munis/tree/bff4e92f665631f088617a8e34c143ed1378489e/models/flanks). Nearest-five-residue flanks reduce the input to 2,982 combinations and 17,892 allele rows. The [runner](score_munis.py) checks the [checkpoint digests](weights.sha256) before loading trusted Lightning checkpoints with pickle support. It runs the upstream forward pass in float32 with TF32 disabled. Use a separate Python 3.12 environment. The recorded run used PyTorch 2.8.0+cu129 on an NVIDIA RTX PRO 4000 Blackwell with batch size 192. Use a compatible PyTorch build for your hardware and change the device to cpu if needed.

```sh
E=designs/presentation-ensemble
W=work/selection-run
M="$W/munis"
git clone https://github.com/jwohlwend/munis.git "$M"
git -C "$M" checkout --detach bff4e92f665631f088617a8e34c143ed1378489e
python3 -m venv "$W/munis-env"
P="$W/munis-env/bin/python"
"$P" -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cu129
"$P" -m pip install fair-esm==2.0.0 pytorch-lightning==2.0.2 torchmetrics==1.4.0 'setuptools<81' scikit-learn
"$P" "$E/score_munis.py" "$M" "$W" --device cuda --batch 192 --cache "$W/cache"
```

The upstream library can download the [ESM-2 backbone](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t6_8M_UR50D.pt) and [contact regression](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t6_8M_UR50D-contact-regression.pt). The cached SHA-256 values were `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928` and `8f7a4557d57713b97ba0e484303007efb7230d25299c0ac47a0a1b12a87bbb9d`, respectively.

We verified all five files against the input order and reproduced their float32 mean exactly. On 32 evenly spaced rows the largest absolute CPU/GPU difference was 1.85 × 10⁻⁶ in a single fold and 3.28 × 10⁻⁷ in the mean. To repeat the CPU control, add `--sample` and use `--device cpu`. The runner writes separate control files.

Use a new output directory for a fresh run. Compare its regions and windows to the checked-in tables.

```sh
python3 -B designs/presentation-ensemble/run.py --fresh work/selection-run --output work/presentation-ensemble-fresh
diff -u designs/presentation-ensemble/tables/regions.tsv work/presentation-ensemble-fresh/regions.tsv
```
