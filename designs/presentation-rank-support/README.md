# Selecting regions from the published source contexts

Both scoring methods use [Design #4](../design-4/README.md) as the reference for comparing the final sequences. The implementation starts with source contexts and the available evidence audits at [d3ccd53](https://github.com/popvax/yash/tree/d3ccd53176a3ccce14ab2a63382c3f766a794800). It reads the final 22-row list for comparison only after choosing windows. This is a bounded reconstruction of the selection step. Earlier discovery and the choice of which transcripts received detailed review can still reflect historical binding predictions.

## Candidate reconstruction

[The input builder](candidates.py) enumerates 3,317 windows. The evidence and hydropathy checks leave 3,301 for scoring.

| Source | Enumerated | Scored | Retained events | Scope |
|---|---:|---:|---:|---|
| Paired DNA/RNA | 262 | 246 | 15 | 17 primary contexts. FES is too short. Seven KCTD19 windows lack coding-strand support and nine SERPINA1 windows fail hydropathy. |
| Plasma | 125 | 125 | 5 | Reference-derived Guardant variants of uncertain significance. AR has borderline normal coverage. |
| Splice | 1 | 1 | 1 | NBPF14 passes the detailed read audit. Use its 12 primary, screened targets. |
| Cancer-testis antigen | 2,883 | 2,883 | 1 | Nine PRAME contexts within the recorded tissue and transcript review. |
| Fusion | 46 | 46 | 2 | 45 alternative starts in the frameshift tail plus the recorded fixed in-frame driver junction. |

The [splice and CTA audits](../design-3-read-audit/outputs/) cover five candidates each. Four from each group fail the corresponding review. Only the already audited splice window and the reviewed CTA gene enter this analysis. The archived RNA windows permit reconstruction of contiguous source spans. We use their sequences, coordinates, identifiers and expression, ignoring their binding scores. This restores ten PRAME and seven frameshift starts missing from that export. We cannot recover transcripts outside those spans. No reads were realigned.

Each candidate contributes 8–11-mers overlapping the source target. Junctions of zero width require residues on both sides. We preserve the relevant recorded reference and patient-normal exclusions. For the reconstructed spans we also scan fusion targets against Ensembl release 103 and the archived patient-normal contexts. For the intentional self antigen PRAME we allow a PRAME match and reject matches to other genes in the additional reference scan. This conservative choice need not reproduce a broader historical CTA exemption. The repository's [hydropathy screen](../../src/yash_vaccine/hydrophobicity.py) excludes any window with a 19-residue mean above 1.6. Here the screen applies to competing windows before scoring. The original pool screen acts on nominated regions. The separate evidence ledger includes failures that never yielded a window.

## Ranking and controls

The common pool has **2,914 distinct peptide sequences and 3,136 distinct peptide plus flank combinations**. Each combination contains the available source sequence up to 15 residues on either side, without artificial padding. Overlapping windows reuse identical combinations. There are 222 sequences with two contexts. The rank denominator is therefore 3,136. We rank across the entire eligible pool on each of [six HLA-I alleles](../../data/hla/class-I.tsv). Shorter-context predictors reuse their scores for identical inputs and receive tied ranks when expanded onto this pool.

1. Sort each model's scores from high to low separately for each allele. Ranks start at one. Ties receive their mean rank.
2. Average the model ranks for the **same allele**, then take the smallest of the six values. With one model this is its own best rank. Subtract that rank from 3,136. There is no second ranking step.
3. Sum those points over eligible targets in each window. Retain the highest sum for each event without an affinity or presentation cutoff and without a fixed event quota. For mutation ties prefer the most centered target, then context and numeric start. Other ties use the window identifier.
4. Multiply the chosen sum by the square root of the recorded expression proxy where available. The value is constant within an event. For paired variants it is the supplied gene measurement times the RNA alternate fraction. Keep missing values blank for TJP2, H2BC12, the five plasma events and the in-frame junction. Report ranks only inside sources with multiple weighted events. Thirteen paired variants are comparable.

[The scoring code](rerank.py) also computes a matched binding-affinity (BA) control on exactly the same pool, using the affinity returned by the fresh MHCflurry call. It sums the [binding-affinity contribution defined in Design #3](../design-3/methods.md#4-hla-i-prediction-and-25-aa-selection) across alleles and then across targets. The control selects its own best window without a gate. A separate column flags whether that paired control window has any affinity at or below 500 nM. This isolates the effect of changing admission from the effect of changing scores. BA never determines a presentation winner.

The ensemble has no validated equivalent of the 500 nM admission cutoff. The optional flag `below_ps_reference` compares a window's maximum raw MHCflurry presentation score with 0.24936537777925172. In the pooled overlap-filtered [external benchmark](benchmark/README.md), this retained the same count as minimum affinity ≤500 nM, 155,782 of 2,214,517 candidates. The two rules recovered 2,440 and 2,330 of 3,849 observed ligands, respectively. Run `python3 designs/presentation-rank-support/benchmark/matched_cutoff.py PATH_TO_MATRICES` after the benchmark packing step. Equal counts do not establish biological equivalence. This flag has no effect on selection.

## Reproduce the inputs and fresh MHCflurry inference

From the repository root use Python 3.12 and a new workspace. For offline replay use the method's run.py instead. The [input manifest](checksums.sha256) records the repository evidence and [fresh predictions](flurry.csv.gz). To independently regenerate [the extra self hits](self-hits.json), download the [Ensembl FASTA](https://ftp.ensembl.org/pub/release-103/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz) and supply `--reference PATH_TO_FASTA_GZ` to candidates.py. The script checks SHA-256 `f8df3d7cfc85718e9161579bd9168a3598547ee50022b5e1c272ed66293f0505`. Compare the generated file with `cmp "$W/self-hits.json" "$S/self-hits.json"`.

```sh
S=designs/presentation-rank-support
W=work/selection-run
python3 -B "$S/candidates.py" . "$W"
python3 -m venv "$W/flurry-env"
"$W/flurry-env/bin/python" -m pip install mhcflurry==2.5.38
archive=models_class1_presentation.20260928.tar.bz2
curl -fL "https://github.com/openvax/mhcflurry/releases/download/2.3.0/$archive" -o "$W/$archive"
grep -F "  $archive" "$S/benchmark/sources.sha256" | (cd "$W" && sha256sum -c -)
tar -xjf "$W/$archive" -C "$W"
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 "$W/flurry-env/bin/python" "$S/infer_flurry.py" "$W/models" "$W/flurry-input.csv" "$W/flurry.csv"
```

MHCflurry 2.5.38 with the 2.3.0 presentation bundle scores each allele separately, yielding 18,816 rows. Continue with the method README. The benchmark has its own data, overlap masks and [reproduction steps](benchmark/README.md). No benchmark predictions enter the case ranking.
