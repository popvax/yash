# Designs and independent analyses

| Design | DNA evidence | Regions | Protein | Status |
|---|---|---:|---:|---|
| [design-4/](design-4/README.md) | Paired tumour and matched-normal white-blood-cell DNA + Guardant plasma VUSs + PR #8/#9/#12 read/safety gates | 22 | 673 aa | Lead |
| [design-3/](design-3/README.md) | Paired tumour and matched-normal white-blood-cell DNA + Guardant plasma VUS additions | 30 | 885 aa | Design #3, retained for comparison |
| [design-2/](design-2/README.md) | Paired tumour and matched-normal white-blood-cell DNA | 24 | 724 aa | Design #2, retained for comparison |
| [initial/](initial/README.md) | Tumour-only, without matched-normal DNA | 29 | 852 aa | Design #1, retained for comparison |

All four recorded designs include every region passing their documented
eligibility and construct-compatibility gates. Each contains its own methods,
selected antigens, sequences, evidence and reproduction instructions. PolyA remains
unspecified across all designs; none assigns a complete RNA/template length.

## Community designs and audits

| Directory | Contribution | Source |
|---|---|---|
| [allele-calibration/](allele-calibration/README.md) | Offline audit of Design #3's per-allele nM offset, HLA-C concentration and single-allele dependence (used in Design #4) | PR #8 |
| [community-hxrdxkxvxd/](community-hxrdxkxvxd/README.md) | Independent 16-region core + 15-region strand-strict alternative construct and safety/DAI audit (`KCTD19` strand & `TJP2` rescue used in Design #4) | PR #9 |
| [design-3-read-audit/](design-3-read-audit/README.md) | Read-level splice multi-jump, CTA gDNA/GTEx v10, HLA-I LOH and mutation deduplication audit of Design #3 (used in Design #4) | PR #12 |

```sh
python designs/design-4/verify_results.py
python designs/design-4/run.py --replay --output work/design-4-replay
yash-vaccine verify
yash-vaccine reproduce --output work/design-3-replay
yash-vaccine init my-candidate
```

The default verification/replay target is Design #3. Explicitly request
`designs/design-2` or `designs/initial` to reproduce earlier designs. Independent work can use any methods,
code and formats; no recipe, quota, HLA class or construct is prescribed.
Describe inputs, commands and findings in your design directory.

See [usage](../docs/usage.md), [contributing](../CONTRIBUTING.md) or the
[optional Design #1 recipe helper](../docs/recipe-runner.md).
