# Design #4 — Summary of Changes from Design #3

[Design #4](README.md) (`22` regions, `673 aa` protein, `2,162 nt` known RNA segment) is the updated lead candidate for Yash. It starts from [Design #3](../design-3/README.md) (`30` regions, `885 aa`) and incorporates the verified findings from three merged community pull requests: **[PR #8](../allele-calibration/README.md)**, **[PR #9](../community-hxrdxkxvxd/README.md)**, and **[PR #12](../design-3-read-audit/README.md)**.

## Design #3 vs. Design #4

| Metric | Design #3 (Previous Lead) | **Design #4 (Current Lead)** | Driver of Change |
|---|---:|---:|---|
| **Antigen regions** | 30 (`18` MUT, `5` SPLICE, `5` CTA, `2` FUSION) | **22** (`18` MUT, `1` SPLICE, `1` CTA, `2` FUSION) | Dropped `KCTD19` (`0/2` coding-strand, PR #9/#12), 4 compromised splices (`F5`, `HLA-B` multi-jump bug, `HSF1`, `KMT2D`, PR #12), and 4 gDNA/somatic-risk CTAs (`YBX2`, `SPATA31A6`, `LRRC36`, `TEKT5`, PR #12); rescued `TJP2 p.S886P` (`29/0` coding-strand, PR #9); retained `NBPF14`, `PRAME`, both `CDH1::NRG1` fusions, and all 5 Oct 2025 Guardant VUSs |
| **Protein length** | 885 aa | **673 aa** (`26` SEC + `550` antigens + `42` linkers + `55` MITD) | **24% shorter** (`−212 aa`), removing non-targetable / off-tumour-risk slots |
| **Junction noise (fresh MHCflurry 2.3.14)** | `0` strong / `42` mild (`≤2%`) / `35` `≤500 nM` (`7,620` checks) | **`0` strong / `28` mild (`≤2%`) / `25` `≤500 nM`** (`min_rank = 0.5117%`, `5,700` checks) | Exact 4-phase HiGHS MILP proven optimal; **33% fewer mild junctions** and **29% fewer `≤500 nM` junctions** |
| **In-cassette presentation QC** | `23/30` (`76.7%`) best on HLA-C; `7/30` (`23.3%`) on HLA-A/B | **`22/22` (`100%`) `≤2%`**, **`14/22` (`63.6%`) `≤0.5%`**, **`18/22` (`81.8%`) covered on HLA-A/B**, HLA-C best share reduced to **`63.6%` (`14/22`)** | Fresh local MHCflurry 2.3.14 with actual 15-aa in-cassette flanks ([antigen-qc.tsv](review/antigen-qc.tsv)); PR #8 allele-calibration & locus-balance awareness |
| **Full-chain hydropathy (`KD19 ≤ 1.6`)** | `0` unexpected high windows | **`0` unexpected high windows** (`PASS`) | Same `kyte_doolittle_19_gt_1_6` policy ([hydrophobicity.json](construct/protein/hydrophobicity.json)) |
| **Known mRNA / DNA segments** | `2,798 nt` RNA (`2,655 nt` coding) | **`2,162 nt` RNA** (`2,019 nt` sense coding, `4,103 bp` DNA template, `60` GenBank features) | Pinned PopRNA (`CAI = 0.7806`, `GC = 54.98%`, `0` rare codons, `0` forbidden motifs, `0` repeated 12-nt pairs; PolyA unspecified) |

---

## Antigen-Level Changes vs. Design #3

### Added (+1)

| Region ID | Gene | Class | Protein Change | Attribution | Rationale |
|---|---|---|---|---|---|
| `REG_ef71940c452b9b68a401` | **TJP2** | `MUTATION` | `p.S886P` | **PR #9** | Rescued from Design #2 paired-normal somatic pool (`DNA_model_AF = 0.289`, `0` normal ALT fragments, **`29` coding-strand / `0` opposite-strand** mutant RNA fragments, `805` spliced reads in `±20 kb`, `HLA-A*33:03` `212.5 nM`); previously excluded solely due to overlapping readthrough label `AL358113.1`. |

### Removed (−9)

| Design #3 ID | Region ID | Gene | Class | Attribution | Rationale |
|---|---|---|---|---|---|
| `AG08` | `REG_9dde223e9bf58444173b` | **KCTD19** | `MUTATION` | **PR #9 & PR #12** | `0` coding-strand vs `2` opposite-strand mutant RNA fragments in `97.6%` reverse-stranded `RNA_TN25-112103.bam`. |
| `AG19` | `REG_6a492ad25bc739969e40` | **F5** | `SPLICE` | **PR #12** | Non-canonical `CT-AC` motif (`motif_agrees_with_gene = False`), intra-exonic tandem-repeat gap, `0` tumour DNA deletions, and hepatocyte-enriched clotting gene (`78×` higher in normal liver than pancreas) from a liver biopsy. |
| `AG20` | `REG_43c17f5844fb05456835` | **HLA-B** | `SPLICE` | **PR #12** | Bypassed Design #3's `reference-join` gate via an extra 2-bp deletion (`2` jumps: `2D` + `85094N` cross-locus jump to `HLA-C`); without `2D`, translates `100%` identically to Yash's germline `HLA-C*01:02` (`0` tumour DNA reads). |
| `AG21` | `REG_463147fb26e0938a4cc4` | **HSF1** | `SPLICE` | **PR #12** | Non-canonical `CT-GC` motif (`motif_agrees_with_gene = False`) with contradicting paired mates and poly-C sequencing-failure tails in `16/17` junction reads. |
| `AG23` | `REG_43525196a04b74490f29` | **KMT2D** | `SPLICE` | **PR #12** | Non-canonical `CT-GC` motif (`motif_agrees_with_gene = False`) and collapses `3 → 1` unique molecule after coordinate deduplication. |
| `AG25` | `REG_a391cc51fbd08e062be3` | **SPATA31A6** | `CTA/SELF` | **PR #12** | Indistinguishable from FFPE genomic-DNA background (`0` canonical spliced fragments, `57.3%` sense). |
| `AG26` | `REG_73d812fbc5c9353da35b` | **LRRC36** | `CTA/SELF` | **PR #12** | FFPE gDNA-like signal (`1` canonical spliced fragment, `61.0%` sense) and `4.67` TPM in normal GTEx v10 lung. |
| `AG27` | `REG_436ff2a1af597e184676` | **YBX2** | `CTA/SELF` | **PR #12** | No spliced sense-strand tumour mRNA (`1` canonical spliced fragment, `39.7%` sense) alongside substantial GTEx v10 healthy-tissue expression (colon `22.9`, small intestine `13.3`, thyroid `8.1`, salivary gland `7.6`, esophagus `7.3` TPM). |
| `AG28` | `REG_faac00cfb1186184893a` | **TEKT5** | `CTA/SELF` | **PR #12** | Indistinguishable from FFPE genomic-DNA background (`1` canonical spliced fragment, `51.2%` sense). |

### Retained from Design #3 (21)

- **12 paired-DNA/RNA coding-strand-confirmed mutations:** `KLF5`, `SF1`, `AQP3` *(2→1 coord-dedup molecule noted per PR #12)*, `RXRA`, `HSPG2`, `TGFBR2` *(single-allele `HLA-A*33:03` flagged per PR #8)*, `PPIC`, `VPS11`, `ARHGAP40`, `PLEC` *(weakest predicted binder flagged per PR #8)*, `SYT12` *(1 coding + 1 opposite frag noted per PR #9/#12)*, and `H2BC12` *(11/12 coding-strand confirmed; supplied expression left missing without imputation)*.
- **5 Oct 2025 Guardant360 plasma VUS hypotheses:** `AR p.P555S` *(borderline 19/0 normal-coverage exception retained)*, `DHX36 p.R160K`, `ERBB4 p.D113V`, `KMT2D p.R2789Q`, `RAF1 p.G535S`.
- **1 single-jump canonical splice:** `NBPF14` (`GT-AG`, `1` jump, `6,297-bp` intron, `4` unique coord-dedup full-window molecules).
- **1 spliced sense-strand CTA:** `PRAME` (`9` unique canonical spliced fragments, `69.4%` sense, `p = 2.2e-7`, GTEx v10 testis-restricted).
- **2 `CDH1::NRG1` driver fusion hypotheses:** `CDH1::NRG1` in-frame *(clears `≤2%` rank at `0.711%` on `HLA-A*01:01` per PR #8)* and `CDH1--NRG1` alternate isoform.

## Supporting Records

- [Design #4 README](README.md) · [Methods](methods.md) · [Full selection audit](selection/audit.tsv)
- [In-cassette antigen QC](review/antigen-qc.tsv) · [Junction verification](construct/final-check.json) · [mRNA verification](construct/mrna/verification.json)
- Merged community audits: [PR #8 (`allele-calibration`)](../allele-calibration/README.md) · [PR #9 (`community-hxrdxkxvxd`)](../community-hxrdxkxvxd/README.md) · [PR #12 (`design-3-read-audit`)](../design-3-read-audit/README.md)
