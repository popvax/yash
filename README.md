# A personalized mRNA cancer vaccine for Yash

[rnafoundry.com/yash](https://rnafoundry.com/yash), manufactured at the [RNA Foundry](https://rnafoundry.com/).

In January 2025, 32-year-old Yashdeep Bindal was diagnosed with stage IV pancreatic cancer. He had just returned to work after the birth of his daughter, Maya.

> **Update (December 2026) — Thank you, and contributions are now closed:** Thank you to everyone in the community who audited the data, reviewed our designs, and submitted pull requests and analyses. We have incorporated valuable community feedback into the latest design and are now moving toward manufacturing next month ([update](https://x.com/sohamsankaran/status/2132430991927165309)). **This repository is no longer accepting new pull requests or contributions**, and remains public as an open reference for transparency, verification, and independent research.

At the RNA Foundry, we developed a personalized cancer vaccine for Yash and shared his tumour DNA, tumour RNA, matched-normal DNA, and vaccine designs so that other researchers could audit and help refine the work.

![Lead candidate, shown over two rows: 5′ UTR, SEC, 22 antigen regions and linkers, MITD, stop codons, 3′ UTR and unspecified PolyA; the encoded protein is 673 amino acids.](designs/design-4/preview.png)

**[Get the data](data/README.md) · [See the lead design](designs/design-4/README.md) · [Run the code](docs/usage.md)**

## Data

<!-- datasets:start -->
| Dataset | When collected | Collected by | Files | Size |
|---|---|---|---|---|
| Tumour DNA | 15 Jan 2025 | Caris | [BAM](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/DNA_TN25-112103.bam) · [index](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/DNA_TN25-112103.bam.bai) · [Caris VCF](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/DNA_TN25-112103.vcf) | 13.26 GB BAM |
| Tumour RNA | 15 Jan 2025 | Caris | [FASTQ R1](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/original/RNA_TN25-112103_S45.R1.fastq.gz) · [FASTQ R2](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/original/RNA_TN25-112103_S45.R2.fastq.gz) · [BAM](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/RNA_TN25-112103.bam) · [index](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/RNA_TN25-112103.bam.bai) | 1.38 GB FASTQ pair; 1.32 GB BAM |
| Matched-normal DNA | 30 Oct 2026 |  | [BAM](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/normal/normal.recal.bam) · [index](https://yash-data.samarth-3f0.workers.dev/raw/TN25-112103/normal/normal.recal.bam.bai) | 143.29 GB BAM |
| Gene expression | 15 Jan 2025 | Caris | [Supplied expression values](data/expression/vendor-transformed-expression.tsv) | 461.10 kB |
| HLA typing | 15 Jan 2025 | Caris | [Six class-I alleles used in our analyses](data/hla/class-I.tsv) | 727 B |
<!-- datasets:end -->

The [data guide](data/README.md) describes each dataset, sample and reference scope. The [file catalog](data/files.tsv) lists locations, sizes and SHA-256 checksums.

## Clinical reports

[Clinical timeline](data/clinical-timeline.md) — diagnosis, treatments, scan findings and specimen collection.

- [Stanford pathology and IHC](data/reports/stanford-pathology-ihc-2025-01.pdf) — January 2025.
- [Stanford STAMP](data/reports/stanford-stamp-2025-01-31.pdf) — 31 January 2025.
- [Caris tissue profiling](data/reports/caris-tissue-2025-02-22.pdf) — 22 February 2025.
- [Guardant360 liquid biopsy](data/reports/guardant360-2025-10-21.pdf) — 21 October 2025.

## See the lead design

**[Design #4](designs/design-4/README.md) is the lead design:** 22 antigen regions in a 673-aa protein, refining Design #3 with the verified community audit findings from PRs #8, #9, and #12.

It contains 13 paired-DNA/RNA coding-strand-confirmed mutation regions (including H2BC12 with expression left missing and rescued TJP2 p.S886P; excluding KCTD19 with 0/2 coding-strand RNA), five reference-derived Guardant plasma VUS hypotheses, one canonical single-jump read-verified splice region (NBPF14), one spliced sense-strand GTEx-v10-cleared CTA/self region (PRAME) and two CDH1::NRG1 fusion hypotheses.

- [Changes from Design #3](designs/design-4/CHANGES.md) · [selected antigens](designs/design-4/selection/selected.tsv) · [selection audit](designs/design-4/selection/audit.tsv) · [methods](designs/design-4/methods.md) · [in-cassette antigen QC](designs/design-4/review/antigen-qc.tsv).
- [Protein](designs/design-4/construct/protein/cassette.fasta) · [antigen order](designs/design-4/construct/protein/antigen-order.tsv).
- [Known RNA segment](designs/design-4/construct/mrna/mrna-segments.fasta) · [coding DNA](designs/design-4/construct/mrna/cds.fasta) · [annotated DNA segment](designs/design-4/construct/mrna/template-segments.gb).

PolyA and any downstream extension are unspecified; nucleotide files contain the known segments. Earlier [Design #3](designs/design-3/README.md), [Design #2](designs/design-2/README.md) and [Design #1](designs/initial/README.md) remain available for comparison, alongside the merged community audits in [designs/README.md](designs/README.md).

## Verify and reproduce

With Python 3.11 or 3.12, run from the repository root:

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[mrna]'
yash-vaccine verify
yash-vaccine reproduce --output work/design-4-replay
```

These commands check and replay the lead design using bundled evidence and recorded predictions. They need no sequencing downloads or cloud account. The [usage guide](docs/usage.md) explains replay and alternative designs; the [paired-DNA pipeline guide](designs/design-2/pipeline/README.md) covers raw-read processing; the [Design #4 methods](designs/design-4/methods.md) and [Design #3 methods](designs/design-3/methods.md) cover the full lead workflow.

## Contributions closed

Thank you again to all contributors and reviewers whose work helped strengthen the final candidate. Because we have incorporated community feedback and are transitioning toward manufacturing next month ([update](https://x.com/sohamsankaran/status/2132430991927165309)), **new pull requests and design submissions are now closed**.

All published datasets, clinical reports, recorded designs, and offline verification scripts remain available for reference and reproducibility. For inquiries, contact yash@rnafoundry.com.

## Other directions to explore

This is one approach to vaccine design. Alternatives could examine MHC class II targets, immunogenicity, antigen trafficking, or linker optimization for processing and presentation.

Shared data are in `data/`, designs in `designs/`, maintained helpers in `src/`, and upstream jobs in `workflow/`. See the [agent guide](AGENTS.md), [reference acquisition guide](docs/external-resources.md), [provenance records](provenance/README.md), [required credits](ACKNOWLEDGEMENTS.md) and [retained-source notices](THIRD_PARTY_NOTICES.md) for details.
