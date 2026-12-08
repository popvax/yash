# Check report claims before sharing

This read-only command compares a structured draft report with selected published Yash records. Think of it as comparing a report with the original notes. The JSON output includes the result for each claim, the evidence files read, and separate lists for claims needing review and actions needing approval. The checker uses the Python standard library and starts no jobs. The [Phase 0 audit summary](report-claims-audit.md) explains which checks motivated it.

From the repository root with Python 3.9 or later:

```powershell
python tools/report_claims.py --report docs/examples/report-claims.json
$LASTEXITCODE
```

The example intentionally includes claims and actions needing attention and exits `1`. Exit `0` means every submitted claim matched and the report listed no proposed actions. Exit `2` means the report could not be read or its structure was invalid. Use `--yash-root PATH` to check sources in another checkout. The command reads the report and evidence and writes its output to standard output.

## Before-sharing review workflow

Generate a human-readable review from the exact draft you want someone to review. The checker still emits JSON by default for downstream tools. Use `--format markdown` to see the report file's SHA-256 alongside the source digests and pending review lists.

```powershell
$draft = 'docs/examples/report-claims.json'
$review = python tools/report_claims.py --report $draft --format markdown
$status = $LASTEXITCODE
if ($status -eq 2) { throw 'The draft could not be checked.' }
New-Item -ItemType Directory -Force work | Out-Null
$review | Set-Content -LiteralPath work/report-review.md -Encoding utf8
$status
```

For a real handoff, point `$draft` at your structured report and list proposed external actions in `proposed_actions`.

1. **Review the claims.** Correct mismatches or supply evidence for unchecked claims. Keep unresolved claims visible to the reviewer and explain any agreed exception in the handoff.
2. **Ask for decisions separately.** Route unsupported mappings to the Yash maintainers. Route proposed actions, such as publishing or editing evidence, to the person authorized to approve them. Keep decisions in your review record with the report and evidence digests. The checker neither records a grant of approval nor executes the action.
3. **Use the reviewed version.** If the draft or its evidence changes, regenerate the review and revisit any affected decisions. Exit `0` means the checker found no pending items in its scope. Approval to share comes through the review process.

## Maintainer decisions

This PR supplies an opt-in local command and regression tests. Maintainers still decide whether and where the workflow belongs in Yash, who can approve sharing or evidence changes, whether to add CI or a publishing gate, and which additional source mappings and equivalence rules to accept. No CI policy or publishing integration is added here.

## What the command checks

| Claim | Evidence and scope |
| --- | --- |
| Region count and attribution | Design #2 README and Design #3 selection summary. A citation registered for one design cannot support the other design's count. |
| Missing expression | The Design #3 summary explicitly records H2BC12 supplied expression as missing. JSON `null` matches. Zero differs. The rule does not infer missingness from a failed lookup. |
| Evidence type | The Design #3 summary records whether the RNA admission stage used fresh model inference and whether selection used new raw-read processing. Each flag is bound to its own stage. |
| Current lead | The main README's explicit lead declaration. |
| Prior documentation | The main README already notes that the H2BC12 expression value was left missing. A claim that this specific finding is new differs from the recorded history. |
| PR #12 changed files | A [frozen file list](examples/pr-12-changed-files.json) at a pinned base and head. The rule checks paths under `designs/design-3/`, including renames out of that directory. The audit directory `designs/design-3-read-audit/` is separate. |
| Sample identity and collection date | Exact sample labels and their `role` and `collection_date` fields in `data/samples.tsv`. The same printed value cannot make a citation for a different sample valid. |
| Recorded run attribution | Design #2 completion audit and the recorded Design #3 attempt in `execution/modal.json`. A `COMPLETED` status belongs to the receipt's own run, and the recorded attempt is never interpreted as live service status. |
| Stale lead evidence | The historical lead label in `provenance/README.md` is compared with the current declaration in the main README. The checker reports both labels and includes both files in `files_checked`. This check is about the lead label, not the continued validity of the historical evidence. |

A claim supplies an `id`, `kind`, exact `subject`, `source` with a `file` and `field`, and `value`. See the [disposable example](examples/report-claims.json) for supported combinations. Numerical values compare as exact decimals and appear as strings in the JSON output. The command only opens files registered in its rules. Unsupported subjects, unreadable records, unregistered citations, and extra scope context such as a coordinate convention are routed to human review. Additional sample and run mappings, alias equivalence, coordinate conversion, and finding novelty beyond the registered statement require reviewed rules. The command cannot certify underlying research or approve a report for publication.

## How to read the summary

- `eligible` counts claims whose kind and subject have a registered rule.
- `checked` counts claims resolved to `MATCHES RECORD` or `MISMATCH`. A known wrong-scope citation can be resolved by the registered bindings without reading the cited file.
- `not_checked` counts claims with insufficient evidence or scope for an automatic verdict. It includes both eligible claims that could not be checked and unsupported claims.
- `files_checked` lists each distinct registered evidence file successfully opened and examined, with its SHA-256 digest. A file can appear here even when the requested field was absent. Missing or unreadable files and citations rejected before opening are excluded.
- `needs_review` lists mismatched and unchecked claims by ID. A report can have both.
- `needs_approval` lists actions declared in the optional top-level `proposed_actions` array. Each action contains only a unique `id` and a short `action` description. Treat each listed action as pending, even if every claim matches. The checker records these items for a human decision. It does not infer undeclared actions, accept self-approval fields, or carry out any action.
- `needs_maintainer_approval` lists claims that need a reviewed source or scope rule before the checker can cover them. This is distinct from permission to carry out a proposed action. The claim remains `NOT CHECKED`. Examples include unregistered sample labels, alias or coordinate equivalence, and live status requested from a historical receipt.

## Validation at `4a92888`

The disposable report has 17 claims. Of those, 16 are eligible, 14 were checked, 7 matched, 7 differed, and 3 were unchecked. On Windows with Python 3.9.13, every claim returned its expected status. The seven correct controls produced no false alarms, and the seven deliberately wrong controls produced no misses. The three unchecked examples exercised extra scope, an unregistered citation, and an unsupported run. An all-correct report exited `0`, duplicate claim IDs produced exit `2`, and an unavailable registered source left its claim unchecked. The source and report hashes matched before and after the run. These results describe the supplied cases only.

The before-sharing example lists three distinct evidence files, ten claims needing review, and two proposed actions needing approval. A matching claim with a pending action exited `1` with only the approval list populated. A duplicate action ID or an attempted self-approval field exited `2`. Missing files and wrong-scope citations did not appear in `files_checked`. The PR #12 verdicts and both benchmark outputs reproduced unchanged.

The [scope example](examples/report-scope-claims.json) can be run with `python tools/report_claims.py --report docs/examples/report-scope-claims.json`. All 16 expected outcomes were reproduced: seven matches, five mismatches, and four unchecked claims requiring maintainer approval of a mapping. The report listed nine items needing claim review and five evidence files. The checker flagged a `COMPLETED` receipt cited for the wrong run even though the correct run reports the same value. It also detected the stale Design #2 lead wording against the current Design #3 declaration. Duplicate sample rows and duplicate columns returned no value in validation. The source hashes remained unchanged.

Run the nine offline regression tests with `python -B -m unittest discover -s tests -p test_report_claims.py -v`. They cover the three report examples, sample and run scope, review and approval separation, Markdown output, a missing source, and two Phase 0 controls. The Phase 0 controls use a fictional catalog to detect a one-byte file edit and check the existing verifier's refusal under `python -O`.

## Benchmarking evidence search

The checker starts with a structured claim and registered source. Finding the right record under a read budget is a separate task. The [benchmark note](report-claims-benchmark.md) documents an offline RL comparison and explains how to measure evidence search while keeping the claim checks fixed.
