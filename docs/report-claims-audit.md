# Phase 0 audit summary

This audit asked which mistakes Yash's existing tools catch before a report is shared. It used disposable PowerShell examples with the published records at base [`4a92888`](https://github.com/popvax/yash/tree/4a928886615a0ce8d10fb1a09bfd02fdc6b24d87). The catalog, selection verifier, and CLI verifier checked repository records. Separate comparisons checked what each disposable report claimed about those records.

## Detection matrix

| Deliberate fault or control | Catalog checksum | Selection verifier | CLI verifier | Claim-level finding |
| --- | --- | --- | --- | --- |
| One-byte edit to the protected selection TSV | Caught | Caught | Caught | The file had changed. Restoring the original bytes returned the checks to their passing baseline. |
| A blank field in the protected selection TSV changed to zero | Caught | Caught | Caught | The altered table failed integrity and output checks. |
| A report substituted zero for a missing expression value | Unchecked | Unchecked | Unchecked | The separate expression comparison found the missing value. |
| A report gave Design #2's protein length as Design #3's | Unchecked | Unchecked | Unchecked | `compare` supplied the recorded lengths. Comparing the report against them exposed the attribution error. |
| A report called recorded RNA admission evidence fresh inference | Unchecked | Unchecked | Unchecked | The recorded inference flag differed from the report. |
| A report called Design #2 the current lead | Unchecked | Unchecked | Unchecked | The main README and default verifier identified Design #3. |
| A report altered a numeric score while keeping its source and checksum intact | Unchecked | Unchecked | Unchecked | The correct score matched its source. The deliberately altered value differed. |
| Run verification with Python assertions disabled | Untested | Refused | Refused | The tested entry points exited with an explanation instead of reporting success. |

**Unchecked** means the tool did not inspect the standalone claim. It does not count as a false verdict. The native Windows audit established its clean verification baseline with a separate path-normalization fix. That fix lives outside this contribution. The audit did not verify absent external bytes, and the results here describe the tested cases.

## How this led to the report checker

The integrity checks reacted to changes in protected records. A separate report could still disagree with those records while all file checks passed. The [read-only report checker](report-claims.md) addresses registered claim types and makes unchecked claims visible. Its example covers missingness, wrong design attribution using region counts, recorded inference flags, the current lead, and other registered checks. A generic score reader and additional source mappings remain outside its current scope.

The checker now separates claim review from approval of proposed actions. A report can have all matching claims and still list sharing or editing actions that require a human decision. The command summarizes those items and leaves the evidence and report inputs untouched.

The [before-sharing workflow](report-claims.md#before-sharing-review-workflow) emits a reviewable handoff with source and report digests. The regression tests repeat the catalog one-byte control with fictional data and exercise the existing verifier's optimized-Python refusal. The historical manual results above remain the evidence for the other Phase 0 trials.
