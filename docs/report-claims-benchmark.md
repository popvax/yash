# Benchmarking evidence search for report checking

The [report checker](report-claims.md) compares structured claims with a small set of registered Yash records. It can identify a wrong-design citation, but it does not search for a replacement source. An evidence-search policy could help assemble the draft citation. The checker would still decide whether that citation supports the claim and route unsupported cases to human review.

## What the fictional pilot measured

Imagine looking for folders that move before the office noticeboard updates. Each read uses part of the budget. The policy chooses whether to check a notice, follow a clue, or revisit an earlier location and must collect enough evidence to support a finding or justify abstaining.

In Harbor, an empirical planner and three tabular Q-learning runs used the same training records, observations, eight-read budget, and held-out cases. A separate deterministic gate checked completed claims. The primary score was one point for each verified resolution minus weighted read costs.

| Policy | Repeated moves resolved | Longer delays resolved | Longer-delay mean reward | Longer-delay mean reads |
| --- | ---: | ---: | ---: | ---: |
| Empirical planner | 654 / 1,200 | 626 / 1,200 | -0.05355 | 6.05 |
| Q-learning, seed 13 | 729 / 1,200 | 690 / 1,200 | -0.03281 | 6.08 |
| Q-learning, seed 42 | 772 / 1,200 | 743 / 1,200 | -0.00398 | 5.93 |
| Q-learning, seed 97 | 814 / 1,200 | 774 / 1,200 | +0.01410 | 6.02 |

On the harder fictional cases, Q-learning resolved 64 to 148 more cases than the planner at similar average read counts. The weakest seed's paired reward interval included zero. In an earlier single-move experiment the adaptive planner did better on the harder split. The repeated-move pilot used its own fictional evidence gate. It did not run the Yash checker or train on Yash records.

## Real case study: reading Yash PR #12

[Yash PR #12](https://github.com/popvax/yash/pull/12) adds a separate audit of the evidence behind Design #3. Imagine writing a handoff after reading the PR. The lead-design summary, the audit's own findings, and the PR's changed-file list answer different questions. Copying the right fact from the wrong place can yield a misleading handoff.

| Hypothetical handoff claim | What the checker can do |
| --- | --- |
| “The original Design #3 selection had Design #2's region count.” | The existing rule checks the count against the recorded Design #3 summary and catches a citation registered for Design #2. |
| “The original Design #3 RNA admission stage ran fresh model inference.” | The existing rule checks that exact stage against the recorded inference flag. It does not use the existence of an independent audit as evidence of a fresh run. |
| “PR #12 changed the lead design files.” | This needs a new rule for a PR's changed-file list. The current checker supports no verdict for that claim. |
| “PR #12's underlying scientific conclusions are independently confirmed.” | A source citation can establish what the authors reported. Independent confirmation requires separate review. |

For a future benchmark, give the search methods a frozen copy of the PR description and changed-file list alongside the lead summary and some older copies. A policy must pick the right source for a question or leave it for review. RL could learn when another read is worth spending, such as checking the changed-file list after reading the author's description. Compare it with lookup and planning under the same budget and score citation choice separately from claim correctness. This case study motivates that benchmark. It has not been run as an RL evaluation.

## How to benchmark a workflow with the Yash checker

1. Freeze the same checker rules for every method. Prepare held-out report drafts with correct citations, stale copies, wrong-scope citations, missing records, and cases requiring human review. Keep the expected answers separate from the methods.
2. Compare a fixed lookup baseline, a planner, and a frozen RL policy under the same read budget and source access. Each method proposes a structured claim with a citation or leaves it for review.
3. Score the final claims against the expected answers and record the checker's verdicts. Report correct resolutions, false acceptances, justified abstentions, checked versus eligible claims, and read cost. Count unsupported scope as unchecked and report it explicitly. That keeps both guessing and checking too little visible.

This PR documents that comparison design and the prior fictional results. A benchmark connecting the Yash command to a search policy remains future work. The checker still needs reviewed rules for additional sample, run, alias, coordinate, and novelty cases.
