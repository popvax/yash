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

For a supplemental comparison, I replayed the simulator's existing deterministic lookup fallback on the same frozen longer-delay cases after the original Harbor run. It resolved 793 of 1,200 cases, averaged 6.339 reads, and earned mean reward -0.23532 after weighted read costs. The planner's mean reward was -0.05355 and the three Q-learning seeds earned -0.03281, -0.00398, and +0.01410. Thus all three RL seeds outscored both comparators on the cost-adjusted metric. Fixed lookup resolved more cases and incurred higher weighted read costs. The lookup run was an offline replay of the fictional simulator, separate from the original Harbor trials.

## Real case study: reading Yash PR #12

[Yash PR #12](https://github.com/popvax/yash/pull/12) adds a separate audit of the evidence behind Design #3. Imagine writing a handoff after reading the PR. The lead-design summary, the audit's own findings, and the PR's changed-file list answer different questions. Copying the right fact from the wrong place can yield a misleading handoff.

| Hypothetical handoff claim | What the checker can do |
| --- | --- |
| “The original Design #3 selection had Design #2's region count.” | The existing rule checks the count against the recorded Design #3 summary and catches a citation registered for Design #2. |
| “The original Design #3 RNA admission stage ran fresh model inference.” | The existing rule checks that exact stage against the recorded inference flag. It does not use the existence of an independent audit as evidence of a fresh run. |
| “PR #12 changed the lead design files.” | The frozen changed-file list gives `MISMATCH`. Its 14 additions are under the separate audit directory. An unpinned revision gives `NOT CHECKED`. |
| “PR #12's underlying scientific conclusions are independently confirmed.” | A source citation can establish what the authors reported. Independent confirmation requires separate review. |

### Frozen PR #12 benchmark

The [fixture](examples/pr-12-changed-files.json) contains only public changed-path metadata for base `4a92888` and head `c40b33b`. It omits file contents and patch text. Running the checker on the [example claims](examples/pr-12-claims.json) gives one match, one mismatch, and one unchecked claim. The frozen source and report hashes stayed the same.

```powershell
python tools/report_claims.py --report docs/examples/pr-12-claims.json
python tools/benchmark_pr12_search.py
```

The small offline benchmark reuses the real file list in simulated layouts. It tests one fixed lookup policy that starts at the usual path and follows a redirect if available, an empirical planner, and one tabular Q-learning seed. The planner and Q-learning fit the same simulated read transitions, and all policies receive the same observations and two-read budget. Correct and deliberately wrong claims alternate. The checker can give a decisive verdict only after the policy retrieves the frozen file list. Layouts are simulated rather than actual GitHub navigation, and the same PR supplies the fact for all cases.

| Policy | Direct source resolved | Relocated source resolved | Mean relocated reads | Mean relocated reward |
| --- | ---: | ---: | ---: | ---: |
| Lookup | 40 / 40 | 82 / 160 | 1.9250 | 0.3585 |
| Planner | 40 / 40 | 127 / 160 | 1.4187 | 0.6803 |
| Q-learning, seed 17 | 40 / 40 | 127 / 160 | 1.4187 | 0.6803 |

The relocated set had 131 layouts where the frozen evidence was available and 29 where it was withheld. No policy produced a wrong verdict. The planner and RL tied because they chose the same reads on every one of the 200 cases. Both tried the usual location first in the direct set and the same alternate location first in the relocated set. Their advantage over lookup came from the search choices when the route changed. This benchmark covers one factual question, one real snapshot, and simulated routing. The audit's scientific claims and broader comparisons against planning remain outside its scope. The earlier fictional repeated-move experiment provides a separate example where RL outperformed the planner.

## How to benchmark a workflow with the Yash checker

1. Freeze the same checker rules for every method. Prepare held-out report drafts with correct citations, stale copies, wrong-scope citations, missing records, and cases requiring human review. Keep the expected answers separate from the methods.
2. Compare a fixed lookup baseline, a planner, and a frozen RL policy under the same read budget and source access. Each method proposes a structured claim with a citation or leaves it for review.
3. Score the final claims against the expected answers and record the checker's verdicts. Report correct resolutions, false acceptances, justified abstentions, checked versus eligible claims, and read cost. Count unsupported scope as unchecked and report it explicitly. That keeps both guessing and checking too little visible.

The PR #12 exercise connects the checker to a search policy for one factual question. A broader benchmark with multiple independently reviewed PRs and claims remains future work. The checker still needs reviewed rules for additional sample, run, alias, coordinate, and novelty cases.

## Four harder handoffs

These simulated handoffs use the same frozen PR #12 file list and unchanged checker. Each case type has 400 held-out scenarios. The planner and three Q-learning seeds learned from the same 42,303 logged transitions across 14,000 separate training scenarios. Lookup uses fixed rules. All methods get the same observations and four reads. A correct verdict earns one point and each read costs 0.08.

| Case | What makes the choice hard |
| --- | --- |
| Two moves and an old notice | A source moves twice. A late notice correctly describes the first move. The search method must use the notice's timestamp and its read history to decide whether to follow it or revisit another location. |
| Stale copy with the right title | Two copies have the same title and plausible values. A short provenance receipt is available, but reading it spends one of the remaining reads. The receipt can resolve which copy is authoritative. |
| Search path closes halfway through | One route becomes unavailable after the first read. A redirect may be stale, and some cases lack an authoritative record entirely. The method must decide whether another read can resolve the claim or whether to leave it for review. |
| Stable route control | The canonical source stays in place and a cheaper direct lookup can reach it. This control measures whether an adaptive policy wastes reads in the ordinary case. |

```powershell
python tools/benchmark_report_handoffs.py
```

Each cell shows **resolved / 400** and **mean reward** in parentheses. The [complete results](examples/report-handoff-benchmark-results.json) include read counts, abstentions, wrong verdicts, and paired wins, ties, and losses against the planner.

| Case | Lookup | Planner | RL 13 | RL 42 | RL 97 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two moves and a late notice | 218 (0.2394) | 400 (0.7970) | 377 (0.7395) | 400 (0.7932) | 377 (0.7395) |
| Same-title copies | 400 (0.7716) | 400 (0.8400) | 400 (0.8400) | 400 (0.8400) | 400 (0.8400) |
| Route closes | 338 (0.6494) | 338 (0.6526) | 338 (0.5738) | 338 (0.6358) | 216 (0.3064) |
| Stable route | 400 (0.9200) | 400 (0.9200) | 400 (0.9200) | 400 (0.9200) | 400 (0.9200) |

All RL seeds resolved more late-notice cases than lookup. All methods resolved the same-title copies, while the planner and RL read the receipt first and finished in two reads. Lookup averaged 2.86 reads. Seed 42 beat the planner on 44 individual late-notice cases and 54 individual route-closure cases by reward. Its mean score was lower in both sets. No RL seed beat the planner on mean reward in any of the four sets. The strongest RL seed matched the planner's total resolutions and used more reads.

All policies left the 62 unavailable-source scenarios unchecked. There were zero wrong definitive verdicts because every policy had to retrieve authoritative evidence before the same checker could issue a verdict. The four-case comparison gives a different result from the earlier fictional Harbor run, where RL outperformed the planner. Both findings are limited to their settings. The harder handoffs simulate navigation for one real file-scope fact. Independently reviewed cases across multiple Yash reports remain open.
