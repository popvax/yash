"""Compare evidence search policies on a frozen PR and simulated routes."""

from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path
import random

from report_claims import (MATCH, MISMATCH, PR12_FILE, PR12_SUBJECT, RULES,
                           UNCHECKED, check_report, source_reader)


BUDGET = 2
READ_COST = 0.08
ROOT = Path(__file__).resolve().parents[1]
CLAIM_KIND = "pr_changes_lead_files"


def layouts(count, seed, mode):
    rng = random.Random(seed)
    for case in range(count):
        moved = mode == "relocated" or (mode == "training" and rng.random() < 0.6)
        route = rng.choices((0, 1, 2, None), (10, 18, 57, 15))[0] if moved else 0
        redirects = tuple(route if route is not None and rng.random() < 0.55 else None
                          for _ in range(3))
        yield (moved, route, redirects), bool(case % 2)


def initial(world):
    return world[0], (), None


def actions(state):
    return tuple(route for route in range(3) if route not in state[1])


def step(world, state, route):
    moved, target, redirects = world
    visited = (*state[1], route)
    if route == target:
        return None, 1 - READ_COST
    if len(visited) == BUDGET:
        return None, -READ_COST
    return (moved, visited, redirects[route]), -READ_COST


def lookup(state):
    visible = actions(state)
    pointer = state[2]
    return pointer if pointer in visible else visible[0]


def training_transitions():
    for world, _ in layouts(2000, 1103, "training"):
        start = initial(world)
        for first in actions(start):
            next_state, reward = step(world, start, first)
            yield start, first, next_state, reward
            if next_state is not None:
                for second in actions(next_state):
                    end, reward = step(world, next_state, second)
                    yield next_state, second, end, reward


def planner(experience):
    outcomes = defaultdict(Counter)
    for state, action, target, reward in experience:
        outcomes[state, action][target, reward] += 1

    @lru_cache(maxsize=None)
    def best(state):
        if state is None:
            return 0., None
        scored = []
        for action in actions(state):
            options = outcomes.get((state, action))
            if options:
                score = sum(n * (reward + best(target)[0])
                            for (target, reward), n in options.items()) / sum(options.values())
                scored.append((score, action))
        return max(scored, key=lambda row: row[0], default=(0., lookup(state)))

    return lambda state: best(state)[1]


def q_learning(experience, seed):
    rng = random.Random(seed)
    values = defaultdict(float)
    visits = Counter()
    for _ in range(35000):
        state, action, target, reward = rng.choice(experience)
        key = state, action
        visits[key] += 1
        future = max(values[target, option] for option in actions(target)) if target else 0.
        speed = min(0.4, visits[key] ** -0.65)
        values[key] += speed * (reward + future - values[key])

    def choose(state):
        seen = [route for route in actions(state) if (state, route) in visits]
        return max(seen, key=lambda route: values[state, route]) if seen else lookup(state)
    return choose


def evaluate(policy, worlds, frozen_record):
    rule = RULES[CLAIM_KIND, PR12_SUBJECT]
    counts = Counter()
    for world, value in worlds:
        state = initial(world)
        found = False
        while state is not None:
            route = policy(state)
            counts["reads"] += 1
            state, reward = step(world, state, route)
            found = reward > 0

        def read(file):
            if found and file == PR12_FILE:
                return frozen_record
            return None, None, "The search did not retrieve the frozen changed-file list."

        claim = {"id": "pr12-files", "kind": CLAIM_KIND, "subject": PR12_SUBJECT,
                 "source": rule.citation, "value": value}
        result = check_report({"claims": [claim]}, read)["claims"][0]["status"]
        expected = MISMATCH if value else MATCH
        counts["resolved"] += result == expected
        counts["wrong_verdicts"] += result not in (expected, UNCHECKED)
        counts["unchecked"] += result == UNCHECKED
    total = len(worlds)
    return {"cases": total, "source_present": sum(world[1] is not None for world, _ in worlds),
            "resolved": counts["resolved"], "unchecked": counts["unchecked"],
            "wrong_verdicts": counts["wrong_verdicts"],
            "mean_reads": round(counts["reads"] / total, 4),
            "mean_reward": round((counts["resolved"] - READ_COST * counts["reads"]) / total, 4)}


def main():
    frozen = source_reader(ROOT)(PR12_FILE)
    if frozen[2] is not None or RULES[CLAIM_KIND, PR12_SUBJECT].read(frozen[0]) is not False:
        raise SystemExit("Expected the reviewed frozen PR #12 changed-file list.")
    experience = list(training_transitions())
    policies = {"lookup": lookup, "planner": planner(experience), "q_learning_seed_17": q_learning(experience, 17)}
    regimes = {"direct": list(layouts(40, 2101, "direct")),
               "relocated": list(layouts(160, 2107, "relocated"))}
    output = {name: {key: evaluate(policy, worlds, frozen) for key, policy in policies.items()}
              for name, worlds in regimes.items()}
    print(json.dumps({"frozen_sha256": frozen[1], "results": output}, indent=2))


if __name__ == "__main__":
    main()
