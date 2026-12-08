"""Benchmark four simulated handoffs using the frozen PR changed-file checker."""

from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path
import random
from typing import NamedTuple

from report_claims import (MATCH, MISMATCH, PR12_FILE, PR12_SUBJECT, RULES,
                           UNCHECKED, check_report, source_reader)


ROOT = Path(__file__).resolve().parents[1]
KINDS = ("late_notice", "same_title", "route_closed", "stable")
ROUTES = (0, 1, 2)
NOTICE, RECEIPT, STOP = 3, 4, 5
READS = (*ROUTES, NOTICE, RECEIPT)
BUDGET = 4
READ_COST = 0.08
TRAIN_PER_KIND = 3500
TEST_PER_KIND = 400
TRAIN_SEED, TEST_SEED, BEHAVIOR_SEED = 46103, 58711, 1297
RL_SEEDS = (13, 42, 97)
UPDATES = 300000


class World(NamedTuple):
    kind: str
    routes: tuple
    notices: tuple
    other_copy: int
    redirect: int


class State(NamedTuple):
    kind: str
    tick: int = 0
    reads: int = 0
    copies: int = 0
    pointer: int = -1
    published: int = -1
    authority: int = -1
    closed: bool = False


def worlds(count, seed, kind):
    rng = random.Random(seed)
    for i in range(count):
        if kind == "late_notice":
            first = rng.choices(ROUTES, (25, 50, 25))[0]
            second = rng.choice([route for route in ROUTES if route != first])
            start = next(route for route in ROUTES if route not in (first, second))
            second_move = rng.choice((2, 3))
            routes = (-1,) + (first,) * (second_move - 1) + (second,) * (BUDGET - second_move)
            notices = tuple((second, second_move) if tick >= second_move + 1 else
                            (first, 1) if tick >= 2 else (start, 0) for tick in range(BUDGET))
            world = World(kind, routes, notices, -1, -1)
        elif kind == "same_title":
            target = rng.choices(ROUTES, (35, 25, 40))[0]
            stale = rng.choice([route for route in ROUTES if route != target])
            world = World(kind, (target,) * BUDGET, (), stale, -1)
        elif kind == "route_closed":
            target = rng.choices((1, 2, -1), (30, 52, 18))[0]
            other = rng.choice((1, 2))
            redirect = target if target >= 0 and rng.random() < 0.67 else other
            world = World(kind, (-1,) + (target,) * (BUDGET - 1), (), -1, redirect)
        else:
            world = World(kind, (0,) * BUDGET, (), -1, -1)
        yield world, bool(i % 2)


def step(world, state, action):
    if action == STOP:
        return None, 0.
    target = world.routes[state.tick]
    new = state._replace(tick=state.tick + 1)
    found = False
    if action == NOTICE and world.notices:
        pointer, published = world.notices[state.tick]
        new = new._replace(pointer=pointer, published=published)
    elif action == RECEIPT and world.kind == "same_title":
        new = new._replace(authority=target)
        found = bool(state.copies & (1 << target))
    elif action in ROUTES:
        new = new._replace(reads=state.reads | (1 << action))
        if world.kind == "same_title" and action in (target, world.other_copy):
            new = new._replace(copies=state.copies | (1 << action))
            found = state.authority == action
        elif world.kind == "route_closed" and action == 0:
            new = new._replace(pointer=world.redirect, published=0, closed=state.tick > 0)
        else:
            found = action == target
    if found:
        return None, 1. - READ_COST
    return (None if new.tick == BUDGET else new), -READ_COST


def lookup(state):
    if state.kind == "same_title":
        if state.authority >= 0:
            return state.authority
        if state.copies:
            return RECEIPT
    if state.kind == "late_notice" and state.tick == 1:
        return NOTICE
    if state.pointer >= 0 and not state.reads & (1 << state.pointer):
        return state.pointer
    return next((route for route in ROUTES if not state.reads & (1 << route)), 0)


def training_transitions():
    rng = random.Random(BEHAVIOR_SEED)
    for kind in KINDS:
        for world, _ in worlds(TRAIN_PER_KIND, TRAIN_SEED, kind):
            state = State(kind)
            while state is not None:
                action = lookup(state) if rng.random() < 0.4 else rng.choice(READS)
                target, reward = step(world, state, action)
                yield state, action, target, reward
                state = target


def fit(experience):
    counts = defaultdict(dict)
    for state, action, target, reward in experience:
        counts[state].setdefault(action, Counter())[target, reward] += 1

    @lru_cache(maxsize=None)
    def planned(state):
        if state is None:
            return 0., STOP
        if state not in counts:
            return 0., lookup(state)
        values = [(0., STOP)]
        for action, transitions in counts[state].items():
            mean = sum(n * (reward + planned(target)[0])
                       for (target, reward), n in transitions.items()) / sum(transitions.values())
            values.append((mean, action))
        return max(values, key=lambda row: row[0])

    policies = {"lookup": lookup, "planner": lambda state: planned(state)[1]}
    for seed in RL_SEEDS:
        rng = random.Random(seed)
        values, visits = defaultdict(float), Counter()
        for _ in range(UPDATES):
            state, action, target, reward = rng.choice(experience)
            key = state, action
            visits[key] += 1
            future = max((values[target, option] for option in counts.get(target, {})), default=0.)
            speed = min(0.5, visits[key] ** -0.61)
            values[key] += speed * (reward + max(0., future) - values[key])

        table = {state: max((STOP, *options), key=lambda action: values[state, action])
                 for state, options in counts.items()}
        policies[f"rl_{seed}"] = lambda state, table=table: table.get(state, lookup(state))
    return policies


def evaluate(policy, cases, evidence):
    counts = Counter()
    outcomes = []
    rule = RULES["pr_changes_lead_files", PR12_SUBJECT]
    for world, value in cases:
        state = State(world.kind)
        found = False
        reads = 0
        while state is not None:
            action = policy(state)
            reads += action != STOP
            state, reward = step(world, state, action)
            found = reward > 0

        def read(file):
            if found and file == PR12_FILE:
                return evidence
            return None, None, "The search did not retrieve the authoritative file list."

        claim = {"id": "lead-directory-change", "kind": "pr_changes_lead_files",
                 "subject": PR12_SUBJECT, "source": rule.citation, "value": value}
        status = check_report({"claims": [claim]}, read)["claims"][0]["status"]
        expected = MISMATCH if value else MATCH
        counts["reads"] += reads
        counts["resolved"] += status == expected
        counts["wrong_verdicts"] += status not in (expected, UNCHECKED)
        counts["unchecked"] += status == UNCHECKED
        counts["held_back"] += status == UNCHECKED and world.routes[-1] == -1
        outcomes.append(round(int(status == expected) - READ_COST * reads, 5))
    n = len(cases)
    return {"cases": n, "resolved": counts["resolved"], "unchecked": counts["unchecked"],
            "unchecked_source_unavailable": counts["held_back"], "wrong_verdicts": counts["wrong_verdicts"],
            "reads": counts["reads"], "mean_reads": round(counts["reads"] / n, 5),
            "mean_reward": round((counts["resolved"] - READ_COST * counts["reads"]) / n, 5)}, outcomes


def main():
    evidence = source_reader(ROOT)(PR12_FILE)
    if evidence[2] or RULES["pr_changes_lead_files", PR12_SUBJECT].read(evidence[0]) is not False:
        raise SystemExit("Expected the reviewed frozen PR #12 changed-file list.")
    experience = list(training_transitions())
    policies = fit(experience)
    results = {}
    for kind in KINDS:
        held_out = list(worlds(TEST_PER_KIND, TEST_SEED, kind))
        evaluated = {name: evaluate(policy, held_out, evidence) for name, policy in policies.items()}
        _, baseline = evaluated["planner"]
        results[kind] = {}
        for name, (summary, scores) in evaluated.items():
            wins = sum(score > reference for score, reference in zip(scores, baseline))
            losses = sum(score < reference for score, reference in zip(scores, baseline))
            summary["reward_vs_planner"] = {"wins": wins, "ties": len(scores) - wins - losses, "losses": losses}
            results[kind][name] = summary
    output = {"evidence_sha256": evidence[1], "train_seed": TRAIN_SEED, "test_seed": TEST_SEED,
              "training_worlds": TRAIN_PER_KIND * len(KINDS), "training_transitions": len(experience),
              "behavior_seed": BEHAVIOR_SEED, "rl_seeds": RL_SEEDS, "rl_updates": UPDATES,
              "budget": BUDGET, "read_cost": READ_COST, "results": results}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
