"""Check structured report claims against registered Yash sources, read-only."""

import argparse
from collections import Counter
import csv
from dataclasses import dataclass
from decimal import Decimal
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from typing import Callable


MATCH = "MATCHES RECORD"
MISMATCH = "MISMATCH"
UNCHECKED = "NOT CHECKED"
ABSENT = object()
SUMMARY = "designs/design-3/selection/summary.json"
DESIGN_TWO = "designs/design-2/README.md"
SAMPLES = "data/samples.tsv"
DESIGN_TWO_RUN = "designs/design-2/execution/completion-audit.json"
DESIGN_THREE_RUN = "designs/design-3/execution/modal.json"
RECORDED_ATTEMPT = "design-3-final-20261116/attempt-01"
PROVENANCE = "provenance/README.md"
PR12_FILE = "docs/examples/pr-12-changed-files.json"
PR12_BASE = "4a928886615a0ce8d10fb1a09bfd02fdc6b24d87"
PR12_HEAD = "c40b33bffd577b0919799e51d2bc9bf597d8ce33"
PR12_SUBJECT = f"popvax/yash/pull/12@{PR12_HEAD}/designs/design-3"
REVIEWED_SCOPE_KINDS = {"sample_role", "sample_collection_date", "sample_alias", "coordinate_equivalence",
                        "run_status", "run_attempt", "live_run_status", "stale_evidence"}


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def invalid_constant(value):
    raise ValueError(f"non-JSON numeric constant: {value}")


def parse_json(text):
    return json.loads(text, parse_int=Decimal, parse_float=Decimal,
                      parse_constant=invalid_constant, object_pairs_hook=unique_object)


def value_at(record, field):
    for key in field.split("."):
        if not isinstance(record, dict) or key not in record:
            return ABSENT
        record = record[key]
    return record


def valid_repo_path(path):
    return isinstance(path, str) and "\\" not in path and all(
        part not in {"", ".", ".."} for part in path.split("/"))


def pr12_changes_lead(data):
    if (value_at(data, "repository") != "popvax/yash"
            or value_at(data, "pull_request") != Decimal(12)
            or value_at(data, "base_sha") != PR12_BASE
            or value_at(data, "head_sha") != PR12_HEAD):
        return ABSENT
    files = value_at(data, "files")
    count = value_at(data, "changed_files")
    if (not isinstance(files, list) or not files or not isinstance(count, Decimal)
            or count != len(files)):
        return ABSENT

    paths = set()
    changed = False
    for entry in files:
        path = value_at(entry, "path")
        status = value_at(entry, "status")
        previous = value_at(entry, "previous_path")
        if (not valid_repo_path(path) or path in paths or status not in (
                "added", "removed", "modified", "renamed", "copied", "changed")):
            return ABSENT
        if status == "renamed" and not valid_repo_path(previous):
            return ABSENT
        paths.add(path)
        changed |= path.startswith("designs/design-3/") or (
            status == "renamed" and previous.startswith("designs/design-3/"))
    return changed


@dataclass(frozen=True)
class Rule:
    file: str
    field: str
    value_type: type
    pattern: str = ""
    convert: Callable = str
    extract: Callable = None

    @property
    def citation(self):
        return {"file": self.file, "field": self.field}

    def read(self, data):
        if self.extract is not None:
            return self.extract(data)
        if not self.pattern:
            return value_at(data, self.field)
        matches = list(re.finditer(self.pattern, data, re.MULTILINE))
        return self.convert(matches[0].group(1)) if len(matches) == 1 else ABSENT


def sample_field(label, field):
    def read(text):
        rows = csv.DictReader(io.StringIO(text), delimiter="\t")
        headers = rows.fieldnames or []
        if headers.count("sample_label") != 1 or headers.count(field) != 1:
            return ABSENT
        matches = [row[field] for row in rows if row["sample_label"] == label]
        return matches[0] if len(matches) == 1 and matches[0] else ABSENT
    return read


def run_attempt(data):
    root = value_at(data, "root")
    if not isinstance(root, str) or len(root.split("/")) < 3:
        return ABSENT
    return "/".join(root.split("/")[-2:])


CURRENT_LEAD_RULE = Rule(
    "README.md", "lead design declaration", str,
    r"^\*\*\[(Design #(\d+))\]\(designs/design-\2/README\.md\) is the lead design:\*\*")
HISTORICAL_LEAD_RULE = Rule(
    PROVENANCE, "historical lead label", bool,
    r"^- \[Lead (Design #(\d+))\]\(\.\./designs/design-\2/README\.md\)")


# Each binding identifies a published field for one exact subject. These do not
# define aliases, coordinate translations or equivalence across scopes.
RULES = {
    ("region_count", "design-2"): Rule(
        DESIGN_TWO, "recorded region count", Decimal, r"It contains \*\*(\d+) regions of", Decimal),
    ("region_count", "design-3"): Rule(SUMMARY, "regions", Decimal),
    ("expression_value", "design-3/H2BC12/supplied_expression"): Rule(
        SUMMARY, "H2BC12_expression_missing", Decimal),
    ("fresh_inference", "design-3/RNA_admission"): Rule(
        SUMMARY, "RNA_admission.new_model_inference", bool),
    ("fresh_raw_processing", "design-3/selection"): Rule(SUMMARY, "new_raw_read_processing", bool),
    ("current_lead", "yash"): CURRENT_LEAD_RULE,
    ("new_finding", "design-3/H2BC12/supplied_expression_missing"): Rule(
        "README.md", "published missing-expression statement", bool,
        r"\b(H2BC12 is included with expression left missing\.)", lambda _: False),
    ("pr_changes_lead_files", PR12_SUBJECT): Rule(
        PR12_FILE, "files", bool, extract=pr12_changes_lead),
    ("run_status", "design-2/completion-audit"): Rule(DESIGN_TWO_RUN, "status", str),
    ("run_status", RECORDED_ATTEMPT): Rule(DESIGN_THREE_RUN, "status", str),
    ("run_attempt", "design-3/recorded-execution"): Rule(DESIGN_THREE_RUN, "root", str, extract=run_attempt),
    ("stale_evidence", "provenance/lead-design"): HISTORICAL_LEAD_RULE,
    **{(kind, label): Rule(SAMPLES, f"{label}.{field}", str, extract=sample_field(label, field))
       for label in ("TN25-112103", "TN25-112103-N")
       for kind, field in (("sample_role", "role"), ("sample_collection_date", "collection_date"))},
}


def source_reader(root):
    @lru_cache(maxsize=None)
    def read(file):
        try:
            path = (root / file).resolve(strict=True)
            if not path.is_relative_to(root):
                raise ValueError("registered source resolves outside the checkout")
            raw = path.read_bytes()
            text = raw.decode("utf-8-sig")
            data = parse_json(text) if path.suffix == ".json" else text
            if file == SUMMARY:
                name = value_at(data, "name")
                if not isinstance(name, str) or name.split(" \u2014 ", 1)[0] != "Design #3":
                    raise ValueError("expected the Design #3 selection summary")
            if file == DESIGN_TWO_RUN and value_at(data, "design_id") != "design-2":
                raise ValueError("expected the Design #2 completion audit")
            if file == DESIGN_THREE_RUN and run_attempt(data) != RECORDED_ATTEMPT:
                raise ValueError("expected the registered Design #3 attempt")
            return data, hashlib.sha256(raw).hexdigest(), None
        except (OSError, ValueError, ArithmeticError) as error:
            return None, None, str(error)
    return read


def display_value(value):
    # Keep exact-decimal values lossless in the JSON output.
    return str(value) if isinstance(value, Decimal) else value


def valid_value(kind, value, value_type):
    if kind == "expression_value" and value is None:
        return True
    if not isinstance(value, value_type):
        return False
    if isinstance(value, Decimal):
        return value.is_finite() and (
            kind != "region_count" or (value >= 0 and value == value.to_integral_value()))
    return True


def check_claim(claim, read):
    kind, subject = claim.get("kind"), claim.get("subject")
    result = {"id": claim["id"], "eligible": False}

    def verdict(status, reason):
        return {**result, "status": status, "reason": reason, "needs_review": status != MATCH}

    def unregistered_scope(reason):
        if kind in REVIEWED_SCOPE_KINDS:
            result["maintainer_approval_reason"] = "Confirm an authoritative source and exact scope before adding a rule."
        return verdict(UNCHECKED, reason)

    if not isinstance(kind, str) or not isinstance(subject, str):
        return verdict(UNCHECKED, "Claim must identify a kind and exact subject.")
    result.update(kind=kind, subject=subject)
    rule = RULES.get((kind, subject))
    if rule is None:
        return unregistered_scope("No rule for this claim kind and exact scope.")
    result.update(eligible=True, expected_source=rule.citation)

    if set(claim) - {"id", "kind", "subject", "source", "value"}:
        return unregistered_scope("Additional claim context requires human review.")

    reported = claim.get("value", ABSENT)
    if not valid_value(kind, reported, rule.value_type):
        return verdict(UNCHECKED, "Claim value is absent or invalid for this check.")
    result["reported"] = display_value(reported)
    cited = claim.get("source")
    if cited != rule.citation:
        if any(cited == other.citation for (other_kind, _), other in RULES.items() if other_kind == kind):
            result["cited_source"] = cited
            return verdict(MISMATCH, "Cited source is registered for a different scope.")
        if isinstance(cited, dict) and cited:
            return unregistered_scope("Missing or unregistered citation for this scope.")
        return verdict(UNCHECKED, "Missing or unregistered citation for this scope.")

    data, digest, error = read(rule.file)
    if error is not None:
        return verdict(UNCHECKED, f"Cannot read registered source: {error}")
    result["source_sha256"] = digest
    recorded = rule.read(data)
    if kind == "expression_value":
        if recorded is not True:
            return verdict(UNCHECKED, "The summary does not establish a missing measurement or give its value.")
        recorded = None
    elif kind == "stale_evidence" and isinstance(recorded, str):
        data, digest, error = read(CURRENT_LEAD_RULE.file)
        if error is not None:
            return verdict(UNCHECKED, f"Cannot read current lead declaration: {error}")
        result["comparison_source"] = {**CURRENT_LEAD_RULE.citation, "sha256": digest}
        current = CURRENT_LEAD_RULE.read(data)
        if not isinstance(current, str):
            return unregistered_scope("Current lead declaration is absent or ambiguous.")
        result.update(cited_lead=recorded, current_lead=current)
        recorded = recorded != current
    if not valid_value(kind, recorded, rule.value_type):
        return unregistered_scope("Registered field is absent, ambiguous, or has the wrong type.")

    result["recorded"] = display_value(recorded)
    if reported == recorded:
        return verdict(MATCH, "Reported value agrees with the registered source.")
    if kind == "expression_value":
        return verdict(MISMATCH, "The source explicitly records a missing measurement.")
    if kind == "new_finding":
        return verdict(MISMATCH, "The finding is already documented in the registered source.")
    if kind == "stale_evidence":
        return verdict(MISMATCH, "The stated freshness differs from the lead-label comparison.")
    return verdict(MISMATCH, "Reported value differs from the registered source.")


def pending_approvals(actions):
    """List proposed actions for a person to approve outside this command."""
    if not isinstance(actions, list):
        raise ValueError("proposed_actions must be an array")
    seen = set()
    pending = []
    for item in actions:
        if not isinstance(item, dict) or set(item) != {"id", "action"}:
            raise ValueError("each proposed action must specify only id and action")
        action_id, action = item["id"], item["action"]
        if not isinstance(action_id, str) or not action_id.strip() or action_id in seen:
            raise ValueError("each proposed action must have a unique, nonempty string ID")
        if not isinstance(action, str) or not action.strip():
            raise ValueError("each proposed action must have a nonempty description")
        seen.add(action_id)
        pending.append({"id": action_id, "action": action})
    return pending


def check_report(report, read):
    claims = report.get("claims") if isinstance(report, dict) else None
    if not isinstance(claims, list) or not claims:
        raise ValueError("report must contain a nonempty claims array")
    approvals = pending_approvals(report.get("proposed_actions", []))
    seen = set()
    results = []
    for claim in claims:
        claim_id = claim.get("id") if isinstance(claim, dict) else None
        if not isinstance(claim_id, str) or not claim_id.strip() or claim_id in seen:
            raise ValueError("each claim must be an object with a unique, nonempty string ID")
        seen.add(claim_id)
        results.append(check_claim(claim, read))

    counts = Counter(result["status"] for result in results)
    review = [result["id"] for result in results if result["needs_review"]]
    maintainer = [{"claim_id": row["id"], "reason": row["maintainer_approval_reason"]}
                  for row in results if "maintainer_approval_reason" in row]
    sources = {row["expected_source"]["file"]: row["source_sha256"]
               for row in results if "source_sha256" in row}
    sources.update({source["file"]: source["sha256"] for row in results
                    if (source := row.get("comparison_source"))})
    files_checked = [{"file": name, "sha256": sources[name]} for name in sorted(sources)]
    return {"summary": {"total": len(results), "eligible": sum(row["eligible"] for row in results),
                        "checked": counts[MATCH] + counts[MISMATCH], "matches": counts[MATCH],
                        "mismatches": counts[MISMATCH], "not_checked": counts[UNCHECKED],
                        "files_checked": files_checked, "needs_review": review,
                        "needs_approval": approvals, "needs_maintainer_approval": maintainer}, "claims": results}


def review_literal(value):
    # Keep report-supplied text from becoming Markdown or spanning multiple lines.
    serialized = json.dumps(value, ensure_ascii=True).replace("`", r"\u0060")
    return f"`{serialized}`"


def render_review(output, report_hash):
    summary = output["summary"]
    lines = ["# Before-sharing review", "", f"Report SHA-256 `{report_hash}`", "",
             f"Checked **{summary['checked']} of {summary['eligible']} eligible claims** "
             f"({summary['total']} submitted).",
             f"Matches **{summary['matches']}**, mismatches **{summary['mismatches']}**, "
             f"unchecked **{summary['not_checked']}**."]
    review = []
    for row in output["claims"]:
        if row["needs_review"]:
            entry = f"- {review_literal(row['id'])} **{row['status']}** {review_literal(row['reason'])}"
            source = row.get("expected_source")
            if source:
                entry += f" (registered field {review_literal(source['file'] + '#' + source['field'])})"
            review.append(entry)
    sections = (
        ("Files checked", [f"- {review_literal(row['file'])} SHA-256 `{row['sha256']}`"
                           for row in summary["files_checked"]]),
        ("Claims needing review", review),
        ("Proposed actions needing approval", [
            f"- {review_literal(row['id'])} {review_literal(row['action'])}"
            for row in summary["needs_approval"]]),
        ("Mappings needing maintainer approval", [
            f"- {review_literal(row['claim_id'])} {review_literal(row['reason'])}"
            for row in summary["needs_maintainer_approval"]]),
    )
    for heading, entries in sections:
        lines.extend(("", f"## {heading}", ""))
        lines.extend(entries or ["None listed."])
    lines.extend(("", "This report records checks and pending decisions. Approval happens outside this command."))
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--yash-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--format", choices=("json", "markdown"), default="json")
    args = parser.parse_args()
    try:
        raw = args.report.read_bytes()
        report = parse_json(raw.decode("utf-8-sig"))
        output = check_report(report, source_reader(args.yash_root.resolve()))
    except (OSError, ValueError, ArithmeticError) as error:
        print(f"Cannot check report: {error}", file=sys.stderr)
        return 2

    if args.format == "markdown":
        print(render_review(output, hashlib.sha256(raw).hexdigest()))
    else:
        print(json.dumps(output, indent=2))
    summary = output["summary"]
    return int(bool(summary["needs_review"] or summary["needs_approval"]))


if __name__ == "__main__":
    sys.exit(main())
