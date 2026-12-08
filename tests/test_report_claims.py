"""Offline regression tests for report review and the original audit controls."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "docs/examples"
CHECKER = ROOT / "tools/report_claims.py"
sys.path.insert(0, str(ROOT / "src"))
from yash_vaccine.catalog import load


class ReportClaimsTests(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name)

    def run_checker(self, path, *flags):
        return subprocess.run([sys.executable, "-B", str(CHECKER), "--report", str(path), *flags],
                              capture_output=True, text=True, encoding="utf-8")

    def run_example(self, name, expected_summary):
        result = self.run_checker(EXAMPLES / name)
        self.assertEqual(result.returncode, 1, result.stderr)
        output = json.loads(result.stdout)
        summary = output["summary"]
        self.assertEqual(tuple(summary[key] for key in ("matches", "mismatches", "not_checked")), expected_summary)
        return output

    def draft(self, **overrides):
        base = json.loads((EXAMPLES / "report-claims.json").read_text(encoding="utf-8"))
        path = self.scratch / "report.json"
        report = {"claims": [base["claims"][0]], **overrides}
        path.write_bytes(json.dumps(report, indent=2).replace("\n", "\r\n").encode("ascii"))
        return path

    def test_example_separates_missing_zero_review_and_approval(self):
        output = self.run_example("report-claims.json", (7, 7, 3))
        summary = output["summary"]
        claims = {row["id"]: row for row in output["claims"]}
        self.assertIsNone(claims["missing-measurement"]["recorded"])
        self.assertEqual(claims["zero-for-missing"]["status"], "MISMATCH")
        self.assertEqual(claims["cached-called-fresh"]["status"], "MISMATCH")
        self.assertEqual(claims["unregistered-citation"]["status"], "NOT CHECKED")
        self.assertEqual(len(summary["needs_review"]), 10)
        self.assertEqual([row["id"] for row in summary["needs_approval"]],
                         ["share-example-report", "edit-protected-record"])
        self.assertEqual(len(summary["files_checked"]), 3)
        for evidence in summary["files_checked"]:
            self.assertEqual(evidence["sha256"], hashlib.sha256((ROOT / evidence["file"]).read_bytes()).hexdigest())

    def test_scope_example_checks_staleness_and_equal_value_from_wrong_run(self):
        output = self.run_example("report-scope-claims.json", (7, 5, 4))
        claims = {row["id"]: row for row in output["claims"]}
        self.assertEqual(claims["same-role-with-wrong-sample-citation"]["status"], "MISMATCH")
        self.assertEqual(claims["same-status-from-wrong-run"]["status"], "MISMATCH")
        stale = claims["provenance-label-is-stale"]
        self.assertEqual((stale["cited_lead"], stale["current_lead"]), ("Design #2", "Design #3"))
        self.assertEqual({item["claim_id"] for item in output["summary"]["needs_maintainer_approval"]},
                         {"unapproved-sample-alias", "unapproved-coordinate-equivalence",
                          "recorded-status-called-live", "unregistered-sample"})

    def test_pinned_pr_file_scope(self):
        output = self.run_example("pr-12-claims.json", (1, 1, 1))
        self.assertEqual([row["status"] for row in output["claims"]],
                         ["MATCHES RECORD", "MISMATCH", "NOT CHECKED"])
        self.assertFalse(output["claims"][0]["recorded"])
        self.assertEqual(len(output["summary"]["files_checked"]), 1)

    def test_markdown_approval_only_has_same_exit_and_exact_report_digest(self):
        path = self.draft(proposed_actions=[{"id": "publish", "action": "Share only after review"}])
        raw = path.read_bytes()
        json_result = self.run_checker(path)
        review = self.run_checker(path, "--format", "markdown")
        self.assertEqual((json_result.returncode, review.returncode), (1, 1))
        self.assertIn(hashlib.sha256(raw).hexdigest(), review.stdout)
        self.assertIn("## Claims needing review\n\nNone listed.", review.stdout)
        self.assertIn('## Proposed actions needing approval\n\n- `"publish"`', review.stdout)
        self.assertIn("## Mappings needing maintainer approval\n\nNone listed.", review.stdout)
        self.assertEqual(path.read_bytes(), raw)

    def test_markdown_displays_scope_notes_and_neutralizes_action_markup(self):
        path = self.draft(claims=[{"id": "alias", "kind": "sample_alias", "subject": "unknown"}],
                          proposed_actions=[{"id": "share", "action": "`\n## Fake heading\n![x](https://example.invalid)"}])
        result = self.run_checker(path, "--format", "markdown")
        self.assertEqual(result.returncode, 1)
        self.assertIn('## Mappings needing maintainer approval\n\n- `"alias"`', result.stdout)
        self.assertNotIn("\n## Fake heading", result.stdout)
        self.assertIn(r"\u0060\n## Fake heading", result.stdout)

    def test_exit_codes_for_clean_report_and_invalid_approval(self):
        path = self.draft()
        self.assertEqual(self.run_checker(path, "--format", "markdown").returncode, 0)
        for actions in ([{"id": "publish", "action": "Share", "approved": True}],
                        [{"id": "publish", "action": "Share"}] * 2):
            with self.subTest(actions=actions):
                invalid = self.run_checker(self.draft(proposed_actions=actions), "--format", "markdown")
                self.assertEqual(invalid.returncode, 2)
                self.assertEqual(invalid.stdout, "")

    def test_unavailable_source_is_unchecked_and_absent_from_file_list(self):
        result = self.run_checker(self.draft(), "--yash-root", str(self.scratch))
        self.assertEqual(result.returncode, 1)
        output = json.loads(result.stdout)
        self.assertEqual(output["claims"][0]["status"], "NOT CHECKED")
        self.assertEqual(output["summary"]["files_checked"], [])

    def test_catalog_detects_one_byte_edit_and_passes_after_restoration(self):
        data = self.scratch / "data"
        data.mkdir()
        source = data / "demo.tsv"
        original = b"sample\tvalue\nexample\t5\n"
        source.write_bytes(original)
        digest = hashlib.sha256(original).hexdigest()
        (data / "files.tsv").write_text(
            "file_id\tbytes\tsha256\tstorage_key\trepository_path\n"
            f"demo\t{len(original)}\t{digest}\t\tdata/demo.tsv\n", encoding="ascii")
        self.assertEqual(len(load(self.scratch, check_local=True)), 1)
        source.write_bytes(original.replace(b"5", b"6"))
        with self.assertRaisesRegex(ValueError, "Catalog file changed"):
            load(self.scratch, check_local=True)
        source.write_bytes(original)
        self.assertEqual(len(load(self.scratch, check_local=True)), 1)

    def test_existing_verifier_refuses_optimized_python(self):
        env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
        optimized = subprocess.run([sys.executable, "-B", "-O", "-m", "yash_vaccine.cli", "verify"],
                                   cwd=ROOT, env=env, capture_output=True, text=True)
        self.assertEqual(optimized.returncode, 1, optimized.stderr)
        self.assertIn("Rerun without -O/PYTHONOPTIMIZE", optimized.stderr)


if __name__ == "__main__":
    unittest.main()
