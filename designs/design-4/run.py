"""Plan, verify, or offline-replay Design #4 (22-region, 673-aa lead construct)."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="Run full offline verification of Design #4")
    mode.add_argument("--replay", action="store_true", help="Replay selection and PopRNA mRNA encoding into --output")
    p.add_argument("--output", type=Path, help="Fresh output directory for --replay")
    args = p.parse_args()

    if args.verify:
        subprocess.run([sys.executable, str(HERE / "verify_results.py")], check=True)
        return

    if args.replay:
        if not args.output:
            p.error("--replay requires --output DIR")
        if args.output.exists() and any(args.output.iterdir()):
            raise ValueError(f"Output directory must be empty/fresh: {args.output}")
        args.output.mkdir(parents=True, exist_ok=True)
        subprocess.run([sys.executable, str(HERE / "selection.py"), "--output", str(args.output / "selection")], check=True)
        subprocess.run([sys.executable, str(HERE / "construct/mrna/run.py"), "--output", str(args.output / "mrna")], check=True)
        subprocess.run([sys.executable, str(HERE / "verify_results.py")], check=True)
        print(json.dumps({"status": "REPLAY_VERIFIED", "design": "design-4", "output": str(args.output)}, indent=2))
        return

    policy = json.loads((HERE / "policy.json").read_text())
    print(json.dumps({
        "design": "design-4",
        "name": policy["name"],
        "regions": policy["total_regions"],
        "sources": policy["source_counts"],
        "commands": {
            "verify": "python designs/design-4/run.py --verify",
            "replay": "python designs/design-4/run.py --replay --output work/design-4-replay",
        },
    }, indent=2))


if __name__ == "__main__":
    main()
