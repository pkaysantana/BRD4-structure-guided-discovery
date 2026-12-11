#!/usr/bin/env python3
"""Controlled CLI for preparing, approving, dry-running, and executing Phase 4 GPU jobs.

Intended for the Legion WSL2 Ubuntu GPU host (RTX 5070 Ti + /workspace/boltz-cache-v2.2.1).
Does NOT execute Boltz unless ``run`` is explicitly called on a bundle that has a valid,
contemporaneous ``approval.json`` + ``approval.sha256`` receipt.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from brd4_analysis.phase4.runner import (
    DEFAULT_WSL_BOLTZ_BIN,
    PHASE4_OUTPUT_ROOT,
    execute_phase4_bundle,
    prepare_phase4_bundle,
    record_approval_receipt,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 4 controlled Boltz-2 GPU runner.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prepare", help="Prepare an immutable Phase 4 bundle offline.")
    p_prep.add_argument("plan_json", type=Path)
    p_prep.add_argument("--output-root", type=Path, default=PHASE4_OUTPUT_ROOT)
    p_prep.add_argument("--boltz-bin", default=DEFAULT_WSL_BOLTZ_BIN)

    p_app = sub.add_parser("approve", help="Record contemporaneous approval.json + approval.sha256.")
    p_app.add_argument("bundle_dir", type=Path)
    p_app.add_argument("--approver", required=True)
    p_app.add_argument("--note", required=True)

    p_dry = sub.add_parser("dry-run", help="Verify bundle and print planned commands without running.")
    p_dry.add_argument("bundle_dir", type=Path)

    p_run = sub.add_parser("run", help="Execute an explicitly approved Phase 4 bundle on GPU.")
    p_run.add_argument("bundle_dir", type=Path)
    p_run.add_argument("--cache-dir", type=Path, default=None)
    p_run.add_argument("--sample-interval", type=float, default=3.0)

    args = parser.parse_args(argv)
    try:
        if args.cmd == "prepare":
            out = prepare_phase4_bundle(
                args.plan_json, output_root=args.output_root, boltz_bin=args.boltz_bin
            )
            print(json.dumps({"prepared_bundle": str(out)}, indent=2))
        elif args.cmd == "approve":
            out = record_approval_receipt(args.bundle_dir, approver=args.approver, note=args.note)
            print(json.dumps({"approval_receipt": str(out)}, indent=2))
        elif args.cmd == "dry-run":
            res = execute_phase4_bundle(args.bundle_dir, dry_run=True)
            print(json.dumps(res, indent=2, sort_keys=True))
        elif args.cmd == "run":
            res = execute_phase4_bundle(
                args.bundle_dir,
                dry_run=False,
                cache_dir=args.cache_dir,
                sample_interval_s=args.sample_interval,
            )
            print(json.dumps(res, indent=2, sort_keys=True))
            return 0 if res["jobs_succeeded"] == res["jobs_attempted"] else 1
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
