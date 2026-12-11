"""Offline unit tests for the Phase 4 controlled GPU runner (zero real GPU calls)."""

from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json
from brd4_analysis.phase4.runner import (
    EXPECTED_CACHE_ASSETS,
    execute_phase4_bundle,
    prepare_phase4_bundle,
    record_approval_receipt,
    verify_approval_receipt,
    verify_phase4_bundle,
)

MULTISEED_PLAN = PROJECT_ROOT / "configs/phase4/4men_multiseed_plan.json"
ABLATION_PLAN = PROJECT_ROOT / "configs/phase4/4men_msa_ablation_plan.json"
HELDOUT_PLAN = PROJECT_ROOT / "configs/phase4/heldout_post2023_plan.json"


def _make_fake_cache(tmp_path: Path, monkeypatch) -> Path:
    cache = tmp_path / "fake-boltz-cache"
    (cache / "mols").mkdir(parents=True)
    digests = {}
    for name in EXPECTED_CACHE_ASSETS:
        p = cache / name
        p.write_bytes(f"synthetic-{name}".encode("utf-8"))
        import hashlib
        digests[name] = hashlib.sha256(p.read_bytes()).hexdigest()
    monkeypatch.setattr("brd4_analysis.phase4.runner.EXPECTED_CACHE_ASSETS", digests)
    return cache


def test_prepare_multiseed_and_ablation_bundles_and_block_pending_heldout(tmp_path):
    # Pending-MSA held-out plan must be rejected from preparation.
    with pytest.raises(ValueError, match="pending MSAs"):
        prepare_phase4_bundle(HELDOUT_PLAN, output_root=tmp_path)

    # Multiseed plan prepares cleanly with 5 jobs x 5 samples and cannot be overwritten.
    ms_dir = prepare_phase4_bundle(MULTISEED_PLAN, output_root=tmp_path)
    verify_phase4_bundle(ms_dir)
    jobs = read_json(ms_dir / "jobs.json")["jobs"]
    assert len(jobs) == 5
    assert all(j["diffusion_samples"] == 5 for j in jobs)
    with pytest.raises(FileExistsError):
        prepare_phase4_bundle(MULTISEED_PLAN, output_root=tmp_path)

    # MSA ablation plan prepares 3 arms x 3 seeds = 9 jobs with exact 64-record shallow A3M.
    ab_dir = prepare_phase4_bundle(ABLATION_PLAN, output_root=tmp_path)
    verify_phase4_bundle(ab_dir)
    ab_jobs = read_json(ab_dir / "jobs.json")["jobs"]
    assert len(ab_jobs) == 9
    shallow_a3m = (ab_dir / "inputs/arm_shallow_64.a3m").read_text(encoding="utf-8")
    assert sum(1 for line in shallow_a3m.splitlines() if line.startswith(">")) == 64
    empty_yaml = read_json(ab_dir / "inputs/arm_single_sequence.yaml")
    assert empty_yaml["sequences"][0]["protein"]["msa"] == "empty"


def test_runner_refuses_live_execution_without_valid_contemporaneous_approval(tmp_path, monkeypatch):
    bundle = prepare_phase4_bundle(MULTISEED_PLAN, output_root=tmp_path)
    cache = _make_fake_cache(tmp_path, monkeypatch)

    # Dry-run succeeds without approval and runs zero subprocesses.
    dry = execute_phase4_bundle(bundle, dry_run=True)
    assert dry["dry_run"] is True
    assert dry["job_count"] == 5
    assert dry["reproducibility_env"]["HF_HUB_OFFLINE"] == "1"

    # Live run without approval receipt must fail.
    with pytest.raises(ValueError, match="approval"):
        execute_phase4_bundle(bundle, dry_run=False, cache_dir=cache)

    # Recording an approval receipt validates cleanly.
    record_approval_receipt(bundle, approver="Don Aborah", note="Approved 5x5 control")
    assert verify_approval_receipt(bundle)["execution_authorized"] is True

    # Tampering with approval.json breaks approval.sha256 verification.
    (bundle / "approval.json").write_bytes((bundle / "approval.json").read_bytes() + b" ")
    with pytest.raises(ValueError, match="approval.sha256"):
        execute_phase4_bundle(bundle, dry_run=False, cache_dir=cache)


def test_mocked_live_execution_captures_logs_vram_and_preserves_frozen_manifest(tmp_path, monkeypatch):
    bundle = prepare_phase4_bundle(ABLATION_PLAN, output_root=tmp_path)
    cache = _make_fake_cache(tmp_path, monkeypatch)
    record_approval_receipt(bundle, approver="Don Aborah", note="Approved MSA ablation")

    calls = []

    def fake_run(argv, *, cwd, env, stdout, stderr, timeout, check):
        calls.append((argv, env["HF_HUB_OFFLINE"], env["PYTHONHASHSEED"]))
        stdout.write(b"mock boltz complete\n")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(subprocess, "run", fake_run)
    monkeypatch.setattr("brd4_analysis.phase4.runner._sample_vram_mib", lambda: 6850)

    res = execute_phase4_bundle(bundle, dry_run=False, cache_dir=cache, sample_interval_s=0.05)
    assert res["dry_run"] is False
    assert res["jobs_attempted"] == 9
    assert res["jobs_succeeded"] == 9
    assert len(calls) == 9
    assert all(offline == "1" and pyhash == "0" for _, offline, pyhash in calls)
    assert (bundle / "run_summary.json").is_file()
    # Frozen manifest remains completely unmodified after execution.
    verify_phase4_bundle(bundle)
