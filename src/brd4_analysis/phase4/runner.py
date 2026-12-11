"""Controlled Phase 4 bundle preparation, contemporaneous approval, and GPU execution runner.

Enforces strict Phase 4 governance:
  * Refuses to prepare plans with pending MSAs or invalid schemas.
  * Creates immutable, hash-pinned bundles under ``experiments/phase4/``.
  * Refuses live GPU execution unless a matching contemporaneous approval
    receipt (``approval.json`` + ``approval.sha256``) binds the exact frozen
    ``manifest.json`` digest AND verified Boltz-2.2.1 cache assets exist.
  * Captures per-job logs, wall time, sampled GPU memory, exit codes, and
    reproducibility/offline environment flags without rewriting frozen inputs.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json, sha256, source_path, write_json
from brd4_analysis.phase4.protocol import validate_phase4_plan_file

PHASE4_OUTPUT_ROOT = PROJECT_ROOT / "experiments" / "phase4"
DEFAULT_WSL_BOLTZ_BIN = "/home/don/brd4-boltz221-cu128/bin/boltz"
DEFAULT_WSL_CACHE_DIR = "/workspace/boltz-cache-v2.2.1"

EXPECTED_CACHE_ASSETS: dict[str, str] = {
    "boltz2_conf.ckpt": "090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1",
    "boltz2_aff.ckpt": "dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e",
    "mols.tar": "39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7",
}


def phase4_source_hashes() -> dict[str, str]:
    package = Path(__file__).parent
    return {
        p.name: hashlib.sha256(p.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
        for p in sorted(package.glob("*.py"))
    }


def _write_prefix_a3m(src: Path, dst: Path, max_records: int) -> int:
    """Deterministically copy the first ``max_records`` FASTA/A3M records."""
    out_lines: list[str] = []
    count = 0
    for line in src.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if count >= max_records:
                break
            count += 1
        out_lines.append(line)
    if count == 0:
        raise ValueError(f"Empty A3M source: {src}")
    dst.write_bytes(("\n".join(out_lines) + "\n").encode("utf-8"))
    return count


def _boltz_predict_argv(
    *,
    boltz_bin: str,
    input_yaml_rel: str,
    out_dir_rel: str,
    cache_dir: str,
    seed: int,
    boltz_cfg: dict[str, Any],
    diffusion_samples: int,
    max_msa_seqs: int | None,
) -> list[str]:
    argv = [
        boltz_bin,
        "predict",
        input_yaml_rel,
        "--out_dir",
        out_dir_rel,
        "--cache",
        cache_dir,
        "--checkpoint",
        f"{cache_dir}/boltz2_conf.ckpt",
        "--model",
        boltz_cfg["model"],
        "--accelerator",
        "gpu",
        "--devices",
        "1",
        "--output_format",
        "mmcif",
        "--num_workers",
        "0",
        "--preprocessing-threads",
        "1",
        "--seed",
        str(seed),
        "--recycling_steps",
        str(boltz_cfg["recycling_steps"]),
        "--sampling_steps",
        str(boltz_cfg["sampling_steps"]),
        "--diffusion_samples",
        str(diffusion_samples),
        "--max_parallel_samples",
        str(boltz_cfg["max_parallel_samples"]),
        "--step_scale",
        str(boltz_cfg["step_scale"]),
    ]
    if max_msa_seqs is not None:
        argv += ["--max_msa_seqs", str(max_msa_seqs)]
    if boltz_cfg["no_kernels"]:
        argv.append("--no_kernels")
    return argv


def _input_doc(sequence: str, smiles: str, msa_value: str) -> dict[str, Any]:
    return {
        "version": 1,
        "sequences": [
            {"protein": {"id": "A", "sequence": sequence, "msa": msa_value}},
            {"ligand": {"id": "B", "smiles": smiles}},
        ],
    }


def prepare_phase4_bundle(
    plan_path: Path,
    *,
    output_root: Path = PHASE4_OUTPUT_ROOT,
    boltz_bin: str = DEFAULT_WSL_BOLTZ_BIN,
    root: Path = PROJECT_ROOT,
) -> Path:
    """Prepare an immutable, hash-pinned Phase 4 execution bundle offline."""
    plan_path = Path(plan_path)
    summary = validate_phase4_plan_file(plan_path, root=root)
    if not summary["ready_for_execution"]:
        raise ValueError(
            f"Plan '{summary['experiment_id']}' is not ready for execution "
            f"(pending MSAs: {summary['pending_msa_targets']})"
        )

    plan = read_json(plan_path)
    output_root = Path(output_root).resolve()
    protected = ["data", "results", "docs", "src", "tests", "experiments/phase2"]
    if output_root == root.resolve() or any(
        output_root.is_relative_to((root / name).resolve()) for name in protected
    ):
        raise ValueError("Phase 4 bundle must not overwrite Phase 1-3 or source directories")

    run_dir = output_root / plan["experiment_id"]
    run_dir.mkdir(parents=True, exist_ok=False)
    inputs_dir = run_dir / "inputs"
    inputs_dir.mkdir()

    exp_type = plan["experiment_type"]
    boltz_cfg = plan["boltz"]
    proto = plan["protocol"]
    jobs: list[dict[str, Any]] = []

    if exp_type == "multiseed_robustness":
        msa_src = source_path(plan["msa"]["file"], root)
        shutil.copyfile(msa_src, inputs_dir / "protein.a3m")
        yaml_rel = "inputs/complex.yaml"
        write_json(
            run_dir / yaml_rel,
            _input_doc(plan["protein"]["sequence"], plan["ligand"]["smiles"], "inputs/protein.a3m"),
        )
        for seed in proto["seeds"]:
            job_id = f"seed_{seed}"
            out_rel = f"outputs/{job_id}"
            jobs.append(
                {
                    "job_id": job_id,
                    "seed": seed,
                    "diffusion_samples": proto["diffusion_samples"],
                    "input_yaml": yaml_rel,
                    "out_dir": out_rel,
                    "argv": _boltz_predict_argv(
                        boltz_bin=boltz_bin,
                        input_yaml_rel=yaml_rel,
                        out_dir_rel=out_rel,
                        cache_dir=boltz_cfg["cache_dir"],
                        seed=seed,
                        boltz_cfg=boltz_cfg,
                        diffusion_samples=proto["diffusion_samples"],
                        max_msa_seqs=proto["max_msa_seqs"],
                    ),
                    "executed": False,
                }
            )
    elif exp_type == "msa_ablation":
        msa_src = source_path(plan["msa"]["file"], root)
        for arm in proto["arms"]:
            arm_id = arm["arm_id"]
            mode = arm["msa_mode"]
            if mode == "empty":
                msa_value = "empty"
            elif mode == "local_a3m":
                msa_rel = f"inputs/{arm_id}.a3m"
                shutil.copyfile(msa_src, run_dir / msa_rel)
                msa_value = msa_rel
            else:
                msa_rel = f"inputs/{arm_id}.a3m"
                _write_prefix_a3m(msa_src, run_dir / msa_rel, arm["max_msa_seqs"])
                msa_value = msa_rel
            yaml_rel = f"inputs/{arm_id}.yaml"
            write_json(
                run_dir / yaml_rel,
                _input_doc(plan["protein"]["sequence"], plan["ligand"]["smiles"], msa_value),
            )
            for seed in proto["seeds"]:
                job_id = f"{arm_id}_seed_{seed}"
                out_rel = f"outputs/{job_id}"
                jobs.append(
                    {
                        "job_id": job_id,
                        "arm_id": arm_id,
                        "msa_mode": mode,
                        "max_msa_seqs": arm["max_msa_seqs"],
                        "seed": seed,
                        "diffusion_samples": proto["diffusion_samples"],
                        "input_yaml": yaml_rel,
                        "out_dir": out_rel,
                        "argv": _boltz_predict_argv(
                            boltz_bin=boltz_bin,
                            input_yaml_rel=yaml_rel,
                            out_dir_rel=out_rel,
                            cache_dir=boltz_cfg["cache_dir"],
                            seed=seed,
                            boltz_cfg=boltz_cfg,
                            diffusion_samples=proto["diffusion_samples"],
                            max_msa_seqs=arm["max_msa_seqs"],
                        ),
                        "executed": False,
                    }
                )
    else:
        raise ValueError(f"Bundle preparation not yet implemented for {exp_type!r}")

    write_json(run_dir / "plan.json", plan)
    write_json(run_dir / "validation.json", summary)
    write_json(run_dir / "jobs.json", {"experiment_id": plan["experiment_id"], "jobs": jobs})

    artifacts = {
        p.relative_to(run_dir).as_posix(): sha256(p)
        for p in sorted(run_dir.rglob("*"))
        if p.is_file()
    }
    write_json(
        run_dir / "manifest.json",
        {
            "schema_version": 1,
            "experiment_id": plan["experiment_id"],
            "experiment_type": exp_type,
            "files": artifacts,
            "phase4_source_sha256_LF": phase4_source_hashes(),
            "prepared_utc": datetime.now(timezone.utc).isoformat(),
            "execution_authorized": False,
        },
    )
    return run_dir


def verify_phase4_bundle(bundle_dir: Path) -> dict[str, Any]:
    """Verify every frozen file and Phase 4 source digest in a prepared bundle."""
    run_dir = Path(bundle_dir).resolve()
    manifest = read_json(run_dir / "manifest.json")
    for rel, digest in manifest["files"].items():
        path = (run_dir / rel).resolve()
        if not path.is_relative_to(run_dir) or not path.is_file() or sha256(path) != digest:
            raise ValueError(f"Prepared Phase 4 bundle modified: {rel}")
    if phase4_source_hashes() != manifest["phase4_source_sha256_LF"]:
        raise ValueError("Phase 4 runner/protocol code changed since bundle preparation")
    return manifest


def record_approval_receipt(
    bundle_dir: Path,
    *,
    approver: str,
    note: str,
) -> Path:
    """Write a contemporaneous approval receipt + SHA-256 bound to manifest.json."""
    if not approver.strip() or not note.strip():
        raise ValueError("Approver and note must be non-empty")
    run_dir = Path(bundle_dir).resolve()
    manifest = verify_phase4_bundle(run_dir)
    manifest_digest = sha256(run_dir / "manifest.json")
    approval_path = run_dir / "approval.json"
    receipt = {
        "schema_version": 1,
        "experiment_id": manifest["experiment_id"],
        "manifest_sha256": manifest_digest,
        "approved_by": approver.strip(),
        "approved_utc": datetime.now(timezone.utc).isoformat(),
        "note": note.strip(),
        "execution_authorized": True,
    }
    write_json(approval_path, receipt)
    receipt_digest = sha256(approval_path)
    with (run_dir / "approval.sha256").open("xb") as handle:
        handle.write(f"{receipt_digest}  approval.json\n".encode("utf-8"))
    return approval_path


def verify_approval_receipt(bundle_dir: Path) -> dict[str, Any]:
    """Verify contemporaneous approval.json + approval.sha256 against manifest.json."""
    run_dir = Path(bundle_dir).resolve()
    approval_path = run_dir / "approval.json"
    sha_path = run_dir / "approval.sha256"
    if not approval_path.is_file() or not sha_path.is_file():
        raise ValueError("Missing contemporaneous approval receipt (approval.json / approval.sha256)")
    expected_line = sha_path.read_text(encoding="utf-8").strip().split()
    if not expected_line or expected_line[0] != sha256(approval_path):
        raise ValueError("approval.sha256 does not match approval.json")
    approval = read_json(approval_path)
    manifest = verify_phase4_bundle(run_dir)
    if approval.get("execution_authorized") is not True:
        raise ValueError("approval.json does not grant execution_authorized=True")
    if approval.get("experiment_id") != manifest["experiment_id"]:
        raise ValueError("approval.json experiment_id mismatch")
    if approval.get("manifest_sha256") != sha256(run_dir / "manifest.json"):
        raise ValueError("approval.json manifest_sha256 does not match current manifest.json")
    return approval


def verify_cache_assets(cache_dir: Path) -> dict[str, str]:
    """Verify pinned Boltz-2.2.1 cache files exist and match SHA-256 digests."""
    cache = Path(cache_dir)
    if not (cache / "mols").is_dir():
        raise ValueError(f"Missing extracted CCD directory: {cache / 'mols'}")
    verified = {}
    for name, expected in EXPECTED_CACHE_ASSETS.items():
        path = cache / name
        if not path.is_file():
            raise ValueError(f"Missing required Boltz cache asset: {path}")
        actual = sha256(path)
        if actual != expected:
            raise ValueError(f"Boltz cache asset checksum mismatch for {name}: {actual} != {expected}")
        verified[name] = actual
    return verified


def offline_repro_env(base_env: dict[str, str] | None = None) -> dict[str, str]:
    """Return environment with offline network guards and determinism settings."""
    env = dict(os.environ if base_env is None else base_env)
    env.update(
        {
            "HF_HUB_OFFLINE": "1",
            "TRANSFORMERS_OFFLINE": "1",
            "HTTP_PROXY": "http://127.0.0.1:1",
            "HTTPS_PROXY": "http://127.0.0.1:1",
            "NO_PROXY": "",
            "PYTHONHASHSEED": "0",
            "CUBLAS_WORKSPACE_CONFIG": ":4096:8",
        }
    )
    return env


def _sample_vram_mib() -> int | None:
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
            text=True,
            timeout=5,
        )
        vals = [int(line.strip()) for line in out.splitlines() if line.strip().isdigit()]
        return max(vals) if vals else None
    except Exception:
        return None


def execute_phase4_bundle(
    bundle_dir: Path,
    *,
    dry_run: bool = True,
    cache_dir: Path | None = None,
    sample_interval_s: float = 3.0,
) -> dict[str, Any]:
    """Dry-run or execute a verified, explicitly approved Phase 4 bundle."""
    run_dir = Path(bundle_dir).resolve()
    manifest = verify_phase4_bundle(run_dir)
    plan = read_json(run_dir / "plan.json")
    jobs_doc = read_json(run_dir / "jobs.json")
    env = offline_repro_env()

    if dry_run:
        return {
            "dry_run": True,
            "experiment_id": manifest["experiment_id"],
            "job_count": len(jobs_doc["jobs"]),
            "commands": [j["argv"] for j in jobs_doc["jobs"]],
            "reproducibility_env": {
                k: env[k]
                for k in (
                    "HF_HUB_OFFLINE",
                    "TRANSFORMERS_OFFLINE",
                    "PYTHONHASHSEED",
                    "CUBLAS_WORKSPACE_CONFIG",
                )
            },
        }

    approval = verify_approval_receipt(run_dir)
    resolved_cache = Path(cache_dir or plan["boltz"]["cache_dir"])
    cache_digests = verify_cache_assets(resolved_cache)

    logs_dir = run_dir / "logs"
    obs_dir = run_dir / "observations"
    logs_dir.mkdir(exist_ok=True)
    obs_dir.mkdir(exist_ok=True)

    timeout_s = float(plan["resources"]["wall_time_limit_minutes"]) * 60.0
    observations = []
    started_all = time.monotonic()

    for job in jobs_doc["jobs"]:
        remaining = max(1.0, timeout_s - (time.monotonic() - started_all))
        log_path = logs_dir / f"{job['job_id']}.log"
        stop_event = threading.Event()
        vram_samples: list[int] = []

        def _poll() -> None:
            while not stop_event.is_set():
                val = _sample_vram_mib()
                if val is not None:
                    vram_samples.append(val)
                stop_event.wait(sample_interval_s)

        poller = threading.Thread(target=_poll, daemon=True)
        poller.start()
        t0 = time.monotonic()
        started_utc = datetime.now(timezone.utc).isoformat()
        with log_path.open("wb") as log_handle:
            proc = subprocess.run(
                job["argv"],
                cwd=run_dir,
                env=env,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                timeout=remaining,
                check=False,
            )
        wall_s = round(time.monotonic() - t0, 3)
        finished_utc = datetime.now(timezone.utc).isoformat()
        stop_event.set()
        poller.join(timeout=2.0)

        obs = {
            "job_id": job["job_id"],
            "argv": job["argv"],
            "started_utc": started_utc,
            "finished_utc": finished_utc,
            "wall_seconds": wall_s,
            "exit_code": int(proc.returncode),
            "sampled_peak_device_memory_MiB": max(vram_samples) if vram_samples else None,
            "gpu_memory_samples": len(vram_samples),
            "log": log_path.relative_to(run_dir).as_posix(),
        }
        write_json(obs_dir / f"{job['job_id']}.json", obs)
        observations.append(obs)
        if proc.returncode != 0:
            break

    summary = {
        "dry_run": False,
        "experiment_id": manifest["experiment_id"],
        "approval_sha256": sha256(run_dir / "approval.json"),
        "approved_by": approval["approved_by"],
        "cache_verified": cache_digests,
        "jobs_attempted": len(observations),
        "jobs_succeeded": sum(1 for o in observations if o["exit_code"] == 0),
        "observations": observations,
    }
    write_json(run_dir / "run_summary.json", summary)
    return summary
