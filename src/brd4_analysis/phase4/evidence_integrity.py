"""End-to-end SHA-256 provenance and metric-recomputation audit for Phase 3."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json, sha256
from brd4_analysis.phase2.runtime import load_runtime_manifest
from brd4_analysis.phase2.workflow import score_prediction, verify_run

PRIMARY_PHASE3_DIR = PROJECT_ROOT / "experiments" / "phase2" / "4men_msa_s20261019_v1"

REQUIRED_OUTPUT_FILES: tuple[str, ...] = (
    "logs/boltz_predict.log",
    "run_observation.json",
    "runtime.json",
    "runtime.sha256",
    "outputs/boltz_results_4men/predictions/4men/4men_model_0.cif",
    "outputs/boltz_results_4men/predictions/4men/confidence_4men_model_0.json",
    "outputs/boltz_results_4men/predictions/4men/pae_4men_model_0.npz",
    "outputs/boltz_results_4men/predictions/4men/pde_4men_model_0.npz",
    "outputs/boltz_results_4men/predictions/4men/plddt_4men_model_0.npz",
    "outputs/boltz_results_4men/processed/manifest.json",
    "outputs/boltz_results_4men/processed/records/4men.json",
    "outputs/boltz_results_4men/processed/mols/4men.pkl",
    "outputs/boltz_results_4men/processed/msa/4men_0.npz",
    "outputs/boltz_results_4men/processed/structures/4men.npz",
    "outputs/boltz_results_4men/processed/constraints/4men.npz",
    "outputs/boltz_results_4men/lightning_logs/version_0/hparams.yaml",
    "analysis/metrics.json",
)


def verify_phase3_evidence(experiment_dir: Path = PRIMARY_PHASE3_DIR) -> dict[str, Any]:
    """Verify every hash link, required artefact, and live metric recomputation."""
    run = Path(experiment_dir).resolve()
    config = verify_run(run)
    runtime = load_runtime_manifest(run, config)

    missing = [rel for rel in REQUIRED_OUTPUT_FILES if not (run / rel).is_file()]
    if missing:
        raise ValueError(f"Missing Phase 3 evidence files: {missing}")

    command_frozen = read_json(run / "command.json")["argv"]
    observation = read_json(run / "run_observation.json")
    if observation["command"] != command_frozen:
        raise ValueError("Observed command disagrees with frozen command.json")
    if observation["exit_code"] != 0:
        raise ValueError(f"Non-zero exit code recorded: {observation['exit_code']}")

    metrics = read_json(run / "analysis" / "metrics.json")
    prediction_path = (
        run / "outputs" / "boltz_results_4men" / "predictions" / "4men" / "4men_model_0.cif"
    )
    confidence_path = (
        run
        / "outputs"
        / "boltz_results_4men"
        / "predictions"
        / "4men"
        / "confidence_4men_model_0.json"
    )

    hash_checks = {
        "prediction_sha256": (metrics["prediction_sha256"], sha256(prediction_path)),
        "confidence_sha256": (metrics["confidence_sha256"], sha256(confidence_path)),
        "runtime_manifest_sha256": (metrics["runtime_manifest_sha256"], sha256(run / "runtime.json")),
        "prepared_manifest_sha256": (metrics["prepared_manifest_sha256"], sha256(run / "manifest.json")),
    }
    mismatches = {k: v for k, v in hash_checks.items() if v[0] != v[1]}
    if mismatches:
        raise ValueError(f"Phase 3 SHA-256 chain mismatch: {mismatches}")

    recomputed = score_prediction(config, prediction_path)
    return {
        "experiment_id": config["experiment_id"],
        "provenance_verified": True,
        "runtime_verified": bool(runtime),
        "required_files_checked": len(REQUIRED_OUTPUT_FILES),
        "stored_metrics": metrics,
        "recomputed_metrics": recomputed,
    }
