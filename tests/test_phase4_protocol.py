"""Strictly offline tests for Phase 4 preregistered protocol schema and plans."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json
from brd4_analysis.phase4.geometry_v2 import DEFAULT_PHASE4_LIMITS
from brd4_analysis.phase4.protocol import (
    main as protocol_cli_main,
    validate_phase4_plan,
    validate_phase4_plan_file,
)

MULTISEED_PLAN_PATH = PROJECT_ROOT / "configs" / "phase4" / "4men_multiseed_plan.json"
MSA_ABLATION_PLAN_PATH = PROJECT_ROOT / "configs" / "phase4" / "4men_msa_ablation_plan.json"


def _make_heldout_plan(*, msa_status: str = "pending_acquisition", msa_file: dict | None = None) -> dict:
    """Build a valid offline held-out post-cutoff plan for testing."""
    return {
        "schema_version": 1,
        "experiment_id": "phase4_heldout_post_cutoff_v1",
        "experiment_type": "heldout_post_cutoff",
        "requires_user_approval": True,
        "execution_authorized": False,
        "frozen_phase3_untouched": True,
        "boltz": {
            "version": "2.2.1",
            "rdkit_version": "2026.3.6",
            "model": "boltz2",
            "recycling_steps": 3,
            "sampling_steps": 200,
            "max_parallel_samples": 1,
            "step_scale": 1.5,
            "use_potentials": False,
            "no_kernels": True,
            "templates": False,
            "constraints": False,
            "affinity": False,
            "cache_dir": "/workspace/boltz-cache-v2.2.1",
        },
        "protocol": {
            "training_cutoff_date": "2023-06-01",
            "seeds": [20261019, 20261020, 20261021],
            "diffusion_samples": 5,
            "max_msa_seqs": 8192,
            "aggregation_rule": {
                "primary_selection": "top1_by_confidence_score",
                "oracle_reporting": "diagnostic_only",
                "summary_statistics": ["median", "iqr", "min", "max", "pass_rate"],
            },
            "targets": [
                {
                    "pdb_id": "9FWX",
                    "initial_release_date": "2024-07-17",
                    "ligand_ccd": "A1I1K",
                    "smiles": "C[C@H](N)C(=O)O",
                    "inchikey": "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
                    "expected_chiral_centers": 1,
                    "max_tanimoto_pre_cutoff_brd4_bd1": 0.22,
                    "deduplicated_against": ["32SC"],
                    "msa_status": msa_status,
                    "msa_file": msa_file,
                }
            ],
        },
        "metrics": {
            "geometry_validator": "phase4_geometry_v2",
            "geometry": dict(DEFAULT_PHASE4_LIMITS),
            "contact_cutoffs_A": [3.5, 4.0, 5.0],
            "primary_contact_cutoff_A": 4.0,
            "record_atom_pair_distances": True,
            "min_contact_precision": 0.7,
            "min_contact_recall": 0.7,
            "max_ligand_rmsd_A": 2.0,
            "max_protein_ca_rmsd_A": 2.0,
            "pocket_cutoff_A": 8.0,
        },
        "resources": {
            "gpu_count": 1,
            "recommended_vram_GB": 12,
            "min_ram_GB": 16,
            "min_free_disk_GB": 25,
            "wall_time_limit_minutes": 120,
            "max_cost_USD": 10,
        },
    }


@pytest.mark.parametrize(
    ("path", "expected_id", "expected_type", "expected_total"),
    [
        (MULTISEED_PLAN_PATH, "phase4_4men_multiseed_5x5_v1", "multiseed_robustness", 25),
        (MSA_ABLATION_PLAN_PATH, "phase4_4men_msa_ablation_v1", "msa_ablation", 9),
    ],
)
def test_committed_phase4_plans_validate_and_are_deterministic_lf(
    path: Path, expected_id: str, expected_type: str, expected_total: int, capsys
):
    raw = path.read_bytes()
    assert b"\r\n" not in raw, f"{path.name} must use LF line endings"
    plan = read_json(path)
    expected_bytes = (json.dumps(plan, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    assert raw == expected_bytes, f"{path.name} must be canonical sorted UTF-8 LF JSON"

    summary = validate_phase4_plan(plan)
    assert summary["valid"] is True
    assert summary["experiment_id"] == expected_id
    assert summary["experiment_type"] == expected_type
    assert summary["execution_authorized"] is False
    assert summary["requires_user_approval"] is True
    assert summary["frozen_phase3_untouched"] is True
    assert summary["ready_for_execution"] is True
    assert summary["record_atom_pair_distances"] is True
    assert summary["geometry_validator"] == "phase4_geometry_v2"
    assert summary["total_predictions"] == expected_total
    assert summary["msa_records"] == 10877

    # CLI entrypoint produces matching JSON and exits 0.
    rc = protocol_cli_main([str(path)])
    assert rc == 0
    cli_summary = json.loads(capsys.readouterr().out)
    assert cli_summary == summary


def test_committed_multiseed_and_msa_ablation_specific_details():
    ms = read_json(MULTISEED_PLAN_PATH)
    assert ms["protocol"]["seeds"][0] == 20261019
    assert len(ms["protocol"]["seeds"]) == 5
    assert ms["protocol"]["diffusion_samples"] == 5
    assert ms["protocol"]["aggregation_rule"]["primary_selection"] == "top1_by_confidence_score"
    assert ms["protocol"]["aggregation_rule"]["oracle_reporting"] == "diagnostic_only"
    assert ms["msa"]["file"]["sha256"] == "8d0374e94722d690f26a96b6539e133f55dfb11cb508083d8c12d3abac2baf53"

    ab = read_json(MSA_ABLATION_PLAN_PATH)
    assert ab["protocol"]["paired_on_identical_seeds"] is True
    assert ab["protocol"]["seeds"] == [20261019, 20261020, 20261021]
    assert ab["protocol"]["diffusion_samples"] == 1
    assert [a["arm_id"] for a in ab["protocol"]["arms"]] == [
        "arm_full_8192",
        "arm_shallow_64",
        "arm_single_sequence",
    ]
    assert ab["protocol"]["arms"][2] == {
        "arm_id": "arm_single_sequence",
        "msa_mode": "empty",
        "max_msa_seqs": None,
    }


@pytest.mark.parametrize("bad_value", [True, 0, None, "false"])
def test_rejects_execution_authorized_not_false(bad_value):
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["execution_authorized"] = bad_value
    with pytest.raises(ValueError, match="execution_authorized"):
        validate_phase4_plan(plan)


@pytest.mark.parametrize("bad_date", ["2023-06-01", "2023-05-31", "2013-09-25"])
def test_rejects_pre_cutoff_date_in_heldout_plan(bad_date):
    plan = _make_heldout_plan()
    plan["protocol"]["targets"][0]["initial_release_date"] = bad_date
    with pytest.raises(ValueError, match="training cutoff"):
        validate_phase4_plan(plan)


def test_pending_msa_heldout_plan_reports_ready_for_execution_false():
    plan = _make_heldout_plan(msa_status="pending_acquisition", msa_file=None)
    summary = validate_phase4_plan(plan)
    assert summary["valid"] is True
    assert summary["execution_authorized"] is False
    assert summary["ready_for_execution"] is False
    assert summary["pending_msa_targets"] == ["9FWX"]


def test_pinned_msa_heldout_plan_reports_ready_for_execution_true():
    plan = _make_heldout_plan(
        msa_status="pinned",
        msa_file={
            "path": "data/phase2/msa/4men_full.a3m",
            "sha256": "8d0374e94722d690f26a96b6539e133f55dfb11cb508083d8c12d3abac2baf53",
        },
    )
    summary = validate_phase4_plan(plan)
    assert summary["valid"] is True
    assert summary["execution_authorized"] is False
    assert summary["ready_for_execution"] is True
    assert summary["pending_msa_targets"] == []


def test_rejects_heldout_deduplicated_pair_coexisting():
    plan = _make_heldout_plan()
    dup_target = copy.deepcopy(plan["protocol"]["targets"][0])
    dup_target["pdb_id"] = "32SC"
    dup_target["deduplicated_against"] = []
    plan["protocol"]["targets"].append(dup_target)
    with pytest.raises(ValueError, match="deduplicated_against"):
        validate_phase4_plan(plan)


def test_rejects_heldout_chiral_center_mismatch():
    plan = _make_heldout_plan()
    plan["protocol"]["targets"][0]["expected_chiral_centers"] = 0
    with pytest.raises(ValueError, match="expected_chiral_centers"):
        validate_phase4_plan(plan)


def test_rejects_duplicate_seeds():
    ms = read_json(MULTISEED_PLAN_PATH)
    ms["protocol"]["seeds"] = [20261019, 20261020, 20261020, 20261022, 20261023]
    with pytest.raises(ValueError, match="duplicate seed"):
        validate_phase4_plan(ms)

    ab = read_json(MSA_ABLATION_PLAN_PATH)
    ab["protocol"]["seeds"] = [20261019, 20261019, 20261021]
    with pytest.raises(ValueError, match="duplicate seed"):
        validate_phase4_plan(ab)


@pytest.mark.parametrize("bad_primary", ["oracle", "oracle_min_rmsd", "lowest_rmsd", "best_rmsd"])
def test_rejects_oracle_as_primary_selection(bad_primary):
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["protocol"]["aggregation_rule"]["primary_selection"] = bad_primary
    with pytest.raises(ValueError, match="oracle|forbidden"):
        validate_phase4_plan(plan)


@pytest.mark.parametrize(
    "colliding_id",
    ["4men_msa_s20261019_v1", "4men_smoke_s20261019_v4"],
)
def test_rejects_colliding_phase2_experiment_ids(colliding_id):
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["experiment_id"] = colliding_id
    with pytest.raises(ValueError, match="collides with a frozen Phase 2/3"):
        validate_phase4_plan(plan)


def test_rejects_missing_or_false_record_atom_pair_distances():
    plan_missing = read_json(MULTISEED_PLAN_PATH)
    del plan_missing["metrics"]["record_atom_pair_distances"]
    with pytest.raises(ValueError, match="exact key mismatch"):
        validate_phase4_plan(plan_missing)

    plan_false = read_json(MULTISEED_PLAN_PATH)
    plan_false["metrics"]["record_atom_pair_distances"] = False
    with pytest.raises(ValueError, match="record_atom_pair_distances"):
        validate_phase4_plan(plan_false)


@pytest.mark.parametrize(
    ("geom_key", "bad_value"),
    [
        ("max_bond_length_error_A", 0.25),
        ("max_bond_angle_error_deg", 30.0),
        ("max_aromatic_plane_deviation_A", 0.15),
        ("max_protein_ligand_overlap_A", 0.80),
        ("max_bond_length_rel_error", 0.15),
        ("max_mean_abs_scale_bias", 0.08),
        ("min_nonbonded_vdw_ratio", 0.65),
        ("min_chiral_volume_ratio", 0.10),
    ],
)
def test_rejects_overly_loose_geometry_gates(geom_key: str, bad_value: float):
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["metrics"]["geometry"][geom_key] = bad_value
    with pytest.raises(ValueError, match=geom_key):
        validate_phase4_plan(plan)


@pytest.mark.parametrize(
    ("boltz_key", "bad_value"),
    [
        ("version", "2.1.0"),
        ("model", "boltz1"),
        ("step_scale", 1.0),
        ("templates", True),
        ("constraints", True),
        ("affinity", True),
    ],
)
def test_rejects_boltz_governance_violations(boltz_key: str, bad_value):
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["boltz"][boltz_key] = bad_value
    with pytest.raises(ValueError, match=boltz_key):
        validate_phase4_plan(plan)


def test_rejects_extra_keys_and_invalid_msa_ablation_arms():
    plan = read_json(MULTISEED_PLAN_PATH)
    plan["unexpected_field"] = "nope"
    with pytest.raises(ValueError, match="unexpected"):
        validate_phase4_plan(plan)

    ab = read_json(MSA_ABLATION_PLAN_PATH)
    ab["protocol"]["arms"][2]["max_msa_seqs"] = 1
    with pytest.raises(ValueError, match="must be null"):
        validate_phase4_plan(ab)


def test_rejects_duplicate_json_keys_and_nan_on_file_load(tmp_path: Path, capsys):
    dup_json = tmp_path / "dup.json"
    dup_json.write_text('{"schema_version": 1, "schema_version": 1}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        validate_phase4_plan_file(dup_json)
    assert protocol_cli_main([str(dup_json)]) == 1
    assert "INVALID PLAN" in capsys.readouterr().err

    nan_json = tmp_path / "nan.json"
    nan_json.write_text('{"schema_version": NaN}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Non-finite JSON"):
        validate_phase4_plan_file(nan_json)


def test_committed_heldout_plan_matches_novelty_audit_and_blocks_pending_msa():
    heldout_path = PROJECT_ROOT / "configs" / "phase4" / "heldout_post2023_plan.json"
    raw_bytes = heldout_path.read_bytes()
    assert b"\r\n" not in raw_bytes
    summary = validate_phase4_plan_file(heldout_path)
    assert summary["valid"] is True
    assert summary["experiment_id"] == "phase4_heldout_post2023_5x3x5_v1"
    assert summary["execution_authorized"] is False
    assert summary["ready_for_execution"] is False
    assert summary["target_count"] == 5
    assert summary["total_predictions"] == 75
    assert summary["pending_msa_targets"] == ["8IBQ", "8YMH", "8V9F", "9FWX", "8WQO"]

    audit = read_json(PROJECT_ROOT / "results" / "phase4" / "post_cutoff_novelty_audit.json")
    audit_by_pdb = {c["pdb_id"]: c for c in audit["candidates"]}
    plan = read_json(heldout_path)
    for target in plan["protocol"]["targets"]:
        cand = audit_by_pdb[target["pdb_id"]]
        assert target["initial_release_date"] == cand["initial_release_date"]
        assert target["ligand_ccd"] == cand["ligand"]["comp_id"]
        assert target["inchikey"] == cand["ligand"]["inchikey"]
        assert target["expected_chiral_centers"] == cand["ligand"]["chiral_center_count"]
        assert target["max_tanimoto_pre_cutoff_brd4_bd1"] == pytest.approx(
            cand["max_tanimoto_pre_cutoff_brd4_bd1"], abs=1e-12
        )

