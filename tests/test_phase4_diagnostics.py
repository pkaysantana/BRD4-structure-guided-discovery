"""Offline verification of Phase 3 provenance chain and Phase 4 atom diagnostics."""

from __future__ import annotations

import json
import shutil

import pytest

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase4.atom_diagnostics import (
    DEFAULT_OUTPUT_PATH,
    compute_atom_diagnostics,
)
from brd4_analysis.phase4.evidence_integrity import (
    PRIMARY_PHASE3_DIR,
    verify_phase3_evidence,
)


def test_phase3_evidence_chain_and_metric_recomputation():
    """Verify every SHA-256 link in the committed Phase 3 bundle and confirm
    live recomputation matches the committed metrics.json."""
    audit = verify_phase3_evidence(PRIMARY_PHASE3_DIR)
    assert audit["provenance_verified"] is True
    assert audit["runtime_verified"] is True
    assert audit["required_files_checked"] == 17

    stored = audit["stored_metrics"]
    recomputed = audit["recomputed_metrics"]
    assert recomputed["harness_success"] is True
    assert recomputed["acceptance_gates"] == stored["acceptance_gates"]
    assert recomputed["ligand_pose"]["rmsd_A"] == pytest.approx(
        stored["ligand_pose"]["rmsd_A"], abs=1e-9
    )
    assert recomputed["protein_ca_rmsd_A"] == pytest.approx(
        stored["protein_ca_rmsd_A"], abs=1e-9
    )
    assert recomputed["contacts"] == stored["contacts"]
    assert recomputed["geometry"] == stored["geometry"]


def test_phase3_evidence_audit_detects_tampered_prediction(tmp_path):
    """Modifying the prediction mmCIF after scoring must break the SHA-256 chain."""
    copy_dir = tmp_path / "4men_msa_copy"
    shutil.copytree(PRIMARY_PHASE3_DIR, copy_dir)
    cif = copy_dir / "outputs/boltz_results_4men/predictions/4men/4men_model_0.cif"
    cif.write_bytes(cif.read_bytes() + b"\n# tampered\n")
    with pytest.raises(ValueError, match="SHA-256 chain mismatch"):
        verify_phase3_evidence(copy_dir)


def test_atom_diagnostics_exact_findings_and_consistency_with_phase3_metrics():
    diag = compute_atom_diagnostics(PRIMARY_PHASE3_DIR)
    stored = json.loads((PRIMARY_PHASE3_DIR / "analysis/metrics.json").read_text(encoding="utf-8"))

    # Pose RMSDs agree with metrics.json.
    assert diag["pose_summary"]["ligand_rmsd_A"] == pytest.approx(
        stored["ligand_pose"]["rmsd_A"], abs=1e-6
    )
    assert diag["pose_summary"]["protein_ca_rmsd_A"] == pytest.approx(
        stored["protein_ca_rmsd_A"], abs=1e-6
    )

    # All 13 residues within 5.0 A accounted for; 3.5 A boundary crossings match metrics.json.
    assert len(diag["residue_min_distances_within_5A"]) == 13
    crossings = {row["residue"]: row for row in diag["boundary_3_5A_crossings"]}
    assert set(crossings) == {"A:LEU92", "A:MET149", "A:PRO82", "A:TRP81"}
    assert crossings["A:MET149"]["within_3.5A_pred"] is True
    assert crossings["A:MET149"]["within_3.5A_ref"] is False
    for fn_res in ("A:LEU92", "A:PRO82", "A:TRP81"):
        assert crossings[fn_res]["within_3.5A_ref"] is True
        assert crossings[fn_res]["within_3.5A_pred"] is False

    # Verify the exact Asn140 ND2 -- 25K N2 anchor shift.
    pairs = {
        (row["protein_atom"], row["ligand_atom"]): row
        for row in diag["key_4men_atom_pairs"]
    }
    anchor = pairs[("A:ASN140:ND2", "25K:N2")]
    assert anchor["ref_distance_A"] == pytest.approx(2.8444, abs=1e-3)
    assert anchor["pred_distance_A"] == pytest.approx(3.1342, abs=1e-3)
    assert anchor["delta_A"] == pytest.approx(0.2898, abs=1e-3)

    # Committed diagnostic JSON matches fresh computation byte-for-byte.
    committed = json.loads(DEFAULT_OUTPUT_PATH.read_text(encoding="utf-8"))
    assert committed == diag
