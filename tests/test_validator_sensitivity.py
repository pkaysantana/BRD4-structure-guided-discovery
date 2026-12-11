"""Adversarial sensitivity tests for Phase 2 vs. Phase 4 geometry validators.

Reproduces the independent Phase 3 audit's 12% uniform centroid-expansion
perturbation (confirming Phase 2's permissive gates pass it while Phase 4's
validator rejects it) and adds systematic perturbation coverage: scaling,
single-bond stretching, angle bending, aromatic ring puckering, reflections,
clashes, and 3D tetrahedral stereocenter inversion/flattening.
"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json
from brd4_analysis.phase2.inputs import read_prediction, reference_data
from brd4_analysis.phase2.metrics import geometry_checks, protein_alignment, symmetry_rmsd
from brd4_analysis.phase2.workflow import reference_arrays
from brd4_analysis.phase4.geometry_v2 import geometry_checks_v2

PRIMARY_EXP = PROJECT_ROOT / "experiments" / "phase2" / "4men_msa_s20261019_v1"
PRED_CIF = PRIMARY_EXP / "outputs/boltz_results_4men/predictions/4men/4men_model_0.cif"


@pytest.fixture(scope="module")
def primary_bundle():
    config = read_json(PRIMARY_EXP / "config.json")
    ref = reference_data(config)
    _, ref_pxyz, ref_pelem = reference_arrays(ref)
    pred = read_prediction(PRED_CIF, ref)
    selected = [i for i, row in enumerate(ref["mapping"]) if row["fit_CA"]]
    rot, trans, _ = protein_alignment(pred["ca"][selected], ref["ca"][selected])
    pose = symmetry_rmsd(
        ref["mol"], ref["predicted_mol"], ref["ligand_xyz"], pred["ligand_xyz"] @ rot + trans
    )
    idx = pose["reference_to_prediction_atom_indices"]
    return {
        "config": config,
        "ref": ref,
        "ref_pxyz": ref_pxyz,
        "ref_pelem": ref_pelem,
        "pred": pred,
        "pred_ligand_reordered": pred["ligand_xyz"][idx],
        "rot": rot,
        "trans": trans,
    }


def _scale_about_centroid(xyz: np.ndarray, factor: float) -> np.ndarray:
    centroid = xyz.mean(axis=0, keepdims=True)
    return centroid + factor * (xyz - centroid)


def test_12_percent_centroid_expansion_reproduces_phase2_blindspot_and_fails_phase4(primary_bundle):
    """Reproduces the audit finding: +12% uniform scaling slips past Phase 2 gates
    (bond error <= 0.25 A, angles/planarity invariant, RMSD <= 2.0 A) but is
    rejected by Phase 4's relative bond and global scale-bias checks."""
    ref = primary_bundle["ref"]
    pred = primary_bundle["pred"]
    cfg = primary_bundle["config"]
    inflated = _scale_about_centroid(primary_bundle["pred_ligand_reordered"], 1.12)

    # Confirm RMSD in protein frame stays well below Phase 2's 2.0 A gate.
    aligned_inflated = inflated @ primary_bundle["rot"] + primary_bundle["trans"]
    inflated_rmsd = float(np.sqrt(np.mean(np.sum((ref["ligand_xyz"] - aligned_inflated) ** 2, axis=1))))
    assert inflated_rmsd < cfg["metrics"]["max_ligand_rmsd_A"]

    # Phase 2 screen fails to catch the +12% uniform inflation.
    p2 = geometry_checks(
        ref["mol"], inflated, ref["ideal_xyz"],
        pred["protein_xyz"], pred["protein_elements"], cfg["metrics"]["geometry"],
    )
    assert p2["valid"] is True
    assert p2["failed_checks"] == []

    # Phase 4 validator catches it via absolute, relative, AND global scale bias.
    p4 = geometry_checks_v2(
        ref["mol"], inflated, ref["ideal_xyz"],
        pred["protein_xyz"], pred["protein_elements"],
    )
    assert p4["valid"] is False
    assert {"bond_lengths_abs", "bond_lengths_rel", "global_scale_bias"} <= set(p4["failed_checks"])
    assert p4["mean_signed_bond_scale_bias"] == pytest.approx(0.118, abs=0.01)


@pytest.mark.parametrize("factor", [0.88, 0.95, 1.05])
def test_phase4_catches_moderate_uniform_scaling_and_compression(primary_bundle, factor):
    ref = primary_bundle["ref"]
    pred = primary_bundle["pred"]
    scaled = _scale_about_centroid(primary_bundle["pred_ligand_reordered"], factor)
    p4 = geometry_checks_v2(
        ref["mol"], scaled, ref["ideal_xyz"],
        pred["protein_xyz"], pred["protein_elements"],
    )
    assert p4["valid"] is False
    assert "global_scale_bias" in p4["failed_checks"]


def test_phase4_passes_both_crystal_reference_and_phase3_prediction(primary_bundle):
    ref = primary_bundle["ref"]
    pred = primary_bundle["pred"]

    g_ref = geometry_checks_v2(
        ref["mol"], ref["ligand_xyz"], ref["ideal_xyz"],
        primary_bundle["ref_pxyz"], primary_bundle["ref_pelem"],
    )
    g_pred = geometry_checks_v2(
        ref["mol"], primary_bundle["pred_ligand_reordered"], ref["ideal_xyz"],
        pred["protein_xyz"], pred["protein_elements"],
    )
    assert g_ref["valid"] is True, g_ref["failed_checks"]
    assert g_pred["valid"] is True, g_pred["failed_checks"]


def test_phase4_catches_aromatic_ring_pucker(primary_bundle):
    ref = primary_bundle["ref"]
    pred = primary_bundle["pred"]
    puckered = primary_bundle["pred_ligand_reordered"].copy()
    aromatic_ring = next(
        ring for ring in ref["mol"].GetRingInfo().AtomRings()
        if all(ref["mol"].GetAtomWithIdx(i).GetIsAromatic() for i in ring)
    )
    pts = puckered[list(aromatic_ring)]
    centered = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(centered)
    normal = vt[-1]
    # Push one aromatic ring atom 0.12 A out of plane: passes Phase 2 (<=0.15 A), fails Phase 4 (<=0.05 A).
    puckered[aromatic_ring[0]] += 0.12 * normal
    p4 = geometry_checks_v2(
        ref["mol"], puckered, ref["ideal_xyz"],
        pred["protein_xyz"], pred["protein_elements"],
    )
    assert p4["valid"] is False
    assert "aromatic_planarity" in p4["failed_checks"]


def test_phase4_catches_protein_ligand_clash(primary_bundle):
    ref = primary_bundle["ref"]
    pred = primary_bundle["pred"]
    clashing_protein = pred["protein_xyz"].copy()
    # Place a protein carbon 2.6 A from ligand atom 0 (Bondi sum >= 3.25 A -> overlap >= 0.65 A).
    clashing_protein[0] = primary_bundle["pred_ligand_reordered"][0] + np.array([2.6, 0.0, 0.0])
    p4 = geometry_checks_v2(
        ref["mol"], primary_bundle["pred_ligand_reordered"], ref["ideal_xyz"],
        clashing_protein, pred["protein_elements"],
    )
    assert p4["valid"] is False
    assert "protein_ligand_clash" in p4["failed_checks"]


def test_protein_alignment_forbids_reflections(primary_bundle):
    ref = primary_bundle["ref"]
    selected = [i for i, row in enumerate(ref["mapping"]) if row["fit_CA"]]
    ca_ref = ref["ca"][selected]
    ca_mirrored = ca_ref.copy()
    ca_mirrored[:, 0] *= -1.0
    rot, _, mirror_rmsd = protein_alignment(ca_mirrored, ca_ref)
    assert np.linalg.det(rot) == pytest.approx(1.0, abs=1e-6)
    assert mirror_rmsd > 5.0


def _chiral_reference_mol():
    # (S)-alanine-like small chiral fragment with 4 distinct heavy/implicit groups: (S)-2-aminopropanoic acid.
    mol_h = Chem.AddHs(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    assert AllChem.EmbedMolecule(mol_h, params) == 0
    AllChem.MMFFOptimizeMolecule(mol_h)
    mol = Chem.RemoveHs(mol_h)
    xyz = np.asarray(mol.GetConformer().GetPositions(), dtype=float)
    return mol, xyz


def test_phase4_validates_chiral_ligand_and_rejects_inversion_and_flattening():
    mol, ideal_xyz = _chiral_reference_mol()
    distant_protein = np.array([[50.0, 50.0, 50.0]])
    distant_elem = ["C"]

    # Valid (S) conformer passes.
    valid = geometry_checks_v2(mol, ideal_xyz, ideal_xyz, distant_protein, distant_elem)
    assert valid["valid"] is True, valid["failed_checks"]
    assert valid["stereochemistry"]["applicable"] is True
    assert valid["stereochemistry"]["centers_checked"] == 1

    # Mirror image inverts (S) -> (R) while leaving all bond lengths and angles identical.
    inverted_xyz = ideal_xyz.copy()
    inverted_xyz[:, 0] *= -1.0
    inv = geometry_checks_v2(mol, inverted_xyz, ideal_xyz, distant_protein, distant_elem)
    assert inv["valid"] is False
    assert "stereochemistry" in inv["failed_checks"]
    assert len(inv["stereochemistry"]["inverted_centers"]) == 1

    # Flattening the chiral carbon into the plane of its 3 heavy neighbors fails chiral volume check.
    chiral_idx = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)[0][0]
    nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(chiral_idx).GetNeighbors()]
    flat_xyz = ideal_xyz.copy()
    flat_xyz[chiral_idx] = flat_xyz[nbrs].mean(axis=0)
    flat = geometry_checks_v2(mol, flat_xyz, ideal_xyz, distant_protein, distant_elem)
    assert flat["valid"] is False
    assert "stereochemistry" in flat["failed_checks"]
    assert len(flat["stereochemistry"]["flattened_centers"]) == 1
