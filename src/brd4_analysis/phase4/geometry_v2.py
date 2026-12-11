"""Stricter Phase 4 heavy-atom & stereochemical geometry validator.

Designed for future Phase 4 experiments; never applied retroactively to Phase 3
``4men_msa_s20261019_v1`` acceptance gates.

Addresses specific sensitivity gaps identified in the Phase 3 independent audit:
  * Adds relative fractional bond-length bounds AND a signed global scale-bias
    check so uniform expansion/compression (e.g. +12% centroid scaling) fails.
  * Tightens bond-angle and aromatic-ring planarity tolerances.
  * Adds 3D stereochemical validation (tetrahedral chiral volume sign +
    RDKit 3D CIP parity) for chiral ligands rather than raising NotImplemented.
"""

from __future__ import annotations

from itertools import combinations
from typing import Any

import numpy as np
from rdkit import Chem

from brd4_analysis.contacts import BONDI_RADII_A, distance_matrix
from brd4_analysis.phase2.metrics import coordinates

DEFAULT_PHASE4_LIMITS: dict[str, float] = {
    "max_bond_length_error_A": 0.15,
    "max_bond_length_rel_error": 0.10,
    "max_mean_abs_scale_bias": 0.04,
    "max_bond_angle_error_deg": 15.0,
    "max_aromatic_plane_deviation_A": 0.05,
    "min_nonbonded_vdw_ratio": 0.75,
    "max_protein_ligand_overlap_A": 0.50,
    "min_chiral_volume_ratio": 0.25,
}


def _angle_deg(points: np.ndarray, i: int, j: int, k: int) -> float | None:
    a, b = points[i] - points[j], points[k] - points[j]
    norm = float(np.linalg.norm(a) * np.linalg.norm(b))
    if norm < 1e-12:
        return None
    return float(np.degrees(np.arccos(np.clip(float(a @ b) / norm, -1.0, 1.0))))


def _mol_with_coords(mol: Chem.Mol, xyz: np.ndarray) -> Chem.Mol:
    copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    conf = Chem.Conformer(copy.GetNumAtoms())
    for idx, pt in enumerate(xyz):
        conf.SetAtomPosition(idx, (float(pt[0]), float(pt[1]), float(pt[2])))
    copy.AddConformer(conf, assignId=True)
    return copy


def _signed_tetrahedral_volume(center: np.ndarray, nbrs: list[np.ndarray]) -> float:
    """Signed volume of the parallelepiped spanned by 3 substituent vectors.

    For 4 heavy neighbors uses (v1-v0, v2-v0, v3-v0); for 3 heavy neighbors
    (implicit H at the 4th vertex) uses (v0-c, v1-c, v2-c).
    """
    if len(nbrs) == 4:
        mat = np.stack([nbrs[1] - nbrs[0], nbrs[2] - nbrs[0], nbrs[3] - nbrs[0]], axis=0)
    elif len(nbrs) == 3:
        mat = np.stack([nbrs[0] - center, nbrs[1] - center, nbrs[2] - center], axis=0)
    else:
        return 0.0
    return float(np.linalg.det(mat))


def _check_stereochemistry(
    mol: Chem.Mol,
    xyz: np.ndarray,
    ideal_xyz: np.ndarray,
    min_volume_ratio: float,
) -> dict[str, Any]:
    ref_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    assigned_centers = [(idx, label) for idx, label in ref_centers if label in {"R", "S"}]
    if not assigned_centers:
        return {
            "applicable": False,
            "valid": True,
            "centers_checked": 0,
            "inverted_centers": [],
            "flattened_centers": [],
        }

    pred_mol_3d = _mol_with_coords(mol, xyz)
    Chem.AssignStereochemistryFrom3D(pred_mol_3d, replaceExistingTags=True)
    pred_centers = dict(
        Chem.FindMolChiralCenters(pred_mol_3d, includeUnassigned=True, useLegacyImplementation=False)
    )

    inverted = []
    flattened = []
    for idx, expected_cip in assigned_centers:
        atom = mol.GetAtomWithIdx(idx)
        nbr_indices = sorted(n.GetIdx() for n in atom.GetNeighbors())
        ideal_vol = _signed_tetrahedral_volume(
            ideal_xyz[idx], [ideal_xyz[n] for n in nbr_indices]
        )
        pred_vol = _signed_tetrahedral_volume(
            xyz[idx], [xyz[n] for n in nbr_indices]
        )
        observed_cip = pred_centers.get(idx)
        if abs(ideal_vol) > 1e-6:
            if abs(pred_vol) < min_volume_ratio * abs(ideal_vol):
                flattened.append({"atom_idx": idx, "pred_vol": pred_vol, "ideal_vol": ideal_vol})
            elif np.sign(pred_vol) != np.sign(ideal_vol) or observed_cip != expected_cip:
                inverted.append({
                    "atom_idx": idx,
                    "expected_cip": expected_cip,
                    "observed_cip": observed_cip,
                })
        elif observed_cip != expected_cip:
            inverted.append({
                "atom_idx": idx,
                "expected_cip": expected_cip,
                "observed_cip": observed_cip,
            })

    return {
        "applicable": True,
        "valid": not inverted and not flattened,
        "centers_checked": len(assigned_centers),
        "inverted_centers": inverted,
        "flattened_centers": flattened,
    }


def geometry_checks_v2(
    mol: Chem.Mol,
    xyz,
    ideal_xyz,
    protein_xyz,
    protein_elements,
    limits: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Stricter Phase 4 physical geometry validator (heavy atoms + 3D chirality)."""
    cfg = DEFAULT_PHASE4_LIMITS | (limits or {})
    xyz = coordinates(xyz)
    ideal = coordinates(ideal_xyz)
    protein = coordinates(protein_xyz)
    if len(xyz) != mol.GetNumAtoms() or xyz.shape != ideal.shape:
        raise ValueError("Geometry check requires complete ligand atom correspondence")
    if len(protein) != len(protein_elements):
        raise ValueError("Protein atom/element correspondence mismatch")
    elements = [a.GetSymbol().upper() for a in mol.GetAtoms()]
    if any(e not in BONDI_RADII_A for e in elements + list(protein_elements)):
        raise ValueError("Unsupported element in the heavy-atom geometry screen")

    abs_bond_errors = []
    signed_rel_bond_errors = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        d_actual = float(np.linalg.norm(xyz[i] - xyz[j]))
        d_ideal = float(np.linalg.norm(ideal[i] - ideal[j]))
        if d_ideal < 1e-6:
            raise ValueError("Degenerate ideal bond length")
        abs_bond_errors.append(abs(d_actual - d_ideal))
        signed_rel_bond_errors.append((d_actual - d_ideal) / d_ideal)

    angle_errors = []
    degenerate_angle = False
    for atom in mol.GetAtoms():
        j = atom.GetIdx()
        for i, k in combinations([a.GetIdx() for a in atom.GetNeighbors()], 2):
            actual = _angle_deg(xyz, i, j, k)
            expected = _angle_deg(ideal, i, j, k)
            if actual is None or expected is None:
                degenerate_angle = True
            else:
                angle_errors.append(abs(actual - expected))

    ring_deviations = []
    for ring in mol.GetRingInfo().AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            pts = xyz[list(ring)]
            centered = pts - pts.mean(axis=0)
            _, _, vt = np.linalg.svd(centered)
            ring_deviations.append(float(np.abs(centered @ vt[-1]).max()))

    radii = np.array([BONDI_RADII_A[e] for e in elements], dtype=float)
    topology = Chem.GetDistanceMatrix(mol)
    distances = distance_matrix(xyz, xyz)
    nonbonded = np.triu(topology > 2, k=1)
    ratios = distances[nonbonded] / (radii[:, None] + radii[None, :])[nonbonded]
    overlaps = (
        np.array([BONDI_RADII_A[e] for e in protein_elements], dtype=float)[:, None]
        + radii[None, :]
        - distance_matrix(protein, xyz)
    )

    stereo = _check_stereochemistry(mol, xyz, ideal, cfg["min_chiral_volume_ratio"])

    max_bond_abs = float(max(abs_bond_errors, default=0.0))
    max_bond_rel = float(max((abs(e) for e in signed_rel_bond_errors), default=0.0))
    mean_signed_scale = float(np.mean(signed_rel_bond_errors)) if signed_rel_bond_errors else 0.0
    max_angle = float(max(angle_errors, default=0.0))
    max_ring = float(max(ring_deviations, default=0.0))
    min_ratio = float(ratios.min()) if len(ratios) else None
    severe = int(np.sum(overlaps >= cfg["max_protein_ligand_overlap_A"]))

    failures = []
    if max_bond_abs > cfg["max_bond_length_error_A"]:
        failures.append("bond_lengths_abs")
    if max_bond_rel > cfg["max_bond_length_rel_error"]:
        failures.append("bond_lengths_rel")
    if abs(mean_signed_scale) > cfg["max_mean_abs_scale_bias"]:
        failures.append("global_scale_bias")
    if degenerate_angle or max_angle > cfg["max_bond_angle_error_deg"]:
        failures.append("bond_angles")
    if max_ring > cfg["max_aromatic_plane_deviation_A"]:
        failures.append("aromatic_planarity")
    if min_ratio is not None and min_ratio < cfg["min_nonbonded_vdw_ratio"]:
        failures.append("intraligand_clash")
    if severe:
        failures.append("protein_ligand_clash")
    if not stereo["valid"]:
        failures.append("stereochemistry")

    return {
        "valid": not failures,
        "failed_checks": failures,
        "max_bond_length_error_A": max_bond_abs,
        "max_bond_length_rel_error": max_bond_rel,
        "mean_signed_bond_scale_bias": mean_signed_scale,
        "max_bond_angle_error_deg": max_angle,
        "degenerate_angle": degenerate_angle,
        "max_aromatic_plane_deviation_A": max_ring,
        "min_nonbonded_vdw_ratio": min_ratio,
        "severe_protein_ligand_overlap_pairs": severe,
        "max_protein_ligand_overlap_A": float(overlaps.max()),
        "stereochemistry": stereo,
        "limits_applied": cfg,
        "scope": "phase4_strict_heavy_atom_and_3d_chirality_validator",
    }
