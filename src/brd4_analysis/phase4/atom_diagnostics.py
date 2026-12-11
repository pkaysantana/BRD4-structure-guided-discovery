"""Read-only atom-level interaction diagnostics for a completed Boltz-2 prediction.

Compares a predicted complex (e.g. Phase 3 ``4men_model_0.cif``) against the
pinned experimental crystal structure using the exact 125-CA protein alignment
and symmetry-aware ligand atom mapping from Phase 2, without modifying any
frozen Phase 2/3 experiment file or ``analysis/metrics.json``.

Scope: heavy-atom geometry only. No hydrogens, hydrogen-bond angles, explicit
waters, or binding energies are inferred.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.contacts import distance_matrix
from brd4_analysis.phase2.config import read_json, sha256, validate_config
from brd4_analysis.phase2.inputs import atom_names, read_prediction, reference_data
from brd4_analysis.phase2.metrics import coordinates, protein_alignment, symmetry_rmsd

DEFAULT_EXPERIMENT_DIR = PROJECT_ROOT / "experiments" / "phase2" / "4men_msa_s20261019_v1"
DEFAULT_OUTPUT_PATH = PROJECT_ROOT / "results" / "phase4" / "4men_atom_diagnostics.json"

# Key experimental atom pairs from Phase 1 (docs/REPORT.md §4 closest pairs).
KEY_4MEN_PAIRS: tuple[tuple[str, str, str], ...] = (
    ("A:ASN140", "ND2", "N2"),
    ("A:PHE83", "CE1", "C10"),
    ("A:ASN140", "OD1", "C12"),
    ("A:PHE83", "CD1", "C10"),
    ("A:TRP81", "CH2", "C2"),
    ("A:ASN140", "OD1", "N2"),
)


def _read_named_prediction_atoms(path: Path, reference: dict) -> dict[str, Any]:
    """Read predicted heavy atoms keyed by mapped reference residue label and atom name."""
    data = MMCIF2Dict(str(path))
    fields = [
        "group_PDB", "type_symbol", "label_atom_id", "label_comp_id",
        "label_asym_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z",
    ]
    columns = [data[f"_atom_site.{field}"] for field in fields]
    index_to_label = {
        row["input_index_1"]: row["reference_label"] for row in reference["mapping"]
    }
    protein: dict[str, dict[str, np.ndarray]] = {}
    ligand: dict[str, np.ndarray] = {}
    for group, element, name, _, chain, seqid, x, y, z in zip(*columns):
        if element.upper() in {"H", "D"}:
            continue
        point = np.asarray([float(x), float(y), float(z)], dtype=float)
        if chain == "A" and group == "ATOM":
            label = index_to_label[int(seqid)]
            protein.setdefault(label, {})[name] = point
        elif chain == "B" and group == "HETATM":
            ligand[name] = point
    return {"protein": protein, "ligand": ligand}


def _closest_pair_for_residue(
    prot_atoms: dict[str, np.ndarray],
    lig_atoms: dict[str, np.ndarray],
) -> tuple[float, str, str]:
    p_names = sorted(prot_atoms)
    l_names = sorted(lig_atoms)
    p_xyz = coordinates([prot_atoms[n] for n in p_names])
    l_xyz = coordinates([lig_atoms[n] for n in l_names])
    dm = distance_matrix(p_xyz, l_xyz)
    idx = int(np.argmin(dm))
    pi, li = divmod(idx, len(l_names))
    return float(dm[pi, li]), p_names[pi], l_names[li]


def compute_atom_diagnostics(
    experiment_dir: Path = DEFAULT_EXPERIMENT_DIR,
    *,
    shell_cutoff_A: float = 5.0,
) -> dict[str, Any]:
    """Compute read-only atom-level comparison between crystal 4MEN and predicted model_0."""
    experiment_dir = Path(experiment_dir).resolve()
    config = validate_config(read_json(experiment_dir / "config.json"))
    prediction_path = (
        experiment_dir
        / "outputs"
        / "boltz_results_4men"
        / "predictions"
        / "4men"
        / "4men_model_0.cif"
    )
    ref = reference_data(config)
    pred = read_prediction(prediction_path, ref)
    named_pred = _read_named_prediction_atoms(prediction_path, ref)

    selected = [i for i, row in enumerate(ref["mapping"]) if row["fit_CA"]]
    rotation, translation, protein_rmsd = protein_alignment(
        pred["ca"][selected], ref["ca"][selected]
    )
    aligned_pred_ligand = pred["ligand_xyz"] @ rotation + translation
    pose = symmetry_rmsd(
        ref["mol"], ref["predicted_mol"], ref["ligand_xyz"], aligned_pred_ligand
    )
    mapping = pose["reference_to_prediction_atom_indices"]

    ref_lig_names = atom_names(ref["mol"])
    pred_lig_names = atom_names(ref["predicted_mol"])
    ref_lig_by_name = {
        name: ref["ligand_xyz"][i] for i, name in enumerate(ref_lig_names)
    }
    # Map predicted ligand coordinates (in prediction complex frame) onto CCD atom names.
    pred_lig_by_ccd_name = {
        ref_lig_names[ref_idx]: named_pred["ligand"][pred_lig_names[pred_idx]]
        for ref_idx, pred_idx in enumerate(mapping)
    }
    ref_prot_by_res = {
        label: {a_name: np.asarray(atom.coord, dtype=float) for a_name, atom in atoms.items()}
        for label, atoms in ref["protein_by_residue"].items()
    }

    # Per-residue minimum heavy-atom distances (each evaluated in its own complex frame).
    residue_rows = []
    boundary_3_5_crossings = []
    for row in ref["mapping"]:
        label = row["reference_label"]
        ref_d, ref_pa, ref_la = _closest_pair_for_residue(
            ref_prot_by_res[label], ref_lig_by_name
        )
        pred_d, pred_pa, pred_la = _closest_pair_for_residue(
            named_pred["protein"][label], pred_lig_by_ccd_name
        )
        if min(ref_d, pred_d) <= shell_cutoff_A:
            in_ref_35 = ref_d <= 3.5
            in_pred_35 = pred_d <= 3.5
            delta = pred_d - ref_d
            rec = {
                "residue": label,
                "ref_min_distance_A": round(ref_d, 4),
                "ref_closest_pair": f"{label}:{ref_pa} -- 25K:{ref_la}",
                "pred_min_distance_A": round(pred_d, 4),
                "pred_closest_pair": f"{label}:{pred_pa} -- 25K:{pred_la}",
                "delta_A": round(delta, 4),
                "within_3.5A_ref": in_ref_35,
                "within_3.5A_pred": in_pred_35,
                "crossed_3.5A_boundary": in_ref_35 != in_pred_35,
            }
            residue_rows.append(rec)
            if in_ref_35 != in_pred_35:
                classification = (
                    "FN_at_3.5A (moved_outward)"
                    if in_ref_35
                    else "FP_at_3.5A (moved_inward)"
                )
                boundary_3_5_crossings.append(rec | {"classification": classification})

    residue_rows.sort(key=lambda r: (r["ref_min_distance_A"], r["residue"]))
    boundary_3_5_crossings.sort(key=lambda r: r["residue"])

    # Exact key atom-pair comparison (same atom names in both structures).
    key_pair_rows = []
    for res_label, prot_atom, lig_atom in KEY_4MEN_PAIRS:
        ref_d = float(
            np.linalg.norm(ref_prot_by_res[res_label][prot_atom] - ref_lig_by_name[lig_atom])
        )
        pred_d = float(
            np.linalg.norm(
                named_pred["protein"][res_label][prot_atom] - pred_lig_by_ccd_name[lig_atom]
            )
        )
        key_pair_rows.append(
            {
                "protein_atom": f"{res_label}:{prot_atom}",
                "ligand_atom": f"25K:{lig_atom}",
                "ref_distance_A": round(ref_d, 4),
                "pred_distance_A": round(pred_d, 4),
                "delta_A": round(pred_d - ref_d, 4),
            }
        )

    # Per-atom ligand displacement in the 125-CA protein alignment frame.
    reordered_aligned_pred = aligned_pred_ligand[mapping]
    displacements = np.linalg.norm(ref["ligand_xyz"] - reordered_aligned_pred, axis=1)
    per_atom_rows = [
        {
            "ccd_atom_name": ref_lig_names[i],
            "boltz_atom_name": pred_lig_names[mapping[i]],
            "element": ref["mol"].GetAtomWithIdx(i).GetSymbol().upper(),
            "displacement_A": round(float(displacements[i]), 4),
        }
        for i in range(len(ref_lig_names))
    ]
    per_atom_rows.sort(key=lambda r: (-r["displacement_A"], r["ccd_atom_name"]))

    return {
        "experiment_id": config["experiment_id"],
        "prediction_sha256": sha256(prediction_path),
        "reference_pdb_sha256": config["reference"]["pdb"]["sha256"],
        "scope": "read_only_post_hoc_heavy_atom_diagnostic_not_modifying_phase3_metrics",
        "pose_summary": {
            "protein_ca_rmsd_A": round(protein_rmsd, 6),
            "ligand_rmsd_A": round(pose["rmsd_A"], 6),
            "ligand_atom_displacement_min_A": round(float(displacements.min()), 4),
            "ligand_atom_displacement_median_A": round(float(np.median(displacements)), 4),
            "ligand_atom_displacement_max_A": round(float(displacements.max()), 4),
        },
        "key_4men_atom_pairs": key_pair_rows,
        "boundary_3_5A_crossings": boundary_3_5_crossings,
        "residue_min_distances_within_5A": residue_rows,
        "per_atom_ligand_displacements": per_atom_rows,
    }


def write_atom_diagnostics(
    experiment_dir: Path = DEFAULT_EXPERIMENT_DIR,
    output_path: Path = DEFAULT_OUTPUT_PATH,
) -> Path:
    result = compute_atom_diagnostics(experiment_dir)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_bytes(
        (json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    )
    return output_path


if __name__ == "__main__":
    out = write_atom_diagnostics()
    print(f"Wrote {out}")
