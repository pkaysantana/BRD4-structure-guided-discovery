"""Strict offline schema validator for Phase 4 preregistered experimental plans.

Validates multi-seed robustness, MSA depth ablation, and held-out post-cutoff
benchmark plans before any user authorization or GPU execution. Performs zero
network calls and never invokes Boltz or downloads weights.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import (
    BOLTZ_VERSION,
    MAX_MSA_SEQS,
    RDKIT_VERSION,
    read_json,
    source_path,
    validate_a3m,
)
from brd4_analysis.phase4.geometry_v2 import DEFAULT_PHASE4_LIMITS

BOLTZ2_TRAINING_CUTOFF_ISO = "2023-06-01"
BOLTZ2_TRAINING_CUTOFF = datetime.date.fromisoformat(BOLTZ2_TRAINING_CUTOFF_ISO)

VALID_EXPERIMENT_TYPES = frozenset(
    {"multiseed_robustness", "msa_ablation", "heldout_post_cutoff"}
)

FROZEN_PHASE2_EXPERIMENT_IDS = frozenset(
    {
        "4men_msa_s20261019_v1",
        "4men_single_sequence_s20261019",
        "4men_smoke_s20261019_v2",
        "4men_smoke_s20261019_v3",
        "4men_smoke_s20261019_v4",
    }
)

# Upper-bound geometry limits (smaller = stricter); every plan must be <= these.
GEOMETRY_UPPER_LIMIT_KEYS = frozenset(
    {
        "max_bond_length_error_A",
        "max_bond_length_rel_error",
        "max_mean_abs_scale_bias",
        "max_bond_angle_error_deg",
        "max_aromatic_plane_deviation_A",
        "max_protein_ligand_overlap_A",
    }
)
# Lower-bound geometry limits (larger = stricter); every plan must be >= these and <= 1.0.
GEOMETRY_LOWER_LIMIT_KEYS = frozenset(
    {
        "min_nonbonded_vdw_ratio",
        "min_chiral_volume_ratio",
    }
)

# Phase 2's permissive thresholds — Phase 4 must remain strictly tighter on these.
PHASE2_PERMISSIVE_UPPER_LIMITS: dict[str, float] = {
    "max_bond_length_error_A": 0.25,
    "max_bond_angle_error_deg": 30.0,
    "max_aromatic_plane_deviation_A": 0.15,
    "max_protein_ligand_overlap_A": 0.80,
}

REQUIRED_SUMMARY_STATISTICS = frozenset({"median", "iqr", "min", "max", "pass_rate"})
ALLOWED_SUMMARY_STATISTICS = REQUIRED_SUMMARY_STATISTICS | frozenset({"mean", "std"})

REQUIRED_CALIBRATION_DIAGNOSTICS = frozenset(
    {
        "spearman_rho_confidence_vs_rmsd",
        "spearman_rho_ligand_iptm_vs_rmsd",
    }
)
ALLOWED_CALIBRATION_DIAGNOSTICS = REQUIRED_CALIBRATION_DIAGNOSTICS | frozenset(
    {
        "spearman_rho_plddt_vs_rmsd",
        "top1_vs_oracle_rmsd_gap",
    }
)

ALLOWED_PRIMARY_SELECTIONS = frozenset(
    {
        "top1_by_confidence_score",
        "top1_by_ligand_iptm",
        "single_sample_model_0",
    }
)

ALLOWED_MSA_ABLATION_MODES = frozenset({"local_a3m", "subsampled_a3m", "empty"})
ALLOWED_SUBSAMPLING_METHODS = frozenset(
    {"boltz_max_msa_seqs_cap", "prefix_from_pinned_a3m"}
)
ALLOWED_HELDOUT_MSA_STATUSES = frozenset({"pending_acquisition", "pinned"})

SINGLE_TARGET_TOP_KEYS = frozenset(
    {
        "schema_version",
        "experiment_id",
        "experiment_type",
        "requires_user_approval",
        "execution_authorized",
        "frozen_phase3_untouched",
        "reference",
        "protein",
        "ligand",
        "msa",
        "boltz",
        "protocol",
        "metrics",
        "resources",
    }
)

HELDOUT_TOP_KEYS = frozenset(
    {
        "schema_version",
        "experiment_id",
        "experiment_type",
        "requires_user_approval",
        "execution_authorized",
        "frozen_phase3_untouched",
        "boltz",
        "protocol",
        "metrics",
        "resources",
    }
)


def write_deterministic_json(path: Path, obj: Any) -> Path:
    """Write deterministic UTF-8 LF JSON rejecting NaN/Infinity."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(
        (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    )
    return out


def _require_keys(value: Any, expected: set[str] | frozenset[str], where: str) -> None:
    if not isinstance(value, dict):
        raise ValueError(f"{where} must be a JSON object")
    actual = set(value)
    if actual != set(expected):
        missing = sorted(set(expected) - actual)
        extra = sorted(actual - set(expected))
        parts = []
        if missing:
            parts.append(f"missing={missing}")
        if extra:
            parts.append(f"unexpected={extra}")
        raise ValueError(f"{where}: exact key mismatch ({', '.join(parts)})")


def _require_exact_int(value: Any, name: str, minimum: int | None = None, maximum: int | None = None) -> int:
    if type(value) is not int:
        raise ValueError(f"{name} must be an integer")
    if minimum is not None and value < minimum:
        raise ValueError(f"{name} must be >= {minimum} (got {value})")
    if maximum is not None and value > maximum:
        raise ValueError(f"{name} must be <= {maximum} (got {value})")
    return value


def _require_finite_number(
    value: Any,
    name: str,
    *,
    minimum: float | None = None,
    maximum: float | None = None,
    strictly_positive: bool = False,
) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    fval = float(value)
    if strictly_positive and fval <= 0.0:
        raise ValueError(f"{name} must be strictly positive (got {fval})")
    if minimum is not None and fval < minimum:
        raise ValueError(f"{name} must be >= {minimum} (got {fval})")
    if maximum is not None and fval > maximum:
        raise ValueError(f"{name} must be <= {maximum} (got {fval})")
    return fval


def _require_nonempty_str(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a non-empty string")
    return value


def _existing_phase2_ids(root: Path) -> set[str]:
    ids = set(FROZEN_PHASE2_EXPERIMENT_IDS)
    phase2_dir = root / "experiments" / "phase2"
    if phase2_dir.is_dir():
        for entry in phase2_dir.iterdir():
            if entry.is_dir():
                ids.add(entry.name)
    return ids


def _validate_seeds(seeds: Any, *, min_count: int, max_count: int, where: str) -> list[int]:
    if not isinstance(seeds, list):
        raise ValueError(f"{where} must be a list of integers")
    if not (min_count <= len(seeds) <= max_count):
        raise ValueError(f"{where} must contain between {min_count} and {max_count} seeds (got {len(seeds)})")
    validated: list[int] = []
    seen: set[int] = set()
    for idx, seed in enumerate(seeds):
        s = _require_exact_int(seed, f"{where}[{idx}]", minimum=0, maximum=2**32 - 1)
        if s in seen:
            raise ValueError(f"{where} contains duplicate seed: {s}")
        seen.add(s)
        validated.append(s)
    return validated


def _validate_aggregation_rule(rule: Any, diffusion_samples: int, where: str) -> None:
    _require_keys(
        rule,
        {"primary_selection", "oracle_reporting", "summary_statistics"},
        where,
    )
    primary = rule["primary_selection"]
    if not isinstance(primary, str):
        raise ValueError(f"{where}.primary_selection must be a string")
    lower = primary.lower()
    if "oracle" in lower or "rmsd" in lower or primary not in ALLOWED_PRIMARY_SELECTIONS:
        raise ValueError(
            f"{where}.primary_selection '{primary}' is forbidden; "
            f"post-hoc oracle/RMSD selection cannot be primary "
            f"(allowed: {sorted(ALLOWED_PRIMARY_SELECTIONS)})"
        )
    if diffusion_samples > 1 and primary == "single_sample_model_0":
        raise ValueError(
            f"{where}.primary_selection cannot be 'single_sample_model_0' when diffusion_samples > 1"
        )
    if rule["oracle_reporting"] != "diagnostic_only":
        raise ValueError(f"{where}.oracle_reporting must be 'diagnostic_only'")

    stats = rule["summary_statistics"]
    if not isinstance(stats, list) or not all(isinstance(s, str) for s in stats):
        raise ValueError(f"{where}.summary_statistics must be a list of strings")
    if len(set(stats)) != len(stats):
        raise ValueError(f"{where}.summary_statistics contains duplicates")
    unknown = set(stats) - ALLOWED_SUMMARY_STATISTICS
    if unknown:
        raise ValueError(f"{where}.summary_statistics contains unsupported values: {sorted(unknown)}")
    missing = REQUIRED_SUMMARY_STATISTICS - set(stats)
    if missing:
        raise ValueError(f"{where}.summary_statistics missing required statistics: {sorted(missing)}")


def _validate_boltz(boltz: Any) -> None:
    _require_keys(
        boltz,
        {
            "version",
            "rdkit_version",
            "model",
            "recycling_steps",
            "sampling_steps",
            "max_parallel_samples",
            "step_scale",
            "use_potentials",
            "no_kernels",
            "templates",
            "constraints",
            "affinity",
            "cache_dir",
        },
        "boltz",
    )
    if boltz["version"] != BOLTZ_VERSION:
        raise ValueError(f"boltz.version must be '{BOLTZ_VERSION}' (got {boltz['version']!r})")
    if boltz["rdkit_version"] != RDKIT_VERSION:
        raise ValueError(f"boltz.rdkit_version must be '{RDKIT_VERSION}' (got {boltz['rdkit_version']!r})")
    if boltz["model"] != "boltz2":
        raise ValueError(f"boltz.model must be 'boltz2' (got {boltz['model']!r})")
    _require_exact_int(boltz["recycling_steps"], "boltz.recycling_steps", minimum=1, maximum=3)
    _require_exact_int(boltz["sampling_steps"], "boltz.sampling_steps", minimum=1, maximum=200)
    _require_exact_int(boltz["max_parallel_samples"], "boltz.max_parallel_samples", minimum=1, maximum=5)

    step_scale = _require_finite_number(boltz["step_scale"], "boltz.step_scale")
    if step_scale != 1.5:
        raise ValueError(f"boltz.step_scale must be pinned to 1.5 (got {step_scale})")

    if boltz["templates"] is not False:
        raise ValueError("boltz.templates must be boolean False")
    if boltz["constraints"] is not False:
        raise ValueError("boltz.constraints must be boolean False")
    if boltz["affinity"] is not False:
        raise ValueError("boltz.affinity must be boolean False")
    if boltz["use_potentials"] is not False:
        raise ValueError("boltz.use_potentials must be boolean False")
    if boltz["no_kernels"] is not True:
        raise ValueError("boltz.no_kernels must be boolean True")

    cache_dir = boltz["cache_dir"]
    if (
        not isinstance(cache_dir, str)
        or not re.fullmatch(r"/[A-Za-z0-9_./-]+", cache_dir)
        or ".." in cache_dir.split("/")
    ):
        raise ValueError("boltz.cache_dir must be an explicit absolute POSIX path without '..'")


def _validate_metrics(metrics: Any) -> None:
    _require_keys(
        metrics,
        {
            "geometry_validator",
            "geometry",
            "contact_cutoffs_A",
            "primary_contact_cutoff_A",
            "record_atom_pair_distances",
            "min_contact_precision",
            "min_contact_recall",
            "max_ligand_rmsd_A",
            "max_protein_ca_rmsd_A",
            "pocket_cutoff_A",
        },
        "metrics",
    )
    if metrics["geometry_validator"] != "phase4_geometry_v2":
        raise ValueError("metrics.geometry_validator must be 'phase4_geometry_v2'")

    geom = metrics["geometry"]
    _require_keys(geom, set(DEFAULT_PHASE4_LIMITS), "metrics.geometry")
    for key in GEOMETRY_UPPER_LIMIT_KEYS:
        val = _require_finite_number(geom[key], f"metrics.geometry.{key}", strictly_positive=True)
        phase4_max = DEFAULT_PHASE4_LIMITS[key]
        if val > phase4_max:
            raise ValueError(
                f"metrics.geometry.{key}={val} exceeds Phase 4 strict limit {phase4_max}"
            )
        if key in PHASE2_PERMISSIVE_UPPER_LIMITS and val >= PHASE2_PERMISSIVE_UPPER_LIMITS[key]:
            raise ValueError(
                f"metrics.geometry.{key}={val} must be strictly tighter than Phase 2 threshold "
                f"{PHASE2_PERMISSIVE_UPPER_LIMITS[key]}"
            )
    for key in GEOMETRY_LOWER_LIMIT_KEYS:
        val = _require_finite_number(
            geom[key], f"metrics.geometry.{key}", minimum=DEFAULT_PHASE4_LIMITS[key], maximum=1.0
        )
        if val < DEFAULT_PHASE4_LIMITS[key]:
            raise ValueError(
                f"metrics.geometry.{key}={val} is looser than Phase 4 limit {DEFAULT_PHASE4_LIMITS[key]}"
            )

    cutoffs = metrics["contact_cutoffs_A"]
    if not isinstance(cutoffs, list) or len(cutoffs) < 3:
        raise ValueError("metrics.contact_cutoffs_A must be a list including 3.5, 4.0, and 5.0")
    parsed_cutoffs = [
        _require_finite_number(c, f"metrics.contact_cutoffs_A[{i}]", strictly_positive=True)
        for i, c in enumerate(cutoffs)
    ]
    if parsed_cutoffs != sorted(set(parsed_cutoffs)):
        raise ValueError("metrics.contact_cutoffs_A must be strictly ascending without duplicates")
    for required_cutoff in (3.5, 4.0, 5.0):
        if required_cutoff not in parsed_cutoffs:
            raise ValueError(f"metrics.contact_cutoffs_A must include {required_cutoff}")

    primary_cutoff = _require_finite_number(
        metrics["primary_contact_cutoff_A"], "metrics.primary_contact_cutoff_A", strictly_positive=True
    )
    if primary_cutoff != 4.0 or primary_cutoff not in parsed_cutoffs:
        raise ValueError("metrics.primary_contact_cutoff_A must be 4.0 and present in contact_cutoffs_A")

    if metrics["record_atom_pair_distances"] is not True:
        raise ValueError("metrics.record_atom_pair_distances must be boolean True in Phase 4")

    _require_finite_number(
        metrics["min_contact_precision"], "metrics.min_contact_precision", strictly_positive=True, maximum=1.0
    )
    _require_finite_number(
        metrics["min_contact_recall"], "metrics.min_contact_recall", strictly_positive=True, maximum=1.0
    )
    _require_finite_number(
        metrics["max_ligand_rmsd_A"], "metrics.max_ligand_rmsd_A", strictly_positive=True, maximum=2.0
    )
    _require_finite_number(
        metrics["max_protein_ca_rmsd_A"], "metrics.max_protein_ca_rmsd_A", strictly_positive=True, maximum=2.0
    )
    _require_finite_number(
        metrics["pocket_cutoff_A"], "metrics.pocket_cutoff_A", strictly_positive=True, maximum=15.0
    )


def _validate_resources(resources: Any) -> None:
    _require_keys(
        resources,
        {
            "gpu_count",
            "recommended_vram_GB",
            "min_ram_GB",
            "min_free_disk_GB",
            "wall_time_limit_minutes",
            "max_cost_USD",
        },
        "resources",
    )
    _require_exact_int(resources["gpu_count"], "resources.gpu_count", minimum=1, maximum=1)
    _require_finite_number(resources["recommended_vram_GB"], "resources.recommended_vram_GB", strictly_positive=True)
    _require_finite_number(resources["min_ram_GB"], "resources.min_ram_GB", strictly_positive=True)
    _require_finite_number(resources["min_free_disk_GB"], "resources.min_free_disk_GB", strictly_positive=True)
    _require_finite_number(
        resources["wall_time_limit_minutes"],
        "resources.wall_time_limit_minutes",
        strictly_positive=True,
        maximum=240.0,
    )
    _require_finite_number(
        resources["max_cost_USD"], "resources.max_cost_USD", minimum=0.0, maximum=50.0
    )


def _validate_single_target_inputs(plan: dict, root: Path, *, min_msa_records_for_hit: int | None) -> int | None:
    ref = plan["reference"]
    _require_keys(ref, {"pdb", "ccd_sdf", "ccd_cif", "polymer_metadata"}, "reference")
    for spec in ref.values():
        source_path(spec, root)

    protein = plan["protein"]
    _require_keys(protein, {"chain_id", "reference_chain", "sequence", "fit_auth_residue_range"}, "protein")
    _require_nonempty_str(protein["chain_id"], "protein.chain_id")
    _require_nonempty_str(protein["reference_chain"], "protein.reference_chain")
    seq = _require_nonempty_str(protein["sequence"], "protein.sequence")
    if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq):
        raise ValueError("protein.sequence must contain only canonical uppercase amino-acid letters")
    fit_range = protein["fit_auth_residue_range"]
    if not isinstance(fit_range, list) or len(fit_range) != 2:
        raise ValueError("protein.fit_auth_residue_range must be a [start, end] pair")
    start = _require_exact_int(fit_range[0], "protein.fit_auth_residue_range[0]", minimum=1)
    end = _require_exact_int(fit_range[1], "protein.fit_auth_residue_range[1]", minimum=start + 1)
    if end - start + 1 > len(seq):
        raise ValueError("protein.fit_auth_residue_range span exceeds sequence length")

    ligand = plan["ligand"]
    _require_keys(ligand, {"chain_id", "ccd_id", "smiles", "expected_inchikey"}, "ligand")
    _require_nonempty_str(ligand["chain_id"], "ligand.chain_id")
    _require_nonempty_str(ligand["ccd_id"], "ligand.ccd_id")
    smiles = _require_nonempty_str(ligand["smiles"], "ligand.smiles")
    expected_ik = _require_nonempty_str(ligand["expected_inchikey"], "ligand.expected_inchikey")
    if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", expected_ik):
        raise ValueError("ligand.expected_inchikey is not a valid standard InChIKey")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("ligand.smiles could not be parsed by RDKit")
    computed_ik = MolToInchiKey(mol)
    if computed_ik != expected_ik:
        raise ValueError(
            f"ligand.smiles InChIKey mismatch: computed {computed_ik}, expected {expected_ik}"
        )

    msa = plan["msa"]
    _require_keys(msa, {"mode", "file", "provenance"}, "msa")
    if msa["mode"] != "local_a3m":
        raise ValueError("Pinned single-target plans must specify msa.mode == 'local_a3m'")
    _require_keys(
        msa["provenance"],
        {"generator", "database", "database_release", "retrieved_utc", "server"},
        "msa.provenance",
    )
    for k, v in msa["provenance"].items():
        _require_nonempty_str(v, f"msa.provenance.{k}")
    msa_path = source_path(msa["file"], root)
    if min_msa_records_for_hit is not None:
        return validate_a3m(msa_path, seq, max_records=min_msa_records_for_hit)
    return validate_a3m(msa_path, seq)


def _validate_multiseed_plan(plan: dict, root: Path) -> dict[str, Any]:
    _require_keys(plan, SINGLE_TARGET_TOP_KEYS, "multiseed_robustness plan")
    protocol = plan["protocol"]
    _require_keys(
        protocol,
        {
            "seeds",
            "diffusion_samples",
            "max_msa_seqs",
            "aggregation_rule",
            "calibration_diagnostics",
        },
        "protocol",
    )
    seeds = _validate_seeds(protocol["seeds"], min_count=3, max_count=10, where="protocol.seeds")
    diffusion_samples = _require_exact_int(
        protocol["diffusion_samples"], "protocol.diffusion_samples", minimum=1, maximum=5
    )
    max_msa_seqs = _require_exact_int(
        protocol["max_msa_seqs"], "protocol.max_msa_seqs", minimum=2, maximum=MAX_MSA_SEQS
    )
    _validate_aggregation_rule(protocol["aggregation_rule"], diffusion_samples, "protocol.aggregation_rule")

    cal = protocol["calibration_diagnostics"]
    if not isinstance(cal, list) or not all(isinstance(c, str) for c in cal):
        raise ValueError("protocol.calibration_diagnostics must be a list of strings")
    if len(set(cal)) != len(cal):
        raise ValueError("protocol.calibration_diagnostics contains duplicates")
    unknown_cal = set(cal) - ALLOWED_CALIBRATION_DIAGNOSTICS
    if unknown_cal:
        raise ValueError(f"Unsupported calibration diagnostics: {sorted(unknown_cal)}")
    missing_cal = REQUIRED_CALIBRATION_DIAGNOSTICS - set(cal)
    if missing_cal:
        raise ValueError(f"Missing required calibration diagnostics: {sorted(missing_cal)}")

    msa_records = _validate_single_target_inputs(plan, root, min_msa_records_for_hit=max_msa_seqs)
    return {
        "ready_for_execution": True,
        "pending_msa_targets": [],
        "seed_count": len(seeds),
        "diffusion_samples_per_seed": diffusion_samples,
        "total_predictions": len(seeds) * diffusion_samples,
        "msa_records": msa_records,
    }


def _validate_msa_ablation_plan(plan: dict, root: Path) -> dict[str, Any]:
    _require_keys(plan, SINGLE_TARGET_TOP_KEYS, "msa_ablation plan")
    protocol = plan["protocol"]
    _require_keys(
        protocol,
        {
            "seeds",
            "diffusion_samples",
            "paired_on_identical_seeds",
            "subsampling_method",
            "arms",
        },
        "protocol",
    )
    seeds = _validate_seeds(protocol["seeds"], min_count=3, max_count=10, where="protocol.seeds")
    diffusion_samples = _require_exact_int(
        protocol["diffusion_samples"], "protocol.diffusion_samples", minimum=1, maximum=5
    )
    if protocol["paired_on_identical_seeds"] is not True:
        raise ValueError("protocol.paired_on_identical_seeds must be boolean True")
    if protocol["subsampling_method"] not in ALLOWED_SUBSAMPLING_METHODS:
        raise ValueError(
            f"protocol.subsampling_method must be one of {sorted(ALLOWED_SUBSAMPLING_METHODS)}"
        )

    arms = protocol["arms"]
    if not isinstance(arms, list) or len(arms) < 2:
        raise ValueError("protocol.arms must contain at least 2 ablation arms")

    seen_ids: set[str] = set()
    seen_conditions: set[tuple[str, int | None]] = set()
    full_depths: list[int] = []
    subsampled_depths: list[int] = []
    nonempty_depths: list[int] = []

    for idx, arm in enumerate(arms):
        where = f"protocol.arms[{idx}]"
        _require_keys(arm, {"arm_id", "msa_mode", "max_msa_seqs"}, where)
        arm_id = _require_nonempty_str(arm["arm_id"], f"{where}.arm_id")
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{1,63}", arm_id):
            raise ValueError(f"{where}.arm_id has invalid format: {arm_id!r}")
        if arm_id in seen_ids:
            raise ValueError(f"Duplicate arm_id in protocol.arms: {arm_id}")
        seen_ids.add(arm_id)

        mode = arm["msa_mode"]
        if mode not in ALLOWED_MSA_ABLATION_MODES:
            raise ValueError(
                f"{where}.msa_mode must be one of {sorted(ALLOWED_MSA_ABLATION_MODES)} (got {mode!r})"
            )
        max_seqs = arm["max_msa_seqs"]
        if mode == "empty":
            if max_seqs is not None:
                raise ValueError(f"{where}.max_msa_seqs must be null when msa_mode == 'empty'")
        else:
            depth = _require_exact_int(max_seqs, f"{where}.max_msa_seqs", minimum=2, maximum=MAX_MSA_SEQS)
            nonempty_depths.append(depth)
            if mode == "local_a3m":
                full_depths.append(depth)
            elif mode == "subsampled_a3m":
                subsampled_depths.append(depth)

        cond = (mode, max_seqs)
        if cond in seen_conditions:
            raise ValueError(f"Duplicate ablation condition {cond} in protocol.arms")
        seen_conditions.add(cond)

    if not nonempty_depths:
        raise ValueError("msa_ablation requires at least one non-empty MSA arm")
    if full_depths and subsampled_depths:
        max_full = max(full_depths)
        for sub_depth in subsampled_depths:
            if sub_depth >= max_full:
                raise ValueError(
                    f"subsampled_a3m max_msa_seqs ({sub_depth}) must be strictly less than "
                    f"local_a3m max_msa_seqs ({max_full})"
                )

    msa_records = _validate_single_target_inputs(
        plan, root, min_msa_records_for_hit=min(nonempty_depths)
    )
    return {
        "ready_for_execution": True,
        "pending_msa_targets": [],
        "arm_count": len(arms),
        "arm_ids": [a["arm_id"] for a in arms],
        "seed_count": len(seeds),
        "diffusion_samples_per_seed": diffusion_samples,
        "total_predictions": len(arms) * len(seeds) * diffusion_samples,
        "msa_records": msa_records,
    }


def _validate_iso_post_cutoff_date(value: Any, where: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", value):
        raise ValueError(f"{where} must be an ISO-8601 YYYY-MM-DD date string")
    try:
        parsed = datetime.date.fromisoformat(value)
    except ValueError as exc:
        raise ValueError(f"{where} is not a valid calendar date: {value}") from exc
    if parsed <= BOLTZ2_TRAINING_CUTOFF:
        raise ValueError(
            f"{where}={value} is on or before the Boltz-2 training cutoff ({BOLTZ2_TRAINING_CUTOFF_ISO})"
        )
    return value


def _validate_heldout_plan(plan: dict, root: Path) -> dict[str, Any]:
    _require_keys(plan, HELDOUT_TOP_KEYS, "heldout_post_cutoff plan")
    protocol = plan["protocol"]
    _require_keys(
        protocol,
        {
            "training_cutoff_date",
            "seeds",
            "diffusion_samples",
            "max_msa_seqs",
            "aggregation_rule",
            "targets",
        },
        "protocol",
    )
    if protocol["training_cutoff_date"] != BOLTZ2_TRAINING_CUTOFF_ISO:
        raise ValueError(
            f"protocol.training_cutoff_date must be '{BOLTZ2_TRAINING_CUTOFF_ISO}'"
        )
    seeds = _validate_seeds(protocol["seeds"], min_count=1, max_count=10, where="protocol.seeds")
    diffusion_samples = _require_exact_int(
        protocol["diffusion_samples"], "protocol.diffusion_samples", minimum=1, maximum=5
    )
    _require_exact_int(protocol["max_msa_seqs"], "protocol.max_msa_seqs", minimum=2, maximum=MAX_MSA_SEQS)
    _validate_aggregation_rule(protocol["aggregation_rule"], diffusion_samples, "protocol.aggregation_rule")

    targets = protocol["targets"]
    if not isinstance(targets, list) or len(targets) < 1:
        raise ValueError("protocol.targets must be a non-empty list")

    seen_pdbs: set[str] = set()
    all_dedup_refs: list[tuple[str, list[str]]] = []
    pending_msa_targets: list[str] = []

    for idx, target in enumerate(targets):
        where = f"protocol.targets[{idx}]"
        _require_keys(
            target,
            {
                "pdb_id",
                "initial_release_date",
                "ligand_ccd",
                "smiles",
                "inchikey",
                "expected_chiral_centers",
                "max_tanimoto_pre_cutoff_brd4_bd1",
                "deduplicated_against",
                "msa_status",
                "msa_file",
            },
            where,
        )
        pdb_id = _require_nonempty_str(target["pdb_id"], f"{where}.pdb_id")
        if not re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb_id):
            raise ValueError(f"{where}.pdb_id must be a 4-character uppercase PDB ID (got {pdb_id!r})")
        if pdb_id in seen_pdbs:
            raise ValueError(f"Duplicate target pdb_id in protocol.targets: {pdb_id}")
        seen_pdbs.add(pdb_id)

        _validate_iso_post_cutoff_date(target["initial_release_date"], f"{where}.initial_release_date")

        ccd = _require_nonempty_str(target["ligand_ccd"], f"{where}.ligand_ccd")
        if not re.fullmatch(r"[A-Z0-9]{1,5}", ccd):
            raise ValueError(f"{where}.ligand_ccd must be a 1-5 char uppercase CCD ID (got {ccd!r})")

        smiles = _require_nonempty_str(target["smiles"], f"{where}.smiles")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"{where}.smiles could not be parsed by RDKit")

        inchikey = _require_nonempty_str(target["inchikey"], f"{where}.inchikey")
        if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", inchikey):
            raise ValueError(f"{where}.inchikey is not a valid standard InChIKey")
        computed_ik = MolToInchiKey(mol)
        if computed_ik != inchikey:
            raise ValueError(
                f"{where}.inchikey mismatch: computed {computed_ik}, expected {inchikey}"
            )

        expected_chiral = _require_exact_int(
            target["expected_chiral_centers"], f"{where}.expected_chiral_centers", minimum=0, maximum=32
        )
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        unassigned = [c for c in centers if c[1] not in {"R", "S"}]
        if unassigned:
            raise ValueError(f"{where}.smiles contains unassigned chiral centers: {unassigned}")
        if len(centers) != expected_chiral:
            raise ValueError(
                f"{where}.expected_chiral_centers={expected_chiral} does not match SMILES ({len(centers)})"
            )

        _require_finite_number(
            target["max_tanimoto_pre_cutoff_brd4_bd1"],
            f"{where}.max_tanimoto_pre_cutoff_brd4_bd1",
            minimum=0.0,
            maximum=1.0,
        )

        dedup = target["deduplicated_against"]
        if not isinstance(dedup, list) or not all(isinstance(d, str) for d in dedup):
            raise ValueError(f"{where}.deduplicated_against must be a list of strings")
        if len(set(dedup)) != len(dedup):
            raise ValueError(f"{where}.deduplicated_against contains duplicate entries")
        for d_idx, other in enumerate(dedup):
            if not re.fullmatch(r"[0-9][A-Z0-9]{3}", other):
                raise ValueError(
                    f"{where}.deduplicated_against[{d_idx}] must be an uppercase 4-char PDB ID"
                )
            if other == pdb_id:
                raise ValueError(f"{where}.deduplicated_against cannot reference its own pdb_id")
        all_dedup_refs.append((pdb_id, dedup))

        msa_status = target["msa_status"]
        if msa_status not in ALLOWED_HELDOUT_MSA_STATUSES:
            raise ValueError(
                f"{where}.msa_status must be one of {sorted(ALLOWED_HELDOUT_MSA_STATUSES)}"
            )
        if msa_status == "pending_acquisition":
            if target["msa_file"] is not None:
                raise ValueError(
                    f"{where}.msa_file must be null when msa_status == 'pending_acquisition'"
                )
            pending_msa_targets.append(pdb_id)
        else:
            if not isinstance(target["msa_file"], dict):
                raise ValueError(f"{where}.msa_file must be a pinned source object when msa_status == 'pinned'")
            source_path(target["msa_file"], root)

    for pdb_id, dedup in all_dedup_refs:
        overlap = set(dedup) & seen_pdbs
        if overlap:
            raise ValueError(
                f"Target {pdb_id} lists deduplicated_against {sorted(overlap)} which is also in protocol.targets"
            )

    ready_for_execution = len(pending_msa_targets) == 0
    return {
        "ready_for_execution": ready_for_execution,
        "pending_msa_targets": pending_msa_targets,
        "target_count": len(targets),
        "target_pdb_ids": [t["pdb_id"] for t in targets],
        "seed_count": len(seeds),
        "diffusion_samples_per_seed": diffusion_samples,
        "total_predictions": len(targets) * len(seeds) * diffusion_samples,
    }


def validate_phase4_plan(plan: dict[str, Any], root: Path = PROJECT_ROOT) -> dict[str, Any]:
    """Validate a Phase 4 preregistered experimental plan strictly offline.

    Raises ValueError on any schema, governance, cryptographic, or scientific
    invariant violation. Returns a compact validation summary dictionary.
    """
    if not isinstance(plan, dict):
        raise ValueError("Phase 4 plan must be a JSON object")

    if type(plan.get("schema_version")) is not int or plan["schema_version"] != 1:
        raise ValueError("schema_version must be integer 1")

    exp_type = plan.get("experiment_type")
    if exp_type not in VALID_EXPERIMENT_TYPES:
        raise ValueError(
            f"experiment_type must be one of {sorted(VALID_EXPERIMENT_TYPES)} (got {exp_type!r})"
        )

    exp_id = plan.get("experiment_id")
    if not isinstance(exp_id, str) or not re.fullmatch(r"[a-z0-9][a-z0-9_-]{2,79}", exp_id):
        raise ValueError(f"Invalid experiment_id: {exp_id!r}")
    if exp_id in _existing_phase2_ids(root):
        raise ValueError(
            f"experiment_id '{exp_id}' collides with a frozen Phase 2/3 experiment directory"
        )

    if plan.get("requires_user_approval") is not True:
        raise ValueError("requires_user_approval must be boolean True")

    if plan.get("execution_authorized") is not False:
        raise ValueError(
            "execution_authorized must be boolean False; committed plans cannot self-authorize GPU runs"
        )

    if plan.get("frozen_phase3_untouched") is not True:
        raise ValueError("frozen_phase3_untouched must be boolean True")

    # Validate experiment-type-specific structure (which also verifies exact top-level keys).
    if exp_type == "multiseed_robustness":
        detail = _validate_multiseed_plan(plan, root)
    elif exp_type == "msa_ablation":
        detail = _validate_msa_ablation_plan(plan, root)
    else:
        detail = _validate_heldout_plan(plan, root)

    _validate_boltz(plan["boltz"])
    _validate_metrics(plan["metrics"])
    _validate_resources(plan["resources"])

    return {
        "valid": True,
        "schema_version": 1,
        "experiment_id": exp_id,
        "experiment_type": exp_type,
        "execution_authorized": False,
        "requires_user_approval": True,
        "frozen_phase3_untouched": True,
        "geometry_validator": plan["metrics"]["geometry_validator"],
        "record_atom_pair_distances": True,
        **detail,
    }


def validate_phase4_plan_file(path: Path, root: Path = PROJECT_ROOT) -> dict[str, Any]:
    """Load a JSON plan strictly (rejecting duplicate keys and NaN/Infinity) and validate it."""
    plan = read_json(Path(path))
    return validate_phase4_plan(plan, root=root)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m brd4_analysis.phase4.protocol",
        description="Offline schema and governance validator for Phase 4 preregistered plans.",
    )
    parser.add_argument("plan_json", type=Path, help="Path to a Phase 4 plan JSON file")
    args = parser.parse_args(argv)
    try:
        summary = validate_phase4_plan_file(args.plan_json)
    except Exception as exc:
        print(f"INVALID PLAN: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
