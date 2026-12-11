"""Offline post-cutoff ligand novelty audit against pre-cutoff BRD4-BD1 PDB ligands.

Evaluates curated post-June-2023 human BRD4-BD1 X-ray held-out complexes
against the committed offline snapshot of all experimental X-ray human
BRD4-BD1 (UniProt ``O60885``) small-molecule ligands released on or before
Boltz-2's reported PDB structural cutoff (``2023-06-01``).

Similarity metric:
    Heavy-atom Morgan fingerprint (radius 2, 2048 bits, ``removeHs=True``),
    matching Phase 1's ``brd4_analysis.descriptors.tanimoto_morgan``.

Scope limitations (explicit):
    This audit checks chemical similarity strictly against the RCSB PDB
    pre-cutoff human BRD4-BD1 X-ray ligand corpus. It does NOT check full
    ChEMBL, Boltz-2 distillation/self-training sets, other BET bromodomains
    (BRD2, BRD3, BRDT, or BRD4-BD2), non-X-ray entries, or unpublished
    checkpoint membership.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

from rdkit import Chem, DataStructs

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.descriptors import load_ccd_mol, morgan_fingerprint, tanimoto_morgan
from brd4_analysis.phase2.config import read_json, sha256

BOLTZ2_PDB_CUTOFF_DATE = "2023-06-01"

DEFAULT_PHASE4_DATA_DIR = PROJECT_ROOT / "data" / "phase4"
DEFAULT_CORPUS_PATH = DEFAULT_PHASE4_DATA_DIR / "brd4_bd1_pre_cutoff_corpus.json"
DEFAULT_CANDIDATES_PATH = DEFAULT_PHASE4_DATA_DIR / "post_cutoff_candidates.json"
DEFAULT_MANIFEST_PATH = DEFAULT_PHASE4_DATA_DIR / "manifest.json"
DEFAULT_CONTROL_25K_SDF = PROJECT_ROOT / "data" / "ccd" / "25K_ideal.sdf"
DEFAULT_OUTPUT_PATH = PROJECT_ROOT / "results" / "phase4" / "post_cutoff_novelty_audit.json"

NOVELTY_STRATA_SPEC: dict[str, Any] = {
    "low_similarity": "max_tanimoto < 0.40",
    "moderate_similarity": "0.40 <= max_tanimoto < 0.65",
    "high_similarity": "max_tanimoto >= 0.65",
    "thresholds": {
        "low_upper_exclusive": 0.40,
        "moderate_upper_exclusive": 0.65,
    },
}

SCOPE_LIMITATIONS: tuple[str, ...] = (
    "Checks chemical similarity strictly against experimental X-ray human BRD4-BD1 (UniProt O60885) non-polymer ligands released in RCSB PDB on or before 2023-06-01.",
    "Does NOT audit against full ChEMBL, PubChem, Boltz-2 distillation/training datasets, or unpublished checkpoint weights.",
    "Does NOT include other BET bromodomains (BRD2, BRD3, BRDT) or BRD4-BD2-only crystal structures; a ligand classified as low_similarity vs BRD4-BD1 could still have closer pre-cutoff analogs in BRD2/3/T or BRD4-BD2.",
    "One pre-cutoff BRD4-BD1 CCD component (QIY in 8BDS, 2023-02-15) is excluded because its deposited CCD contains an invalid pentavalent neutral nitrogen that fails RDKit sanitization from both SMILES and ideal SDF.",
)


def classify_novelty_stratum(max_tanimoto: float) -> str:
    """Assign an explicit novelty stratum from maximum pre-cutoff Tanimoto."""
    if max_tanimoto < 0.40:
        return "low_similarity"
    if max_tanimoto < 0.65:
        return "moderate_similarity"
    return "high_similarity"


def load_heavy_mol_from_smiles(smiles: str) -> Chem.Mol:
    """Parse a SMILES string into a sanitized RDKit heavy-atom graph."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit failed to sanitize SMILES: {smiles!r}")
    return Chem.RemoveHs(mol)


def verify_phase4_manifest(
    manifest_path: Path = DEFAULT_MANIFEST_PATH,
    root: Path = PROJECT_ROOT,
) -> dict[str, Any]:
    """Verify SHA-256 and byte length for every file listed in ``data/phase4/manifest.json``."""
    manifest = read_json(manifest_path)
    files = manifest.get("files")
    if not isinstance(files, dict) or not files:
        raise ValueError(f"Manifest {manifest_path} contains no files mapping")

    verified: dict[str, dict[str, Any]] = {}
    root_resolved = Path(root).resolve()
    for rel_path, spec in sorted(files.items()):
        if "\\" in rel_path or rel_path.startswith("/") or ".." in Path(rel_path).parts:
            raise ValueError(f"Invalid relative path in manifest: {rel_path!r}")
        full_path = (root_resolved / rel_path).resolve()
        if not full_path.is_relative_to(root_resolved):
            raise ValueError(f"Manifest path escapes repository root: {rel_path!r}")
        if not full_path.is_file():
            raise ValueError(f"Manifest file missing on disk: {rel_path}")
        actual_sha = sha256(full_path)
        actual_size = full_path.stat().st_size
        if actual_sha != spec["sha256"]:
            raise ValueError(
                f"SHA-256 mismatch for {rel_path}: expected {spec['sha256']}, got {actual_sha}"
            )
        if actual_size != spec["size_bytes"]:
            raise ValueError(
                f"Size mismatch for {rel_path}: expected {spec['size_bytes']}, got {actual_size}"
            )
        verified[rel_path] = {"sha256": actual_sha, "size_bytes": actual_size}

    return {
        "manifest_path": Path(manifest_path).resolve().relative_to(root_resolved).as_posix(),
        "manifest_sha256": sha256(manifest_path),
        "retrieved_utc": manifest["retrieved_utc"],
        "files_verified": len(verified),
        "files": verified,
    }


def _fp_tanimoto_detail(fp_a, bits_a: set[int], fp_b, bits_b: set[int]) -> dict[str, Any]:
    return {
        "tanimoto": float(DataStructs.TanimotoSimilarity(fp_a, fp_b)),
        "on_bits_a": len(bits_a),
        "on_bits_b": len(bits_b),
        "common_bits": len(bits_a & bits_b),
        "union_bits": len(bits_a | bits_b),
    }


def compute_novelty_audit(
    corpus_path: Path = DEFAULT_CORPUS_PATH,
    candidates_path: Path = DEFAULT_CANDIDATES_PATH,
    manifest_path: Path = DEFAULT_MANIFEST_PATH,
    control_25k_sdf_path: Path = DEFAULT_CONTROL_25K_SDF,
    root: Path = PROJECT_ROOT,
) -> dict[str, Any]:
    """Compute the offline post-cutoff ligand novelty audit deterministically."""
    manifest_check = verify_phase4_manifest(manifest_path=manifest_path, root=root)
    corpus = read_json(corpus_path)
    candidates_doc = read_json(candidates_path)

    cutoff_date = corpus["cutoff_date"]
    if cutoff_date != BOLTZ2_PDB_CUTOFF_DATE or candidates_doc["cutoff_date"] != BOLTZ2_PDB_CUTOFF_DATE:
        raise ValueError(
            f"Cutoff date mismatch: expected {BOLTZ2_PDB_CUTOFF_DATE}, "
            f"got corpus={cutoff_date!r}, candidates={candidates_doc['cutoff_date']!r}"
        )

    # Index pre-cutoff corpus ligands with strict cutoff validation.
    corpus_entries: list[dict[str, Any]] = []
    corpus_inchikeys: set[str] = set()
    for lig in corpus["ligands"]:
        rel = lig["earliest_release_date"]
        if rel > cutoff_date:
            raise ValueError(
                f"Pre-cutoff corpus entry {lig['comp_id']} has earliest_release_date {rel} > {cutoff_date}"
            )
        mol = load_heavy_mol_from_smiles(lig["smiles_stereo"])
        fp = morgan_fingerprint(mol)
        bits = set(fp.GetOnBits())
        ik = lig["inchikey"]
        if ik in corpus_inchikeys:
            raise ValueError(f"Duplicate InChIKey in pre-cutoff corpus: {ik} ({lig['comp_id']})")
        corpus_inchikeys.add(ik)
        corpus_entries.append(
            {
                "comp_id": lig["comp_id"],
                "name": lig["name"],
                "inchikey": ik,
                "earliest_release_date": rel,
                "pre_cutoff_pdb_ids": list(lig["pre_cutoff_pdb_ids"]),
                "fp": fp,
                "bits": bits,
            }
        )

    # Load 4MEN/25K control ligand from committed Phase 1 CCD ideal SDF.
    mol_25k = load_ccd_mol(control_25k_sdf_path)
    fp_25k = morgan_fingerprint(mol_25k)
    bits_25k = set(fp_25k.GetOnBits())

    # Load and validate held-out post-cutoff candidates.
    root_resolved = Path(root).resolve()
    candidate_mols: dict[str, Chem.Mol] = {}
    candidate_fps: dict[str, tuple[Any, set[int]]] = {}
    candidate_inchikeys: set[str] = set()

    for cand in candidates_doc["candidates"]:
        pdb_id = cand["pdb_id"]
        rel = cand["initial_release_date"]
        if rel <= cutoff_date:
            raise ValueError(
                f"Held-out candidate {pdb_id} has initial_release_date {rel} <= {cutoff_date}"
            )
        lig = cand["ligand"]
        mol_smi = load_heavy_mol_from_smiles(lig["smiles_stereo"])
        sdf_path = (root_resolved / lig["ideal_sdf_path"]).resolve()
        mol_sdf = load_ccd_mol(sdf_path)

        fp_smi = morgan_fingerprint(mol_smi)
        fp_sdf = morgan_fingerprint(mol_sdf)
        if set(fp_smi.GetOnBits()) != set(fp_sdf.GetOnBits()):
            raise ValueError(
                f"SMILES vs ideal SDF Morgan fingerprint mismatch for {pdb_id}/{lig['comp_id']}"
            )
        ik_smi = Chem.MolToInchiKey(mol_smi)
        ik_sdf = Chem.MolToInchiKey(mol_sdf)
        if ik_smi != ik_sdf or ik_smi != lig["inchikey"]:
            raise ValueError(
                f"InChIKey mismatch for {pdb_id}/{lig['comp_id']}: "
                f"smi={ik_smi}, sdf={ik_sdf}, json={lig['inchikey']}"
            )
        if ik_smi in candidate_inchikeys:
            raise ValueError(f"Duplicate candidate InChIKey detected: {ik_smi} ({pdb_id})")
        candidate_inchikeys.add(ik_smi)

        candidate_mols[pdb_id] = mol_sdf
        candidate_fps[pdb_id] = (fp_sdf, set(fp_sdf.GetOnBits()))

    if "9FWX" not in candidate_mols:
        raise ValueError("Required held-out reference complex 9FWX (A1IGX) missing from candidates")
    mol_a1igx = candidate_mols["9FWX"]
    fp_a1igx, bits_a1igx = candidate_fps["9FWX"]

    # Cross-check: 25K vs A1IGX must match Phase 2 32SC_assessment.json (10/64 = 0.15625).
    cross_25k_vs_a1igx = tanimoto_morgan(mol_25k, mol_a1igx)
    if cross_25k_vs_a1igx["common_bits"] != 10 or cross_25k_vs_a1igx["union_bits"] != 64:
        raise ValueError(
            f"Unexpected 25K vs A1IGX cross-check: expected 10/64, got {cross_25k_vs_a1igx}"
        )

    # Evaluate each candidate against the full pre-cutoff BRD4-BD1 corpus, 25K, and A1IGX.
    audit_candidates: list[dict[str, Any]] = []
    stratum_counts: Counter[str] = Counter()

    for cand in sorted(candidates_doc["candidates"], key=lambda c: c["pdb_id"]):
        pdb_id = cand["pdb_id"]
        lig = cand["ligand"]
        fp_c, bits_c = candidate_fps[pdb_id]

        scored_neighbors: list[tuple[float, str, dict[str, Any]]] = []
        for entry in corpus_entries:
            detail = _fp_tanimoto_detail(fp_c, bits_c, entry["fp"], entry["bits"])
            scored_neighbors.append(
                (
                    detail["tanimoto"],
                    entry["comp_id"],
                    {
                        "comp_id": entry["comp_id"],
                        "name": entry["name"],
                        "inchikey": entry["inchikey"],
                        "earliest_release_date": entry["earliest_release_date"],
                        "pre_cutoff_pdb_ids": entry["pre_cutoff_pdb_ids"],
                        "tanimoto": detail["tanimoto"],
                        "common_bits": detail["common_bits"],
                        "union_bits": detail["union_bits"],
                        "on_bits_candidate": detail["on_bits_a"],
                        "on_bits_neighbor": detail["on_bits_b"],
                    },
                )
            )
        scored_neighbors.sort(key=lambda item: (-item[0], item[1]))
        top3 = [item[2] for item in scored_neighbors[:3]]
        nearest = top3[0]
        max_sim = nearest["tanimoto"]
        stratum = classify_novelty_stratum(max_sim)
        stratum_counts[stratum] += 1

        vs_25k = _fp_tanimoto_detail(fp_c, bits_c, fp_25k, bits_25k)
        vs_a1igx = _fp_tanimoto_detail(fp_c, bits_c, fp_a1igx, bits_a1igx)

        audit_candidates.append(
            {
                "pdb_id": pdb_id,
                "title": cand["title"],
                "initial_release_date": cand["initial_release_date"],
                "resolution_A": cand["resolution_A"],
                "r_free": cand["r_free"],
                "primary_citation_doi": cand["primary_citation_doi"],
                "polymer": {
                    "uniprot_accession": cand["polymer"]["uniprot_accession"],
                    "auth_asym_id": cand["polymer"]["auth_asym_id"],
                    "sequence_length": cand["polymer"]["sequence_length"],
                    "aligned_uniprot_range": cand["polymer"]["aligned_uniprot_range"],
                    "mutation_count": cand["polymer"]["mutation_count"],
                },
                "ligand": {
                    "comp_id": lig["comp_id"],
                    "name": lig["name"],
                    "formula": lig["formula"],
                    "heavy_atom_count": lig["heavy_atom_count"],
                    "chiral_center_count": lig["chiral_center_count"],
                    "chiral_centers": lig["chiral_centers"],
                    "is_chiral": lig["is_chiral"],
                    "is_macrocycle": lig["is_macrocycle"],
                    "inchikey": lig["inchikey"],
                    "smiles_stereo": lig["smiles_stereo"],
                    "rscc": lig["rscc"],
                    "ideal_sdf_path": lig["ideal_sdf_path"],
                    "in_pre_cutoff_brd4_bd1_corpus": lig["inchikey"] in corpus_inchikeys,
                },
                "novelty_stratum": stratum,
                "max_tanimoto_pre_cutoff_brd4_bd1": max_sim,
                "nearest_pre_cutoff_comp_id": nearest["comp_id"],
                "nearest_pre_cutoff_name": nearest["name"],
                "nearest_pre_cutoff_pdb_ids": nearest["pre_cutoff_pdb_ids"],
                "nearest_pre_cutoff_earliest_release_date": nearest["earliest_release_date"],
                "nearest_pre_cutoff_bits": {
                    "common_bits": nearest["common_bits"],
                    "union_bits": nearest["union_bits"],
                    "on_bits_candidate": nearest["on_bits_candidate"],
                    "on_bits_neighbor": nearest["on_bits_neighbor"],
                },
                "top_3_nearest_neighbors": top3,
                "tanimoto_vs_25K": vs_25k,
                "tanimoto_vs_A1IGX": vs_a1igx,
                "selection_rationale": cand["selection_rationale"],
            }
        )

    # Compute intra-benchmark pairwise Tanimoto matrix across held-out candidates.
    sorted_pdbs = [row["pdb_id"] for row in audit_candidates]
    pairwise: list[dict[str, Any]] = []
    for i, pdb_a in enumerate(sorted_pdbs):
        fp_a, bits_a = candidate_fps[pdb_a]
        for pdb_b in sorted_pdbs[i + 1 :]:
            fp_b, bits_b = candidate_fps[pdb_b]
            detail = _fp_tanimoto_detail(fp_a, bits_a, fp_b, bits_b)
            pairwise.append(
                {
                    "pdb_a": pdb_a,
                    "pdb_b": pdb_b,
                    "tanimoto": detail["tanimoto"],
                    "common_bits": detail["common_bits"],
                    "union_bits": detail["union_bits"],
                }
            )

    return {
        "schema_version": "1.0",
        "cutoff_date": cutoff_date,
        "fingerprint_spec": {
            "type": "Morgan",
            "radius": 2,
            "nbits": 2048,
            "heavy_atom_graph": True,
            "remove_hs": True,
            "matches_phase1_function": "brd4_analysis.descriptors.tanimoto_morgan",
        },
        "novelty_strata_spec": NOVELTY_STRATA_SPEC,
        "provenance": {
            "manifest_verified": True,
            "manifest_path": manifest_check["manifest_path"],
            "manifest_sha256": manifest_check["manifest_sha256"],
            "retrieved_utc": manifest_check["retrieved_utc"],
            "files_verified": manifest_check["files_verified"],
            "control_25k_sdf_path": "data/ccd/25K_ideal.sdf",
            "control_25k_sdf_sha256": sha256(control_25k_sdf_path),
        },
        "pre_cutoff_corpus_summary": {
            "uniprot_accession": corpus["uniprot_accession"],
            "experimental_method": corpus["experimental_method"],
            "bd1_domain_filter": corpus["bd1_domain_filter"],
            "ligand_filter": corpus["ligand_filter"],
            "summary_counts": corpus["summary_counts"],
            "excluded_sanitization_failed": corpus["excluded_sanitization_failed"],
        },
        "excluded_duplicates": candidates_doc["excluded_duplicates"],
        "cross_checks": {
            "25K_vs_A1IGX_morgan": cross_25k_vs_a1igx,
            "matches_32SC_assessment_10_over_64": (
                cross_25k_vs_a1igx["common_bits"] == 10
                and cross_25k_vs_a1igx["union_bits"] == 64
                and cross_25k_vs_a1igx["tanimoto"] == 10 / 64
            ),
            "32SC_assessment_reference": "data/phase2/review/32SC_assessment.json",
        },
        "held_out_summary": {
            "candidate_count": len(audit_candidates),
            "chiral_candidate_count": sum(1 for c in audit_candidates if c["ligand"]["is_chiral"]),
            "macrocycle_candidate_count": sum(
                1 for c in audit_candidates if c["ligand"]["is_macrocycle"]
            ),
            "unique_inchikey_count": len(candidate_inchikeys),
            "stratum_counts": {
                "low_similarity": stratum_counts["low_similarity"],
                "moderate_similarity": stratum_counts["moderate_similarity"],
                "high_similarity": stratum_counts["high_similarity"],
            },
            "max_intra_benchmark_tanimoto": max(p["tanimoto"] for p in pairwise) if pairwise else 0.0,
        },
        "candidates": audit_candidates,
        "candidate_pairwise_tanimoto": pairwise,
        "scope_limitations": list(SCOPE_LIMITATIONS),
    }


def write_novelty_audit(
    output_path: Path = DEFAULT_OUTPUT_PATH,
    corpus_path: Path = DEFAULT_CORPUS_PATH,
    candidates_path: Path = DEFAULT_CANDIDATES_PATH,
    manifest_path: Path = DEFAULT_MANIFEST_PATH,
    control_25k_sdf_path: Path = DEFAULT_CONTROL_25K_SDF,
    root: Path = PROJECT_ROOT,
) -> Path:
    """Compute and write deterministic UTF-8 LF JSON to ``output_path``."""
    audit = compute_novelty_audit(
        corpus_path=corpus_path,
        candidates_path=candidates_path,
        manifest_path=manifest_path,
        control_25k_sdf_path=control_25k_sdf_path,
        root=root,
    )
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    out.write_bytes(payload)
    return out


if __name__ == "__main__":
    written = write_novelty_audit()
    print(f"Wrote {written}")
