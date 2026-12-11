"""Strictly offline verification of the Phase 4 post-cutoff ligand novelty audit."""

from __future__ import annotations

import json
import shutil

import pytest

from brd4_analysis.constants import PROJECT_ROOT
from brd4_analysis.phase2.config import read_json
from brd4_analysis.phase4.novelty_audit import (
    BOLTZ2_PDB_CUTOFF_DATE,
    DEFAULT_CANDIDATES_PATH,
    DEFAULT_CORPUS_PATH,
    DEFAULT_MANIFEST_PATH,
    DEFAULT_OUTPUT_PATH,
    DEFAULT_PHASE4_DATA_DIR,
    classify_novelty_stratum,
    compute_novelty_audit,
    verify_phase4_manifest,
)


def test_phase4_manifest_sha256s_match_files_on_disk():
    """Every file in data/phase4/manifest.json must exist and match its SHA-256 and size."""
    verified = verify_phase4_manifest(DEFAULT_MANIFEST_PATH, root=PROJECT_ROOT)
    assert verified["files_verified"] == 7
    assert "data/phase4/brd4_bd1_pre_cutoff_corpus.json" in verified["files"]
    assert "data/phase4/post_cutoff_candidates.json" in verified["files"]
    for comp_id in ("A1IGX", "A1LZE", "OWO", "X3L", "YPB"):
        assert f"data/phase4/ccd/{comp_id}_ideal.sdf" in verified["files"]


def test_phase4_manifest_detects_tampered_file(tmp_path):
    """Modifying a manifested file must cause verify_phase4_manifest to raise ValueError."""
    fake_root = tmp_path / "repo"
    shutil.copytree(DEFAULT_PHASE4_DATA_DIR, fake_root / "data" / "phase4")
    tampered = fake_root / "data" / "phase4" / "post_cutoff_candidates.json"
    tampered.write_bytes(tampered.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        verify_phase4_manifest(
            fake_root / "data" / "phase4" / "manifest.json",
            root=fake_root,
        )


def test_compute_novelty_audit_reproduces_committed_output_byte_for_byte():
    """Live offline recomputation must reproduce results/phase4/post_cutoff_novelty_audit.json."""
    recomputed = compute_novelty_audit()
    committed_bytes = DEFAULT_OUTPUT_PATH.read_bytes()
    assert b"\r\n" not in committed_bytes, "Output JSON must use LF line endings"

    recomputed_bytes = (
        json.dumps(recomputed, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode("utf-8")
    assert recomputed_bytes == committed_bytes
    assert json.loads(committed_bytes.decode("utf-8")) == recomputed


def test_phase4_data_json_files_use_lf_line_endings():
    """All committed Phase 4 JSON files must use deterministic LF line endings."""
    for path in (
        DEFAULT_CORPUS_PATH,
        DEFAULT_CANDIDATES_PATH,
        DEFAULT_MANIFEST_PATH,
        DEFAULT_OUTPUT_PATH,
    ):
        assert b"\r\n" not in path.read_bytes(), f"CRLF detected in {path}"


def test_cutoff_dates_enforced_for_corpus_and_candidates():
    """All pre-cutoff corpus entries must be <= 2023-06-01; all candidates > 2023-06-01."""
    corpus = read_json(DEFAULT_CORPUS_PATH)
    candidates_doc = read_json(DEFAULT_CANDIDATES_PATH)

    assert corpus["cutoff_date"] == BOLTZ2_PDB_CUTOFF_DATE == "2023-06-01"
    assert candidates_doc["cutoff_date"] == BOLTZ2_PDB_CUTOFF_DATE == "2023-06-01"
    assert len(corpus["ligands"]) >= 400

    corpus_iks = set()
    for lig in corpus["ligands"]:
        assert lig["earliest_release_date"] <= BOLTZ2_PDB_CUTOFF_DATE
        assert lig["pre_cutoff_pdb_ids"]
        assert lig["heavy_atom_count"] >= 8
        corpus_iks.add(lig["inchikey"])
    assert len(corpus_iks) == len(corpus["ligands"])

    for cand in candidates_doc["candidates"]:
        assert cand["initial_release_date"] > BOLTZ2_PDB_CUTOFF_DATE
        assert cand["resolution_A"] <= 2.2
        assert cand["ligand"]["heavy_atom_count"] >= 12
        assert cand["ligand"]["covalent_bond_count"] == 0
        assert cand["polymer"]["uniprot_accession"] == "O60885"
        start, end = cand["polymer"]["aligned_uniprot_range"]
        assert start <= 55 and end >= 160


def test_32sc_excluded_as_9fwx_duplicate_and_25k_vs_a1igx_cross_check():
    """32SC must be explicitly excluded as a duplicate of 9FWX, and 25K vs A1IGX == 10/64."""
    audit = read_json(DEFAULT_OUTPUT_PATH)
    assessment_32sc = read_json(PROJECT_ROOT / "data/phase2/review/32SC_assessment.json")

    candidate_pdbs = {c["pdb_id"] for c in audit["candidates"]}
    assert "9FWX" in candidate_pdbs
    assert "32SC" not in candidate_pdbs

    excluded = {row["excluded_pdb_id"]: row for row in audit["excluded_duplicates"]}
    assert "32SC" in excluded
    assert excluded["32SC"]["duplicate_of_pdb_id"] == "9FWX"
    assert excluded["32SC"]["ligand_comp_id"] == "A1IGX"
    assert excluded["32SC"]["assessment_reference"] == "data/phase2/review/32SC_assessment.json"

    cross = audit["cross_checks"]["25K_vs_A1IGX_morgan"]
    assert cross == assessment_32sc["25K_vs_A1IGX_morgan"]
    assert cross["common_bits"] == 10
    assert cross["union_bits"] == 64
    assert cross["tanimoto"] == pytest.approx(10 / 64, abs=1e-12)
    assert audit["cross_checks"]["matches_32SC_assessment_10_over_64"] is True

    row_9fwx = next(c for c in audit["candidates"] if c["pdb_id"] == "9FWX")
    assert row_9fwx["ligand"]["comp_id"] == "A1IGX"
    assert row_9fwx["tanimoto_vs_25K"]["tanimoto"] == pytest.approx(10 / 64, abs=1e-12)
    assert row_9fwx["nearest_pre_cutoff_comp_id"] == "KCL"
    assert row_9fwx["max_tanimoto_pre_cutoff_brd4_bd1"] == pytest.approx(0.62, abs=1e-12)
    assert row_9fwx["novelty_stratum"] == "moderate_similarity"


def test_candidate_diversity_chirality_unique_inchikeys_and_strata():
    """Held-out set must have 5 unique InChIKeys, chiral representation, and all 3 strata."""
    audit = read_json(DEFAULT_OUTPUT_PATH)
    candidates = audit["candidates"]
    assert len(candidates) == 5

    inchikeys = [c["ligand"]["inchikey"] for c in candidates]
    assert len(set(inchikeys)) == 5
    assert all(not c["ligand"]["in_pre_cutoff_brd4_bd1_corpus"] for c in candidates)

    chiral_cands = [c for c in candidates if c["ligand"]["is_chiral"]]
    assert len(chiral_cands) >= 1
    assert audit["held_out_summary"]["chiral_candidate_count"] == len(chiral_cands) == 3
    for c in chiral_cands:
        assert c["ligand"]["chiral_center_count"] >= 1
        assert len(c["ligand"]["chiral_centers"]) == c["ligand"]["chiral_center_count"]

    strata = {c["novelty_stratum"] for c in candidates}
    assert strata == {"low_similarity", "moderate_similarity", "high_similarity"}
    for c in candidates:
        assert c["novelty_stratum"] == classify_novelty_stratum(
            c["max_tanimoto_pre_cutoff_brd4_bd1"]
        )
        assert len(c["top_3_nearest_neighbors"]) == 3
        sims = [n["tanimoto"] for n in c["top_3_nearest_neighbors"]]
        assert sims == sorted(sims, reverse=True)
        assert sims[0] == c["max_tanimoto_pre_cutoff_brd4_bd1"]

    # Scope limitations must explicitly note non-coverage of ChEMBL and other BET domains.
    lim_text = " ".join(audit["scope_limitations"]).lower()
    assert "chembl" in lim_text
    assert "brd2" in lim_text and "brd3" in lim_text
