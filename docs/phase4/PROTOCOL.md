# Phase 4 — Offline Validation, Novelty Audit, and Preregistered Plans

**Status:** Offline validation complete. **No GPU inference has been approved or executed.**
Phase 1 (`data/`, `results/summary.json`, `docs/REPORT.md`), Phase 2 (`src/brd4_analysis/phase2/`),
and Phase 3 (`experiments/phase2/4men_msa_s20261019_v1/`) remain completely untouched and
cryptographically verified.

## 1. Completed Offline Work

### A. Read-only atom-level diagnostics on Phase 3 (`4men_model_0.cif`)
- Code: `src/brd4_analysis/phase4/atom_diagnostics.py`
- Output: `results/phase4/4men_atom_diagnostics.json`
- **Key findings (heavy-atom geometry only; does not modify `metrics.json`):**
  - The key KAc-mimetic anchor **`A:ASN140:ND2 -- 25K:N2`** shifts outward by **`+0.2898 Å`**
    (from `2.8444 Å` in crystal `4MEN` to `3.1342 Å` in `4men_model_0.cif`)—the single largest
    distance shift among all 13 pocket residues despite a `0.1405 Å` global ligand RMSD.
  - All 13 residues within `5.0 Å` retain the exact same closest atom-pair identity.
  - Exact 3.5 Å boundary crossings explaining the `0.40` recall / `0.667` precision drop:
    - `A:PRO82:O -- 25K:C8`: `3.4849 → 3.5449 Å` (`+0.060 Å`, FN at 3.5 Å)
    - `A:LEU92:CD1 -- 25K:N`: `3.4665 → 3.5734 Å` (`+0.107 Å`, FN at 3.5 Å)
    - `A:TRP81:CH2 -- 25K:C2`: `3.4204 → 3.5584 Å` (`+0.138 Å`, FN at 3.5 Å)
    - `A:MET149:SD -- 25K:C`: `3.6429 → 3.4772 Å` (`-0.166 Å`, FP at 3.5 Å)

### B. Stricter Phase 4 physical geometry validator & adversarial sensitivity tests
- Code: `src/brd4_analysis/phase4/geometry_v2.py`
- Tests: `tests/test_validator_sensitivity.py`
- Adds relative bond-length tolerances (`≤ 10%`), signed global scale-bias detection (`≤ 4%`),
  tighter absolute bond (`≤ 0.15 Å`), angle (`≤ 15°`), aromatic planarity (`≤ 0.05 Å`), and
  protein–ligand overlap (`< 0.50 Å`) thresholds, plus 3D tetrahedral chirality checks
  (signed chiral volume + 3D CIP parity).
- Empirically calibrated so both crystal `4MEN` (max bond deviation `0.118 Å` / `+8.6%`, mean
  scale bias `+2.22%`) and `4men_model_0.cif` pass, while **+12% uniform centroid expansion**
  reproduces the Phase 3 audit's Phase 2 blind spot and is cleanly rejected by Phase 4 alongside
  `±5%`/`-12%` scaling, aromatic ring puckering, clashes, reflections, and chiral inversion/flattening.

### C. Automated Phase 3 SHA-256 provenance chain audit
- Code: `src/brd4_analysis/phase4/evidence_integrity.py`
- Tests: `tests/test_phase4_diagnostics.py`
- Verifies all 17 required Phase 3 artifacts, every SHA-256 link (`manifest.json` → `runtime.json`
  → `4men_model_0.cif` / `confidence` → `metrics.json`), and live metric recomputation in CI.

### D. Pre-cutoff BRD4-BD1 corpus & post-2023 held-out novelty audit
- Code: `src/brd4_analysis/phase4/novelty_audit.py`
- Pinned inputs: `data/phase4/` (`479` pre-cutoff human BRD4-BD1 X-ray entries `≤ 2023-06-01`,
  `424` unique valid heavy-atom CCD ligands; `manifest.json` SHA-256 verified)
- Output: `results/phase4/post_cutoff_novelty_audit.json`
- Tests: `tests/test_phase4_novelty.py` (strictly offline)
- Curated 5-complex post-cutoff held-out benchmark (wild-type monomeric human BRD4-BD1,
  `1.04–1.45 Å`, full occupancy, distinct InChIKeys, `32SC` explicitly excluded as a duplicate of `9FWX`):

| PDB | Released | Res (Å) | CCD | Heavy Atoms | Chiral | Max Tanimoto vs Pre-Cutoff BRD4-BD1 | Nearest Pre-Cutoff Neighbor | Stratum |
|---|---|---|---|---:|---:|---:|---|---|
| `8IBQ` | `2023-10-04` | 1.45 | `OWO` | 24 | 0 | `0.1867` | `08J` (`3U5K`, 2011) | `low_similarity` |
| `8YMH` | `2025-03-12` | 1.04 | `A1LZE` | 29 | 1 (`2R`) | `0.2955` | `N1D` (`4UIZ`, 2015) | `low_similarity` |
| `8V9F` | `2024-12-18` | 1.22 | `YPB` | 36 | 1 (`4bS`, macrocycle) | `0.5352` | `6RX` (`5KDH`, 2017) | `moderate_similarity` |
| `9FWX` | `2024-08-07` | 1.25 | `A1IGX` | 19 | 0 | `0.6200` | `KCL` (`8GQ0`, 2023) | `moderate_similarity` |
| `8WQO` | `2024-07-24` | 1.13 | `X3L` | 30 | 1 (`3R`) | `0.7031` | `EDF` (`6LIH`, 2020) | `high_similarity` |

**Scope caveat:** Similarity is measured against the PDB human BRD4-BD1 X-ray pre-cutoff corpus
(`≤ 2023-06-01`). It does not rule out exposure via other BET bromodomains (`BRD2`/`BRD3`/`BRDT`/
`BRD4-BD2`), ChEMBL affinity data, or Boltz-2 distillation sets.

## 2. Preregistered Phase 4 Plans (`configs/phase4/`)

Validated offline by `src/brd4_analysis/phase4/protocol.py` (`tests/test_phase4_protocol.py`).
Every committed plan enforces `execution_authorized: false`, `geometry_validator: "phase4_geometry_v2"`,
`record_atom_pair_distances: true`, and non-oracle primary sample selection:

| Plan | Experiment ID | Scope | Planned Predictions | Ready After Approval? |
|---|---|---|---:|---|
| `configs/phase4/4men_multiseed_plan.json` | `phase4_4men_multiseed_5x5_v1` | 4MEN variance & confidence calibration (5 seeds × 5 samples) | 25 | Yes (MSA pinned) |
| `configs/phase4/4men_msa_ablation_plan.json` | `phase4_4men_msa_ablation_v1` | Paired MSA depth ablation (`8192` vs `64` vs `empty`, 3 seeds × 1 sample) | 9 | Yes (MSA pinned) |
| `configs/phase4/heldout_post2023_plan.json` | `phase4_heldout_post2023_5x3x5_v1` | 5 post-cutoff held-out complexes across novelty strata (3 seeds × 5 samples) | 75 | Pending MSA acquisition for 5 targets |

## 3. Offline Verification Commands

```bash
.venv/Scripts/python.exe -m pytest
.venv/Scripts/python.exe -m brd4_analysis.phase4.protocol configs/phase4/4men_multiseed_plan.json
.venv/Scripts/python.exe -m brd4_analysis.phase4.protocol configs/phase4/4men_msa_ablation_plan.json
.venv/Scripts/python.exe -m brd4_analysis.phase4.protocol configs/phase4/heldout_post2023_plan.json
```
