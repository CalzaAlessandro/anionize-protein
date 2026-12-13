# Implementation validation

## Release 1.0.0 verification — 13 December 2026

All automated tests, residue parameterization checks, multi-force-field
transfers, standalone Amber 25 `tleap` builds, and the full 585-residue HSA
reference series passed for `anionize-protein v1.0.0`.

### 1. Automated test suite

- **285 unit and integration tests passed** (`OK`, 5 skipped where local
  AmberTools/RDKit binaries are absent) on macOS arm64 (Python `3.12`, OpenMM
  `8.6.1`) and GitHub Actions CI (`ubuntu-latest`, Python `3.11–3.14`).
- Covers CLI subcommands (`check`, `prepare`, `fetch`, `model`, `run`,
  `doctor`), accessibility ranking (`accessible-volume-v1`), rotational and
  translational invariance, buried-site fallback, custom `--site-order` input
  formats (plain-text `A:199`/`A:1:terminal`, custom CSV, `SITE_ORDER.csv`
  replay), upfront topology validation, PROPKA `OCO` recognition and fixed
  `−1` control, `ZC` atom-type injection across all three force fields, and
  Amber/OpenMM/GROMACS export round trips.

### 2. 28-state Amber-coherent RESP library

- All **28/28 succinylated amine templates** (`LSU`, `LSN`, `LSC`, `LYZ`,
  `LSB`, and 23 N-terminal α-amine states including `PRZ`, `HDZ`/`HPZ`,
  `CXZ`/`CMZ`) completed two-conformer (`alpha` + `extended`) `HF/6-31G(d)`
  optimization and Merz–Kollman ESP two-stage RESP fitting in Gaussian 16 and
  AmberTools.
- **ESP relative RMS:** median `0.024`, range `0.013–0.042` (well below the
  `0.30` acceptance screen; full table in
  [`parameters/validation_summary.csv`](../parameters/validation_summary.csv)).
- **Charge accuracy:** every template recovers its exact integer formal charge
  within `3 × 10⁻⁶ e` with fixed `ACE`/`NME` cap charges (and fixed
  `ACE–CYX–NME` disulfide partner charges for `CXZ`).

### 3. Dedicated `ZC` atom type and torsion benchmark (`anionize_torsions.frcmod`)

- Verified against all `429` Amber 25 (`parm` + `lib`) atom types and all
  OpenMM force-field XMLs that **`ZC`** is completely unused (case-insensitively)
  and distinct from `cationize-protein`'s `JC`.
- Assigned `ZC` to succinylated lysine `CE` (`LSU`, `LSN`, `LSC`, `LSB`);
  `CB/CG/CD` use `CT`, and proline `PRZ` ring `CD` stays `CT`. Native `PRO`,
  `HYP`, and `PRZ` `CT–CT–N–C` parameters are completely untouched.
- Fitted `CT–ZC–N–C` (`CD–CE–NZ–S1`, `tA`) against relaxed
  `wB97XD/6-311++G(d,p)` SMD-water torsion scans (`V1 = 0.233 [180°]`,
  `V2 = 0.128 [0°]`, `V3 = 0.126 [0°] kcal/mol`):

| Dihedral | Unpatched `CT` (GBn2) | With `ZC` `anionize_torsions.frcmod` (GBn2) | QM `wB97XD/6-311++G(d,p)` SMD |
|---|---|---|---|
| `tA` (`CD–CE–NZ–S1`) barrier | `11.79 kcal/mol` | `5.67 kcal/mol` | `5.63 kcal/mol` |
| `tA` (`CD–CE–NZ–S1`) profile RMSE | `1.998 kcal/mol` | `0.094 kcal/mol` | — |
| `tB`, `tC`, `tD` arm torsions RMSE | — | `0.97`, `1.37`, `0.58 kcal/mol` (transferred Amber terms) | — |

### 4. Multi-force-field and standalone Amber 25 `tleap` verification

- **84/84 template × force-field pairs** (`28` templates × `ff14SB`, `ff19SB`
  with CMAP, `ff99SBildn`) verified in OpenMM vacuum and GBn2 with finite
  energies/forces and exact charge retention.
- **Standalone Amber 25 `tleap`:** verified clean loading of all templates
  with `leaprc.protein.ff14SB` + `anionize_torsions.frcmod` (`Errors = 0`),
  including a combined chimeric peptide `{ ALZ PRO ASC LSU GLT }` mixing both
  `anionize-protein` (`ZC`) and `cationize-protein` (`JC`) templates alongside
  native `PRO` in one topology.

### 5. HSA reference series (`examples/HSA`, `1n5u_native_ready.pdb`)

Generated end-to-end with `anionize-protein 1.0.0` (`openmm` on OpenCL,
`accessible-volume-v1`, probe radius `1.4 Å`, `ff14SB`, `propka` at pH `7.4`,
`--restraint-atoms backbone`, planned order; completed in `10m 04s`):

| Level | Modified amines | Fraction of 60 | Atoms | Net charge, e | Disulfides | Modified residues |
|---|---:|---:|---:|---:|---:|---|
| `0%` | 0 | 0.00% | 9,228 | −14 | 17 | — |
| `25%` | 15 | 25.00% | 9,363 | −44 | 17 | 15 `LSU` |
| `50%` | 30 | 50.00% | 9,498 | −74 | 17 | 30 `LSU` |
| `75%` | 45 | 75.00% | 9,633 | −104 | 17 | 45 `LSU` |
| `100%` | 60 | 100.00% | 9,768 | −134 | 17 | 59 `LSU`, 1 `ASZ` |

- N-terminal Asp1 (`ASZ`) modified at step 55; buried Lys106 handled cleanly
  via the buried-site fallback at step 60.
- Verified at all five checkpoints: `1:1` topology/PDB atom identity and order,
  cumulative modification set inclusion, coordinate rounding `≤ 0.0005 Å`,
  all `17/17` `CYX` disulfides retained, and all native protonation states
  unchanged under PROPKA at pH `7.4`.

### 6. Quickstart peptide and shared workflow components

- Bundled 3-residue Lys–Gly–Lys peptide (`examples/pdb_checks/reference_peptide.pdb`)
  verified end-to-end across `0/25/50/75/100%` checkpoints (`54 → 81` atoms,
  formal charge `+2 → −4 e`) with Amber, OpenMM, and split GROMACS
  (`forcefield.itp`/`protein.itp`) exports.
- Shared `fetch` (RCSB PDB + UniProt), `prepare` (PDBFixer + PROPKA +
  UniProt disulfide mapping), `model` (MODELLER / ESMFold2), and GROMACS/Amber
  export serialization share the same verified implementation layer as
  `cationize-protein`.

## Qualification limits and ongoing benchmarks

- The `accessible-volume-v1` ranking rule has no fitted parameters and is not
  calibrated against site-resolved experimental succinylation kinetics. Use
  `--site-order` when experimental proteomics/MS site orders are available.
- Explicit-solvent dipeptide MD benchmarks (`LSU` vs native `LYS` across
  `ff14SB` and `ff19SB`) are in progress to quantify Ramachandran and
  side-chain rotamer distributions in explicit water.
- Old Amber/GROMACS executables without CMAP support cannot run `ff19SB`
  exports accurately. Always verify single-point energies and preprocessing
  logs when combining exported proteins with custom ligands.
