# Quickstart

Succinylate the three primary amine groups of the bundled Lys–Gly–Lys reference
peptide (two lysine side chains and the free amino terminus). From the
repository root, create a Python 3.12 environment and install the package:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

The script checks [`reference_peptide.pdb`](../examples/pdb_checks/reference_peptide.pdb),
runs progressive succinylation with the bundled 28-state RESP residue library
and checks the exported files. It uses OpenMM GBn2 minimization and
accessibility ranking (`accessible-volume-v1`). Separate Amber and GROMACS
installations are unnecessary for this example.

To run the two commands directly:

```bash
anionize-protein check examples/pdb_checks/reference_peptide.pdb
anionize-protein run --pdb examples/pdb_checks/reference_peptide.pdb --output work/peptide_anionized --engine openmm --force-field ff14SB --formats amber openmm gromacs
```

Expected results:

| Checkpoint | Succinylated amines | Atoms | Formal charge |
|---|---:|---:|---:|
| `0/` | 0 | 54 | +2 e |
| `25/` | 1 | 63 | 0 e |
| `50/` | 2 | 72 | −2 e |
| `75/` | 2 | 72 | −2 e |
| `100/` | 3 | 81 | −4 e |

Three groups cannot represent every percentage exactly. The 50% and 75%
checkpoints therefore contain the same chemical state.

Each checkpoint contains `protein.pdb`. The final `100/exports/` directory
contains `system.xml` (OpenMM), `system.parm7` and `system.rst7` (Amber),
and `system.top`, `system.gro`, `protein.itp` and `forcefield.itp` (GROMACS).
`RUN.json` records the settings and modification history.

This peptide checks the software workflow. It does not validate protein
structures, succinylation kinetics or force-field transferability. See the
[validation notes](VALIDATION.md) before running a scientific study.
