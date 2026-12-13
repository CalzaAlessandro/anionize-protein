# Installation

Use Python 3.12 if available. The package supports Python 3.11 to 3.14 on macOS
and Linux. Python 3.15 waits for a stable OpenMM build. ParmEd is
distributed as source, so a system without a C++ compiler needs one installed.
The README uses a plain `venv` with `pip install`; the bootstrap script and
Conda below are alternatives.

## Python install from GitHub or local checkout (`pip` / `uv`)

Install directly from GitHub into Python 3.11–3.14 (3.12 recommended):

```sh
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/anionize-protein.git

# Linux with NVIDIA CUDA 12 (plain PyPI openmm ships CPU and Reference only):
pip install "anionize-protein[cuda] @ git+https://github.com/CalzaAlessandro/anionize-protein.git"
anionize-protein doctor
```

Or using `install.py` from a cloned checkout:

```sh
python3 install.py
source .venv/bin/activate
anionize-protein doctor
```

The installer creates `.venv` and installs this package, its 28-state RESP
residue library (`parameters/*.lib`, `anionized_residues.xml`, and
`anionize_torsions.frcmod`), NumPy, SciPy, ParmEd, OpenMM, PROPKA and PDBFixer.
It does not change the system Python or shell startup files. On shared HPC
clusters where modules set `PYTHONPATH`, run `unset PYTHONPATH` before using
the environment.

## Conda / Mamba (zero compiler, ready to use)

Both Conda environment files install prebuilt binary dependencies from
`conda-forge` (eliminating any C++ compiler requirement for ParmEd/OpenMM) plus
`anionize-protein` from GitHub:

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, accessibility ranking, 28 templates)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/anionize-protein/main/environment.yml
conda activate anionize-protein
anionize-protein doctor

# Complete bundle (+ AmberTools sander/tleap and RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/anionize-protein/main/environment-full.yml
conda activate anionize-protein-full
anionize-protein doctor
```

When developing inside a local clone, install editable on top of the active
Conda environment with `pip install --no-deps -e .`.

Both installation methods include the complete default calculation: OpenMM
GBn2 minimization (`--platform auto`, `--threads auto`), solvent-accessibility
site ranking (`accessible-volume-v1`), and `ff14SB` parameters with the
dedicated `ZC` succinyl-lysine torsion parameters. Because succinic anhydride
is neutral, no external electrostatic solver (APBS or PBSA) is required.

## External programs

Python installation completes even if the following programs are absent:

| Program | Needed for | Search locations |
|---|---|---|
| Amber `sander` or `pmemd` | Optional serial Amber minimization | `AMBERHOME/bin`, then `PATH` |
| GROMACS `gmx` or `gmx_mpi` | Running exported GROMACS calculations | `PATH` |
| MODELLER | Optional native comparative model from PDB + FASTA | `ANIONIZE_MODELLER_PYTHON`, otherwise active Python and Python interpreters on `PATH` |
| ESMFold2 | Optional native prediction from FASTA | `ANIONIZE_ESMFOLD_PYTHON`, otherwise active Python and Python interpreters on `PATH` |

OpenMM minimization and all three export formats work without Amber or
GROMACS executables. Gaussian and Amber parameter-development tools are only
needed to develop or refit custom templates. They are not required to use the
bundled library.

Follow the [optional software installation tutorial](OPTIONAL_SOFTWARE.md)
for AmberTools/Amber, GROMACS, MODELLER and ESMFold2. It provides Conda
and non-Conda choices, separate modeling environments, hardware choices for
PyTorch and checks for each installation.

After installation, run `anionize-protein doctor` again. Detection is repeated,
so reinstalling this package is unnecessary. `doctor` checks installed code;
it does not validate a MODELLER licence, download ESMFold2 weights or prove GPU
execution. See [optional modeling](MODELING.md) for modeling commands, outputs
and the limits of the short-fragment functional validation.

A requested engine must be available before that calculation starts. The
program never substitutes a different minimization engine automatically.

## Default execution settings

`anionize-protein run` launches directly without interactive terminal prompts
using OpenMM (`--platform auto`, `--threads auto`), accessibility ranking
(`accessible-volume-v1`, probe radius 1.4 Å), `--force-field ff14SB`,
`--protonation propka` at pH 7.4, and `--restraint-atoms backbone`:

```sh
anionize-protein run --pdb prepared/protein.pdb --output series
```

A resumed run uses its recorded scientific choices in `RUN.json`.

## Check an installation without changing it

```sh
python3 install.py --check
anionize-protein doctor
```

`install.py --check` does not install packages. `doctor` reports Python
packages and external executables. The installer returns success when the
Python runtime is complete. Optional JSON output is available with `--json`.

The installation environment is in `.venv`. Inputs and calculation outputs are
stored outside this directory. Preserve unrelated files when removing an
installation.
