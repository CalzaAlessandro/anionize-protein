<h1 align="center">anionize-protein</h1>

Build progressively anionized proteins by succinylating lysine and N-terminal amines,
and export validated structures and force-field topologies for Amber, OpenMM, and GROMACS.
Companion of [`cationize-protein`](https://github.com/CalzaAlessandro/cationize-protein).

<p align="center">
  <a href="https://github.com/CalzaAlessandro/anionize-protein/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/anionize-protein/tests.yml?branch=main&amp;style=flat&amp;label=Tests" alt="Software tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%E2%80%933.14-58616B?style=flat" alt="Python: 3.11 to 3.14"></a>
  <a href="https://github.com/CalzaAlessandro/anionize-protein/releases/tag/v1.0.0"><img src="https://img.shields.io/badge/Release-v1.0.0-2E7D32?style=flat" alt="Release: v1.0.0"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.webp">
  <img src="docs/images/banner.webp" width="100%" alt="Illustration of progressive protein anionization showing surface charge sites shifting from positive (+) to negative (−)">
</picture>

## Contents

- [What it does](#what-it-does)
- [Install](#install)
- [Core `anionize-protein run` flags](#core-anionize-protein-run-flags)
- [How sites are chosen](#how-sites-are-chosen)
- [Custom experimental site order (`--site-order`)](#custom-experimental-site-order---site-order)
- [Parameter library and validation](#parameter-library-and-validation)
- [Examples and documentation](#examples-and-documentation)
- [Citation](#citation)
- [Contributing](#contributing)
- [Acknowledgements](#acknowledgements)
- [License](#license)

## What it does

Chemical succinylation with succinic anhydride turns primary amines (the lysine
side chain and the free amino terminus of each chain) into succinyl amides:

```
-NH3+   ->   -NH-C(=O)-CH2-CH2-COO-
```

Each modified site shifts formal charge from `+1` to `-1` (a change of `-2`).
Starting from a native structure, `anionize-protein` modifies one site at a time
until it reaches the cumulative levels you request (`0`, `25`, `50`, `75`, and
`100` by default), mirroring the workflow of `cationize-protein`:

1. **Rank** the remaining free amines by accessibility and pick the most open one.
2. **Acylate** it with a fitted RESP residue template and run a deterministic
   60° side-chain rotamer search to relieve steric clashes.
3. **Minimize** in OpenMM GBn2 implicit solvent with positional restraints
   (`backbone` for MD or `heavy` to anchor native crystal heavy atoms for docking).
4. **Audit protonation** of native titratable groups with PROPKA at your target pH.

Supported chemical states: 28 (Lys internal, N-terminal and C-terminal; the
amino-terminal amine of the other residues, including proline, histidine
tautomers and cysteine variants). Tyr, Ser and Thr hydroxyls are not modeled.
In succinylated bovine serum albumin the tyrosine O-succinyl groups were lost
again after the reaction
([Chang 1978](https://pubmed.ncbi.nlm.nih.gov/631988/)).

## Install

Supports Python 3.11–3.14 (3.12 recommended) on macOS and Linux.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/anionize-protein.git

# Linux with an NVIDIA GPU:
pip install "anionize-protein[cuda] @ git+https://github.com/CalzaAlessandro/anionize-protein.git"
anionize-protein doctor
```

Conda/Mamba environment files (`environment.yml` and `environment-full.yml`) are also
included at the repository root.

## Core `anionize-protein run` flags

| Flag | What it does | Options |
|---|---|---|
| `--pdb` | Input native protein PDB (complete heavy atoms) | Path to `.pdb` (required unless `--topology`) |
| `--topology` / `--coordinates` | Start from an existing protein-only topology + coordinates | `.parm7`/`.prmtop`, `.top`, `.psf`, `.xml` + matching coordinates |
| `--output` | New run folder or verified run folder to resume | Output directory path (required unless set in `--config`) |
| `--percentages` | Cumulative modification levels to export (`0%` always saved) | Space-separated integers `0`–`100` (`25 50 75 100` default) |
| `--formats` | Force-field export formats (`protein.pdb` + OpenMM XML/JSON always kept) | `amber` (default), `openmm`, `gromacs` |
| `--parameters` | Residue library directory for modified states | Bundled library (default) or path to custom OFF parameter directory |
| `--force-field` | Protein force field used for parameters and exports | `ff14SB` (default), `ff19SB` (with CMAP), `ff99SBildn` |
| `--protonation` | Native titratable group protonation handling at each step | `propka` (default), `fixed` |
| `--ph` | Target pH for PROPKA checks (introduced succinyl carboxylates stay `-1`) | Float `0.0`–`14.0` (`7.4` default) |
| `--engine` | Energy minimization engine | `openmm` (default), `amber`, `sander`, `pmemd` |
| `--restraint-atoms` | Native atoms restrained during minimization | `backbone` (default), `heavy` (anchors crystal heavy atoms for docking) |
| `--platform` / `--threads` | OpenMM hardware platform and CPU thread count | `auto` (default, `CUDA` → `OpenCL` → `CPU`) / `auto` or positive integer |
| `--relaxed-ranking` | Re-rank remaining amines on the minimized structure at every step | `--no-relaxed-ranking` (default, planned), `--relaxed-ranking` |
| `--site-order` | Follow a custom modification order instead of ranking | Plain-text list (`A:199`, `A:1:terminal`), `chain,residue[,group]` CSV, or saved `SITE_ORDER.csv` |
| `--config` / `--init-config` | Load or generate a portable TOML configuration file | Path to `.toml` file |

## How sites are chosen

**Rule.** At every step the free amine with the **largest accessible volume** is
modified first. For each amine the code builds a lattice fixed to the group (the
nitrogen, the carbon it is bonded to, and one further atom that fixes the plane),
within 5 Å of the nitrogen. A lattice point counts when a probe of radius 1.4 Å
placed on it does not overlap any atom; counts vary smoothly across the sphere
edge and across each atom's contact distance. The score is minus the natural
logarithm of the accessible volume in Å³ (lowest score first). Ties between
symmetry copies are resolved by residue number and group name. Because the
lattice is attached to the group, the order does not depend on how the molecule
is rotated or translated. Accessibility is measured again after every step, since
each added succinyl group can cover its neighbours.

**Why accessibility, and why no electrostatic term.** Succinic anhydride is
neutral, so a charged-probe potential, as used for the amine-bearing, positively
charged reagent in `cationize-protein`, has no physical basis here. The
literature on acylation of lysines by anhydrides and activated esters points to
solvent accessibility as the main determinant, modulated by the local
microenvironment and the amine pKa:

- Lysine acylation by NHS esters broadly tracks nucleophile accessibility, with
  weak dependence on context
  ([Galindo et al., J. Am. Chem. Soc. 2026](https://doi.org/10.1021/jacs.6c01030)).
- Acetic anhydride modifies the most exposed lysines and the amino terminus of
  the prion protein, and is used as a surface probe
  ([Gong et al., Biochemistry 2011](https://doi.org/10.1021/bi102073j)).
- In non-enzymatic acetylation of a bacterial enzyme, site reactivity depends on
  surface accessibility, three-dimensional microenvironment and lysine pKa
  ([Wang et al., Sci. Rep. 2017](https://doi.org/10.1038/s41598-017-13897-w)).
- A lower amine pKa raises the deprotonated fraction but lowers nucleophilicity,
  so reactivity differences between lysines toward an NHS ester are modest
  ([Boll et al., ChemBioChem 2022](https://doi.org/10.1002/cbic.202200258)).
  In designed helical bundles a lysine with a depressed pKa (about 9.3) in a
  hydrophobic position reacts preferentially
  ([Andersson et al., Chem. Eur. J. 2002](https://pubmed.ncbi.nlm.nih.gov/12203296/)).
  The pKa effect therefore depends on context and is not used as a separate term.
- Microenvironment can change reactivity strongly. Under acetic anhydride, one
  calmodulin lysine changes reactivity about 25-fold between two states
  ([Giedroc et al., J. Biol. Chem. 1985](https://pubmed.ncbi.nlm.nih.gov/2932437/)),
  and a histidine about 4 Å away accelerates acetylation of an ubiquitin lysine
  through a transient acetyl-histidine
  ([Macdonald et al., J. Biol. Chem. 2000](https://pubmed.ncbi.nlm.nih.gov/10906321/)).
  The classic method to measure individual amine reactivities, competitive
  labelling with radioactive acetic anhydride, defines reactivity by
  nucleophilicity, pKa and microenvironment
  ([Kaplan et al., Biochem. J. 1971](https://pubmed.ncbi.nlm.nih.gov/5158490/)).

**Chemistry of the modification.** Succinylation of serum albumins converts the
lysine ε-amines to carboxylates, with the degree of modification set by the molar
excess of anhydride
([Chang et al., Int. J. Pept. Protein Res. 1978](https://pubmed.ncbi.nlm.nih.gov/631988/);
[Tayyab et al., Int. J. Biol. Macromol. 1999](https://pubmed.ncbi.nlm.nih.gov/10517526/);
[Ong et al., J. Biochem. 2009](https://doi.org/10.1093/jb/mvp136)).

**Limits to know.** The ranking is a model of accessibility, **not calibrated**
against site-resolved experimental data: no site-resolved succinylation data were
found in a targeted literature search, and the references above report
trends, not a predictive scheme. Real reactions are partly stochastic and depend
on pH, buffer and reagent excess. Use `--relaxed-ranking` to re-rank on minimized
structures and `--site-order` to replay or impose any order, including one taken
from experiment. The references were checked at the level of their abstracts.

### Custom experimental site order (`--site-order`)

To supply your own modification order (for example, from proteomics / MS mapping),
pass `--site-order PATH` (or `selection.site_order` in `run.toml`). Three formats
are accepted:

- **Plain-text list** (one site per line; blank lines and `#` comments ignored):
  ```text
  # Experimental reactivity order (PDB chain:residue[:side|terminal])
  A:199
  A:LYS525
  A:1:terminal
  ```
  Single-chain proteins can omit the chain (`LYS199`, `525`, `1:terminal`). For an
  N-terminal `LYS` with both side-chain and N-terminal amines unmodified, append
  `:side` or `:terminal` to disambiguate.
- **Custom CSV** with a `residue` column and optional `step`, `chain`,
  `residue_name`, and `group` (`side` or `terminal`) columns:
  ```csv
  chain,residue,group
  A,199,side
  A,525,side
  A,1,terminal
  ```
- **Saved `SITE_ORDER.csv`** from a previous run (`step,candidate_id,...`) for exact
  replay.

All entries are validated against the structure before minimization starts. If the
file lists fewer sites than the highest requested percentage, the listed sites run
first and remaining steps follow the accessibility ranking.

## Parameter library and validation

Aligned with `cationize-protein` v1.2.0 and ready for production runs out of the box:

| Component | Status |
|---|---|
| Chemical states (28), charges, names | Bundled and validated (`parameters/*.lib`) |
| Amber-coherent RESP charges (`HF/6-31G(d) Pop=MK`, α + extended) | 28/28 validated (median ESP RRMS `0.024`, range `0.013–0.042`) |
| Dedicated succinyl-lysine `CE` atom type `ZC` (`parameters/anionize_torsions.frcmod`) | Verified unused across Amber 25 & OpenMM; `tA` barrier `5.67` vs QM `5.63 kcal/mol` (RMSE `0.094 kcal/mol`); native `PRO`/`HYP`/`PRZ` untouched |
| Force-field transfer (`ff14SB`, `ff19SB` with CMAP, `ff99SBildn`) & Amber 25 `tleap` | 84/84 template × FF pairs verified (vac + GBn2), Amber/OpenMM/GROMACS exports tested |
| Site ranking, custom `--site-order` lists (text/CSV), and `SITE_ORDER.csv` replay | Tested (`285` tests passing; 5 require local AmberTools/RDKit) |
| PROPKA audit (introduced carboxylates recognized as `OCO`, fixed `-1` control) | Tested with real PROPKA |

*Note on lysine side-chain types:* `ff14SB` has no bond term between the lysine side-chain type
`C8` and an amide nitrogen, so acylated lysine `CB/CG/CD` use `CT` (as in Amber N-acyl lysines)
and `CE` uses the dedicated `ZC` type (`parameters/anionize_torsions.frcmod`) so the `CD–CE–NZ–S1`
(`tA`) torsion matches the `wB97XD/6-311++G(d,p)` SMD water profile without altering native
`PRO`/`HYP` `CT–CT–N–C` parameters. Because `ZC` is distinct from `cationize-protein`'s `JC`,
both modified-residue libraries can even coexist in the same simulation.

## Examples and documentation

- **585-residue HSA example (`0%–100%`, 60 amine sites, 17 disulfides):**
  [examples/HSA/README.md](examples/HSA/README.md) (`protein.pdb`, Amber `parm7`/`rst7`, `SITE_ORDER.csv`, `run.toml`, `PROVENANCE.json`).
- **3-residue quickstart peptide (`Lys–Gly–Lys`):**
  [docs/QUICKSTART.md](docs/QUICKSTART.md) and [examples/quickstart/README.md](examples/quickstart/README.md).
- **Guides:** [Installation](docs/INSTALL.md) · [Command reference](docs/REFERENCE.md) ·
  [PDB preparation](docs/PDB_PREPARATION.md) · [Fetch PDB/UniProt](docs/FETCH.md) ·
  [Optional modeling](docs/MODELING.md) · [Optional software](docs/OPTIONAL_SOFTWARE.md) ·
  [Outputs & reuse](docs/OUTPUTS.md) · [Ligand complexes](docs/COMPLEXES.md) ·
  [Methods](docs/METHODS.md) · [Residue parameters](docs/PARAMETERS.md) ·
  [Force fields](docs/FORCE_FIELDS.md) · [Validation](docs/VALIDATION.md).

## Citation

Citation metadata: [CITATION.cff](CITATION.cff). See [CHANGELOG.md](CHANGELOG.md) for release notes.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and checks. Report issues through
[GitHub Issues](https://github.com/CalzaAlessandro/anionize-protein/issues).

## Acknowledgements

This work was developed within the **NanoBio Interface Lab** at the Department
of Chemistry "Giacomo Ciamician," Alma Mater Studiorum – University of Bologna,
and the Preclinical & Translational Research in Oncology lab (PRO), IRCCS
Azienda Ospedaliero–Universitaria di Bologna.

## License

Apache License, Version 2.0 ([LICENSE](LICENSE)). Third-party software and
reference force fields retain their original terms and attribution.
