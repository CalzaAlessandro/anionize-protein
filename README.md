<h1 align="center">anionize-protein</h1>

Build progressively anionized proteins by succinylating lysine and N-terminal amines,
and export validated structures and force-field topologies for Amber, OpenMM, and GROMACS.
Companion of [`cationize-protein`](https://github.com/CalzaAlessandro/cationize-protein).

<p align="center">
  <a href="https://github.com/CalzaAlessandro/anionize-protein/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/anionize-protein/tests.yml?branch=main&amp;style=flat&amp;label=Tests" alt="Software tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%E2%80%933.14-58616B?style=flat" alt="Python: 3.11 to 3.14"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.webp">
  <img src="docs/images/banner.webp" width="100%" alt="Illustration of progressive protein anionization showing surface charge sites shifting from positive (+) to negative (−)">
</picture>

> **Status: code complete and tested; residue parameter library in final QM/RESP validation.**
> The chemical states, amine detection, incremental accessibility ranking, residue
> assembly, PROPKA audit, force-field transfer (`ff14SB`, `ff19SB`, `ff99SBildn`), and
> Amber/OpenMM/GROMACS exports are implemented and tested against a synthetic fixture
> library. Fitted RESP `.lib` templates will be added in the next commit once cluster
> validation finishes. See [Porting status](#porting-status).

## Contents

- [What it does](#what-it-does)
- [How sites are chosen](#how-sites-are-chosen)
- [Porting status](#porting-status)
- [Contributing](#contributing)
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
`100` by default), with the same workflow as `cationize-protein`:

1. **Rank** the remaining free amines by accessibility and pick the most open one.
2. **Acylate** it with a fitted RESP residue template and run a deterministic
   60° side-chain rotamer search to relieve steric clashes.
3. **Minimize** in OpenMM GBn2 implicit solvent with positional restraints.
4. **Audit protonation** of native titratable groups with PROPKA at your target pH.

Supported chemical states: 28 (Lys internal, N-terminal and C-terminal; the
amino-terminal amine of the other residues, including proline, histidine
tautomers and cysteine variants). Tyr, Ser and Thr hydroxyls are not modeled.
In succinylated bovine serum albumin the tyrosine O-succinyl groups were lost
again after the reaction
([Chang 1978](https://pubmed.ncbi.nlm.nih.gov/631988/)).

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

## Porting status

Ported from `cationize-protein` v1.0.0 (copied, not yet merged back into one tool):

| Part | Status |
|---|---|
| Chemical states (28), charges, names | done, tested |
| Amine detection from the topology | done, tested |
| Site ranking, custom `--site-order` lists (text/CSV), and `SITE_ORDER.csv` replay | done, tested |
| `run` options (solver flags removed from `run`) | done, tested |
| Residue assembly, force-field transfer, native-state rebuilding | done, tested with a synthetic library |
| PROPKA audit (introduced carboxylates recognized as `OCO`, fixed -1 control) | done, tested with real PROPKA |
| Capped-model builder for all 28 states (`models.prepare`) | done, checked against Amber libraries |
| Residue parameter library (RESP, Amber `ff14SB` coherent) | in final QM/RESP + multi-FF validation; will be committed next |
| Unused electrostatic solver modules (APBS, PBSA, Coulomb) and legacy migration scripts | removed (not used by accessibility-based ranking) |
| HSA example series (0/25/50/75/100%), mirroring `cationize-protein` | planned once the parameter library is committed |
| Documentation (`docs/`), citation metadata | to be finalized with the parameter release |

The software tests use a **synthetic** residue library (`tests/fixtures/synthetic_library`):
placeholder charges, never to be used for simulations. The suite passes (281 tests, 5 of
them require AmberTools and RDKit). Do not use the package for production runs until the
validated RESP library is bundled.

Known modelling choice to validate with the parameter library: ff14SB has no bond term
between the lysine side-chain type `C8` and an amide nitrogen, so an acylated lysine
chain uses `CT` types (as N-acyl lysines do in Amber). Its side-chain torsions are
therefore the generic `CT` ones, not the ff14SB-refitted lysine ones.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and checks.

## License

Apache License, Version 2.0 ([LICENSE](LICENSE)). Third-party software and
reference force fields retain their original terms and attribution.
