# Parameterization and accessibility ranking

See the [residue-parameter guide](PARAMETERS.md) for library files, capped-model
construction and instructions for extending the chemical-state catalog.

## Chemistry and charge states

The target reaction acylates primary amines (lysine ε-amines and free N-terminal
α-amines) with succinic anhydride, converting `−NH₃⁺` into the succinyl amide
`−NH−C(=O)−CH₂−CH₂−COO⁻`. The introduced succinyl carboxylate is held
deprotonated (`−1`), shifting each modified site by `−2 e` (from `+1` to `−1`).
Side-chain amines on Lys and free N-terminal α-amines are distinct candidate
groups. N-terminal, C-terminal, histidine-tautomer, thiolate and disulfide
contexts have separate templates where needed.

The **28-state catalog** covers:

- Lysine side-chain products: internal (`LSU`, `−1`), N-terminal side-only
  (`LSN`, `0`), C-terminal side-only (`LSC`, `−2`), N-terminal α-amine only
  (`LYZ`, `0`), and doubly succinylated N-terminal Lys (`LSB`, `−2`).
- N-terminal α-amine products for the remaining 19 standard amino acids
  (including proline `PRZ`, where the secondary pyrrolidine amine forms a
  tertiary succinyl amide), plus `HID`/`HIP` (`HDZ`/`HPZ`) and `CYX`/`CYM`
  (`CXZ`/`CMZ`) variants.

Unmodified `LYN` (neutral lysine) retains its neutral side chain and remains a
chemical amine candidate. Tyr, Ser and Thr hydroxyls are not modeled (O-succinyl
tyrosine esters hydrolyze rapidly in aqueous solution; Chang 1978). State
transitions on already succinylated products require an explicit matching fitted
template. Unsupported post-translational modifications are rejected.

## Capped quantum models, RESP, and `ZC` torsion fitting

Native geometry, atom types and cap charges are read from the installed Amber
definitions. Internal residues use `ACE`/`NME` caps, N-terminal residues use
`NME`, and C-terminal residues use `ACE`. For the disulfide variant (`CXZ`), an
explicit neutral `ACE–CYX–NME` partner preserves the `S–S` bond (with a rigid
dihedral rotation around `SG–SG` in the extended conformer to prevent cap
overlap). Caps and this partner retain their standard charges during fitting.

For each template, two initial backbone conformations (`alpha` and `extended`)
are optimized with Gaussian at **HF/6-31G(d)** using a frozen backbone torsion
and frozen heteroatom–H bond lengths to preserve the selected protonation state.
Merz–Kollman electrostatic-potential samples feed two-stage, two-conformer RESP.
Equivalent atom charges are shared across conformers. Element identities in
RESP inputs are checked against explicit atomic numbers, independently of the
exported atom names.

**Atom typing and custom `ZC` torsion (`parameters/anionize_torsions.frcmod`):**
Because `ff14SB` has no bond term between native lysine `C8` and an amide
nitrogen `N`, acylated lysine `CB/CG/CD` use `CT` (matching Amber N-acyl
lysines) and `CE` uses the dedicated unused atom type **`ZC`**. `ZC` inherits
all `CT` mass, bond, angle, nonbonded, and generic torsion parameters from
Amber `parm10`/`ff14SB`, while overriding only the `CT–ZC–N–C` (`CD–CE–NZ–S1`,
`tA`) torsion fitted to relaxed `wB97XD/6-311++G(d,p)` SMD-water scans
(`V1 = 0.233 [180°]`, `V2 = 0.128 [0°]`, `V3 = 0.126 [0°] kcal/mol`), reducing
the `tA` barrier error from `11.79` to `5.67 kcal/mol` (QM `5.63 kcal/mol`;
profile RMSE `1.998 → 0.094 kcal/mol`) without touching native `PRO`, `HYP`, or
`PRZ` `CT–CT–N–C` terms. `ZC` was verified unused across all 429 Amber 25 atom
types and OpenMM force-field XMLs and is distinct from `cationize-protein`'s
`JC`, allowing both libraries to coexist in one simulation. All other succinyl
arm bonds, angles, torsions, and Lennard-Jones terms are transferred by chemical
analogy from Amber protein types (`C`, `O`, `CT`, `HC`, `C`, `O2`).

Acceptance requires normal Gaussian termination, completed optimization and ESP
generation; intact bonds/protonation and inherited stereochemistry; fixed cap
charges; equivalent conformer charge sets; the expected integer residue charge
within `3 × 10⁻⁵ e`; finite ESP relative RMS below the `0.30` screen (all 28
templates pass with median `0.024`, range `0.013–0.042`); complete `ff14SB`,
`ff19SB`, and `ff99SBildn` capped-model parameters; standalone Amber 25 `tleap`
loading with zero errors; and finite OpenMM energies/forces with exact fitted
charge retention in vacuum and GBn2.

## Progressive accessibility ranking and steric relaxation

Succinic anhydride is an uncharged electrophile, so `anionize-protein` ranks
free amines strictly by local solvent accessibility (`accessible-volume-v1`)
rather than continuum electrostatics.

Every remaining amine group is sampled on its own 1.0 Å lattice, built in local
axes attached to the group (its nitrogen, the carbon it is bonded to, and a
third atom defining the plane) and covering a 5.0 Å sphere around the nitrogen.
A lattice point carries a weight between 0 and 1 that transitions smoothly over
±0.25 Å at the sphere boundary and at the contact distance of every atom (LJ
half-Rmin plus the probe radius, default 1.4 Å). The score of a site is

```text
score = −ln [ Σ w · h³ ]   (dimensionless; h = lattice spacing in Å)
```

minus the natural logarithm of the accessible volume in Å³. The lowest score
ranks first, so the most open amine reacts before sterically hindered ones.
Because the lattice follows the group, rotating or translating the protein does
not change any score (invariance to `< 10⁻¹¹`), and small coordinate changes
move scores smoothly. Sites whose scores agree within `10⁻⁶` (symmetry copies)
are ordered deterministically by residue ordinal and group name. When no
remaining site is accessible at the chosen probe radius, the probe radius is
first reduced to zero and then atom radii to 0.25 Å, with a warning (buried-site
fallback). The ranking rule has no fitted parameters and is not calibrated
against site-resolved succinylation kinetics.

By default the whole order is planned first, on the supplied input structure,
before any minimization. At each planned step the chosen amine is replaced by
its succinylated template, a deterministic 60° steric rotamer search places the
new succinyl arm, and the next ranking incrementally updates the accessibility
of remaining amines around the modified site. The plan therefore depends only
on the input structure and settings, not on the minimizer, GPU/CPU platform, or
thread count. The chain of substitutions then applies the planned order and
minimizes after each step in OpenMM GBn2 (`ff14SB` default, `ff19SB` or
`ff99SBildn` optional, serial Amber `sander`/`pmemd` optional) with harmonic
restraints (`--restraint-atoms backbone` or `heavy`). The plan is stored in
`REFERENCE.json` and `SITE_ORDER.csv`; `internal/plan/` keeps the full ranking
of every planned step.

`--relaxed-ranking` ranks each step on the minimized structure instead. Because
multi-threaded CPU and GPU minimization can find slightly different local
minima, use `--site-order SITE_ORDER.csv` to replay a GPU series on another
machine or pass a custom plain-text (`A:199`, `A:1:terminal`) or CSV
(`chain,residue[,group]`) list to enforce an experimental modification order.

New hydrogens and missing heavy atoms are placed with a fixed random seed on the
OpenMM Reference platform. Substitution preserves the remaining protein graph,
peptide bonds, disulfides and inherited coordinates.

## Native protonation and full parameters

PROPKA checks protonation before anionization and after each substitution at
pH 7.4 (configurable via `--ph`), recognizing introduced succinyl carboxylates
(`OCO`) while holding them fixed at `−1`. Native protonation changes require
consensus at least one pH unit from the target and persistence over two chemical
steps. Compatible changes rebuild side-chain hydrogens, reassign charges and
parameters, minimize again and repeat the diagnostic. Native terminal states are
held; missing native contexts and modified-product states are reported
explicitly.

Every structure export includes all charges, masses, bonded/LJ/1-4 and CMAP
parameters in numeric JSON/XML, a full-system OFF library, ordinary Amber
`frcmod` and a type mapping. See [FORCE_FIELDS.md](FORCE_FIELDS.md) for the
profile transfer, complete rebuild and engine compatibility checks.

## Software references

- [OpenMM force fields and implicit-solvent models](https://docs.openmm.org/latest/userguide/application/02_running_sims.html).

Gaussian/RESP development is separate from the installed Python runtime.
The repository does not redistribute Gaussian or standard Amber library files.
