# Residue parameters

The library describes amine succinylation with succinic anhydride. The product
converts `−NH₃⁺` into `−NH−C(=O)−CH₂−CH₂−COO⁻`, with the introduced succinyl
carboxylate fixed at `−1`. The complete residue charge also includes its other
ionizable groups and terminal charges. Separate templates describe internal,
N-terminal and C-terminal contexts.

## What is included

The [manifest](../parameters/manifest.json) lists **28 validated chemical
states**:

- **Lysine side-chain and double-modification states (5):** internal (`LSU`,
  `−1`), N-terminal side-only (`LSN`, `0`), C-terminal side-only (`LSC`, `−2`),
  N-terminal α-amine only (`LYZ`, `0`), and doubly succinylated N-terminal Lys
  (`LSB`, `−2`).
- **N-terminal α-amine states for the other 19 amino acids + ionization/disulfide
  variants (23):** `ALZ`, `ARZ`, `ANZ`, `ASZ`, `CYZ`, `GNZ`, `GLZ`, `GYZ`,
  `HEZ`, `ILZ`, `LEZ`, `MTZ`, `PHZ`, `PRZ`, `SEZ`, `THZ`, `TRZ`, `TYZ`, `VAZ`,
  plus `HDZ` (`HID`), `HPZ` (`HIP`), `CXZ` (`CYX` disulfide), and `CMZ` (`CYM`
  thiolate).

All 28 entries were fitted with the capped-model procedure below. The
[numerical validation table](../parameters/validation_summary.csv) gives the
charge, atom count, ESP relative RMS, and validation status of every entry
(median ESP RRMS `0.024`, range `0.013–0.042`).

## How the templates were built

### 1. Build a capped amino-acid model

Native atoms, geometry and atom types come from the installed Amber residue
definitions. The target primary amine (or secondary proline N-terminal amine) is
converted into the succinyl amide product. The cap arrangement preserves the
chemical context of the residue:

| Residue context | Quantum model |
|---|---|
| Internal residue (`LSU`) | `ACE`–modified residue–`NME` |
| N-terminal residue (`LSN`, `LYZ`, `LSB`, `ALZ`…`CMZ`) | Modified residue–`NME` |
| C-terminal residue (`LSC`) | `ACE`–modified residue |
| Disulfide-linked N-terminal cysteine (`CXZ`) | Modified residue–`NME` bonded to an explicit neutral `ACE–CYX–NME` partner |

`ACE` and `NME` represent the neighboring peptide groups. Their standard charges
remain fixed during fitting. The disulfide partner also retains its native
charges. The fitted product therefore joins a protein with the intended
terminal state, peptide connections and disulfide chemistry.

### 2. Optimize geometry and calculate the electrostatic potential

Two starting backbone conformations (`alpha` and `extended`) are optimized with
[Gaussian](https://gaussian.com/) at **HF/6-31G(d)**. A backbone torsion and
heteroatom–hydrogen bond lengths are held fixed to retain the chosen
conformation and protonation state. Merz–Kollman electrostatic-potential
samples (`Pop=MK`) are calculated for the resulting geometries.

### 3. Fit the partial charges with RESP

The two conformers enter a joint, two-stage **RESP** fit using AmberTools.
Corresponding atoms share their charges between conformers; chemically
equivalent atoms are constrained together. Cap and disulfide-partner charges
remain fixed. Every modified residue recovers its specified integer net charge
within `3 × 10⁻⁶ e`.

The RESP charges describe the modified residue. During anionization, PROPKA
selects among supported native protonation states; it does not refit these
partial charges or titrate the introduced succinyl carboxylate.

### 4. Assign protein force-field terms and custom `ZC` torsion

The succinyl amide uses Amber `N/H/C/O` types, the succinyl methylene carbons
use `CT`/`HC`, and the terminal carboxylate uses `C`/`O2`. For succinylated
lysine side chains (`LSU`, `LSN`, `LSC`, `LSB`), `ff14SB` lacks a `C8–N` bond
term, so `CB/CG/CD` use `CT` (matching Amber N-acyl lysines) and `CE` uses the
dedicated custom atom type **`ZC`** defined in
[`parameters/anionize_torsions.frcmod`](../parameters/anionize_torsions.frcmod).

`ZC` inherits all `CT` mass, bond, angle, nonbonded, and generic torsion
parameters from Amber `parm10`/`ff14SB`, while assigning a QM-fitted
`CT–ZC–N–C` (`CD–CE–NZ–S1`, `tA`) torsion (`wB97XD/6-311++G(d,p)` SMD water
scan; barrier `5.67` vs QM `5.63 kcal/mol`, profile RMSE `0.094 kcal/mol` vs
`1.998 kcal/mol` for unpatched `CT`). Because `ZC` is unused across Amber 25
and OpenMM (and distinct from `cationize-protein`'s `JC`), native `PRO`/`HYP`
and N-succinylated proline (`PRZ`, whose ring `CD` stays `CT`) are untouched.

The default profile is `ff14SB`. The `ff19SB` and `ff99SBildn` profiles retain
the same custom RESP charges and `ZC` torsion parameters while using their
corresponding native parent-residue contexts (`ff19SB` also retains backbone
CMAP terms). See [Force fields](FORCE_FIELDS.md).

### 5. Check the exported residue

Acceptance checks cover Gaussian optimization and ESP completion, bond
connectivity, stereochemistry, protonation, cap charges, equivalent atoms,
integer residue charge, and ESP residuals. Every template is verified across
all three force fields (`84/84` template × FF pairs in vacuum and GBn2) and in
standalone Amber 25 `tleap` (`Errors = 0`). Export checks compare the atom
graph, charges and physical parameters after format conversion. Detailed
criteria and completed calculations are in [Methods](METHODS.md) and
[Validation](VALIDATION.md).

## Where to find the parameters

| Location | Contents |
|---|---|
| `parameters/NAME.lib` | One Amber OFF residue template with atom names, types, charges and connectivity |
| `parameters/NAME.json` | Atom mapping and fitted model data |
| `parameters/anionize_torsions.frcmod` | Dedicated `ZC` atom type and QM-fitted `CT–ZC–N–C` torsion for succinylated lysine `CE` |
| `parameters/manifest.json` | Parent residue, terminal context, modified groups, charge, status and file hashes |
| `parameters/validation_summary.csv` | Numerical charge and ESP fit checks for all 28 states |
| `parameters/anionized_residues.xml` | The `ff14SB` OpenMM residue and `ZC` torsion extension |
| `OUTPUT/residue_templates/` | Verified copies of the library (including `anionize_torsions.frcmod`) used for an anionization run |
| `OUTPUT/PERCENT/exports/` | Complete parameters for that generated protein: OFF/frcmod, XML/JSON and selected engine files |

The single-residue OFF files use the original Amber atom-type names (`ZC`
requires loading `anionize_torsions.frcmod` alongside `leaprc.protein.ff14SB`).
The complete protein export has its own type mapping and printed numerical
parameters. For a ligand complex, follow the [assembly tutorial](COMPLEXES.md).

## Extend or refit the library

Work in a separate development directory and retain the accepted library.
Gaussian and AmberTools (`resp`, `respgen`, `espgen`, `antechamber` and `tleap`)
are needed for this development procedure. RDKit prepares the capped models.
These tools are separate from the dependencies used to run anionization with
the bundled templates.

With the project environment activated, install the Python parameter-development
extra from the repository directory:

```sh
python -m pip install '.[parameterization]'
```

This installs RDKit. Install Gaussian and AmberTools separately, set `AMBERHOME`
to the Amber installation and make their executables available on `PATH`.

For an existing catalog state, the development sequence is:

1. Prepare its capped models and atom mapping with
   [`models.prepare`](../src/anionize_protein/models.py), using the installed
   Amber definitions. Create a development manifest containing the selected
   chemical states. This supplies `work/models/NAME/alpha/`,
   `work/models/NAME/extended/` and `atom_mapping.json`.
2. Run the prepared fits sequentially. For example, for internal succinylated
   lysine:

   ```sh
   anionize-protein parameterize --project parameter-development --names LSU
   ```

   The project must already contain its model inputs and manifest. This command
   runs the Gaussian calculations, RESP fitting and exported-template checks.
   The current worker discovers Gaussian as `g16` on `PATH`; it does not submit
   Slurm jobs.
3. Review the geometries, ESP residuals and charge/energy checks. Retain the
   Gaussian inputs/logs, fitted charges, atom mapping and acceptance records.
4. Add the accepted entry to a **copy of the complete library**, updating its
   manifest, hashes, XML and validation tables together. Check it in a short
   peptide and verify the requested engine exports before using it in a protein.
5. Select the complete custom library when running anionization:

   ```sh
   anionize-protein run --pdb prepared/protein.pdb --output custom-series --parameters custom-parameters
   ```

Adding a chemical product beyond the present catalog also requires extending
the [chemical-state catalog](../src/anionize_protein/catalog.py),
[capped-model builder](../src/anionize_protein/models.py), atom typing and
the corresponding structure/protonation transitions. A new three-letter name
alone does not define those operations. Terminal states and disulfide contexts
need their own mapped templates. New force-field families would require an
independent parameterization and validation procedure.
