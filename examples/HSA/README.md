# HSA anionization example

This folder contains the **585-residue human serum albumin (HSA) series** at
five cumulative anionization (succinylation) levels (`0%`, `25%`, `50%`, `75%`,
and `100%`), generated directly with **`anionize-protein 1.0.0`** using the
default protocol (`openmm`, `accessible-volume-v1` probe radius `1.4 Å`,
`ff14SB` + `ZC` `anionize_torsions.frcmod`, `propka` at pH `7.4`,
`--restraint-atoms backbone`, planned ranking).

## Files

```text
HSA/
├── 1n5u_native_ready.pdb
├── SITE_ORDER.csv
├── run.toml
├── 0/
├── 25/
│   ├── protein.pdb
│   ├── system.parm7
│   └── system.rst7
├── 50/
├── 75/
├── 100/
├── residue_templates/
├── series_summary.csv
├── modification_sites.csv
└── PROVENANCE.json
```

Each percentage has the same three structure files. `protein.pdb` is ready for
inspection or docking. Pair `system.parm7` with `system.rst7` from the **same
folder** to load the Amber topology and coordinates. These files describe dry,
minimized structures; they contain no production trajectories.

`SITE_ORDER.csv` records the full 60-step deterministic amine accessibility
order (with N-terminal Asp1 succinylated at step 55 and the buried Lys106
ranked via the buried-site fallback at step 60). `run.toml` stores a portable
configuration matching the protocol. `residue_templates/` contains all 28
individual custom `.lib` files in Amber OFF format together with
`anionize_torsions.frcmod`. `modification_sites.csv` lists every modified
residue and identifies sites added since the preceding checkpoint.
`PROVENANCE.json` records protocol settings, verification flags, and SHA-256
checksums for all tracked files.

## Series summary

| Anionization | Modified residues | Actual fraction of 60 amines | Atoms | Protein charge, e | Disulfides |
|---|---:|---:|---:|---:|---:|
| 0% | 0 | 0.00% | 9,228 | −14 | 17 |
| 25% | 15 | 25.00% | 9,363 | −44 | 17 |
| 50% | 30 | 50.00% | 9,498 | −74 | 17 |
| 75% | 45 | 75.00% | 9,633 | −104 | 17 |
| 100% | 60 | 100.00% | 9,768 | −134 | 17 |

Charges are rounded sums of topology partial charges (`ff14SB`, pH `7.4` PROPKA
protonation; all native histidine states remained stable across the series as
negative charge increased). Atom identity/order between `protein.pdb` and
`system.parm7`, coordinate agreement (`≤ 0.0005 Å` PDB rounding), cumulative
modification sets, and all 17 `CYX` disulfides were verified at all five levels.
Modified-residue charges agree with the distributed OFF libraries within Amber
topology printing precision.

## Residue names

| Name | Original group | Context | Count at 100% |
|---|---|---|---:|
| `LSU` | Lys side-chain ε-amine | Internal residue | 59 |
| `ASZ` | N-terminal α-amine | N-terminal Asp1 in this HSA model | 1 |

The native Asp1 side-chain carboxylate is retained in `ASZ` (total formal charge
`−2 e`), and internal `LSU` carries a `−1 e` succinyl carboxylate with the
custom `ZC` atom type on `CE`. The full package library (`parameters/`) includes
templates for all 28 lysine and N-terminal residue identities.

## Reproduce or start a new calculation

With the environment activated and from the repository root:

```sh
# Reproduce the default 1.0.0 HSA series cleanly into a new folder:
anionize-protein run --pdb examples/HSA/1n5u_native_ready.pdb \
  --output hsa_new_series --formats amber

# Or launch from the portable configuration file (from examples/HSA/):
anionize-protein run --config run.toml
```

This creates a separate series using `anionize-protein 1.0.0` without
modifying the bundled example files or launching MD.
