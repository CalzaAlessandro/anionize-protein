# Changelog

## 1.0.0 - 2026-12-13

First production release of `anionize-protein` with the complete validated 28-state RESP
residue parameter library and dedicated succinyl-lysine torsion parameters.

### Added

- **Complete 28-state Amber-coherent RESP parameter library** (`parameters/*.lib`,
  `manifest.json`, `anionized_residues.xml`): fitted at `HF/6-31G(d) Pop=MK` across α-helical
  and extended capped conformations (median ESP RRMS `0.024`, range `0.013–0.042`), validated
  across `ff14SB`, `ff19SB` (with CMAP), and `ff99SBildn` in OpenMM and standalone Amber 25 `tleap`.
- **Dedicated custom alkyl-amide carbon type `ZC` (`parameters/anionize_torsions.frcmod`)**
  on `CE` of side-chain succinylated lysines (`LSU`, `LSN`, `LSC`, `LSB`). Verified unused across
  all 429 Amber 25 atom types and OpenMM XML force fields (and distinct from `cationize-protein`'s
  `JC` so both libraries can coexist in one simulation). Clones Amber `CT` mass, LJ, bond, angle,
  and non-overridden torsion parameters while replacing only the spurious legacy proline/backbone
  `CT–CT–N–C` barrier on `CT–ZC–N–C` (`tA`) with a relaxed-scan fit to `wB97XD/6-311++G(d,p)` SMD
  water (`V1 = 0.233 [180°]`, `V2 = 0.128 [0°]`, `V3 = 0.126 [0°]` kcal/mol; relaxed GBn2 barrier
  `11.79 → 5.67` vs QM `5.63 kcal/mol`, RMSE `1.998 → 0.094 kcal/mol`). Native `PRO`/`HYP` and
  N-terminal `PRZ` ring `CT–CT–N–C` parameters remain completely untouched.

### Fixed

- `qm.py`: accept Gaussian 16's `Optimization completed on the basis of negligible forces.` message.

## 0.1.0 - 2026-12-13 (pre-release)

Initial code release of `anionize-protein`, mirroring the architecture of
[`cationize-protein`](https://github.com/CalzaAlessandro/cationize-protein) v1.1.0.

### Added

- 28 succinylated amine residue states (internal, N-terminal, and C-terminal Lys;
  N-terminal amines of all standard proteinogenic residues including Pro, His
  tautomers, and Cys/Cyx).
- Orientation-independent accessible-volume ranking with incremental updates
  (`accessible-volume-v1`), steric rotamer search, OpenMM GBn2 restrained
  minimization (`backbone` and `heavy` modes), and PROPKA protonation auditing.
- Custom experimental site order files (`--site-order` / `selection.site_order`)
  accepting plain-text lists (`A:199`, `A:LYS525`, `A:1:terminal`), custom CSV
  (`chain,residue[,group]`), and saved `SITE_ORDER.csv` replay.
- Force-field transfer (`ff14SB`, `ff19SB` with CMAP, `ff99SBildn`) and validated
  exports for Amber, OpenMM, and GROMACS.
- Clean symmetric light and dark charge-shift banners (`docs/images/banner.webp`,
  `docs/images/banner_dark.webp`).

### Pending before 1.0.0

- Bundled Amber-coherent RESP parameter library (`.lib` / `manifest.json`) for
  all 28 modified states (currently in final QM/RESP validation).
- HSA `0/25/50/75/100%` example series.
