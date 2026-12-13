# Changelog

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
