"""Paths shared by tests. The residue library is SYNTHETIC: placeholder charges for software tests only."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SYNTHETIC_LIBRARY = ROOT / 'tests' / 'fixtures' / 'synthetic_library'
PEPTIDE = ROOT / 'examples' / 'pdb_checks' / 'reference_peptide.pdb'
