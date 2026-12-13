"""Topology-derived chains and independent amine group identities."""
from types import SimpleNamespace as NS
from pathlib import Path
import tempfile
import unittest

import numpy as np

from anionize_protein.catalog import TERMINALS
from anionize_protein.topology import inspect_structure, load_amber, UnsupportedTopology

LYSINES = {'LYS', 'LYN', 'LSU', 'LSN', 'LSC', 'LSB', 'LYZ'}
SIDE_MODIFIED = {'LSU', 'LSN', 'LSC', 'LSB'}
TERMINAL_MODIFIED = set(TERMINALS.values()) | {'LSB'}


def structure(chains):
    """Minimal bonded ParmEd-compatible fixtures, without importing ParmEd."""
    atoms, residues, bonds = [], [], []
    for chain_number, sequence in enumerate(chains):
        last_c = None
        for local, name in enumerate(sequence):
            residue = NS(name=name, idx=len(residues), chain=chr(65 + chain_number),
                         number=42 + local, insertion_code='', atoms=[])
            first, last = local == 0, local == len(sequence) - 1
            names = ['N', 'CA', 'C', 'O', 'CB']
            links = [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB')]
            if name in LYSINES:
                names += ['CG', 'CD', 'CE', 'NZ']
                links += [('CB', 'CG'), ('CG', 'CD'), ('CD', 'CE'), ('CE', 'NZ')]
                hydrogens = ['HZ'] if name in SIDE_MODIFIED else ['HZ2', 'HZ3'] if name == 'LYN' else ['HZ1', 'HZ2', 'HZ3']
                names += hydrogens
                links += [('NZ', h) for h in hydrogens]
            if name in {'PRO', 'PRZ'}:
                names += ['CG', 'CD']
                links += [('CB', 'CG'), ('CG', 'CD'), ('CD', 'N')]
            if name in {'CYS', 'CYX', 'CYM', 'CXZ', 'CYZ'}:
                names += ['SG']
                links += [('CB', 'SG')]
            if not first:
                names += ['H']
                links += [('N', 'H')]
            elif name in TERMINAL_MODIFIED:
                names += ['H']
                links += [('N', 'H')]
            else:
                amine = ['H2', 'H3'] if name in {'PRO'} else ['H1', 'H2', 'H3']
                names += amine
                links += [('N', h) for h in amine]
            if last:
                names += ['OXT']
                links += [('C', 'OXT')]
            native = {}
            for native_name in names:
                atomic_number = (1 if native_name.startswith('H') else 8 if native_name.startswith('O')
                                 else 7 if native_name in {'N', 'NZ'} else 16 if native_name == 'SG' else 6)
                atom = NS(name=native_name, idx=len(atoms), residue=residue, charge=.1,
                          solvent_radius=1.5, rmin=1.7, atomic_number=atomic_number)
                atoms.append(atom)
                residue.atoms.append(atom)
                native[native_name] = atom
            residues.append(residue)
            for a, b in links:
                bonds.append(NS(atom1=native[a], atom2=native[b]))
            if last_c is not None:
                bonds.append(NS(atom1=last_c, atom2=native['N']))
            last_c = native['C']
    return NS(atoms=atoms, residues=residues, bonds=bonds,
              coordinates=np.arange(len(atoms) * 3, dtype=float).reshape(-1, 3))


def atom_named(st, residue, name):
    return next(atom for atom in st.residues[residue].atoms if atom.name == name)


def drop_bond(st, atom):
    st.bonds = [bond for bond in st.bonds if bond.atom1 is not atom and bond.atom2 is not atom]


class TopologyTests(unittest.TestCase):
    def test_lysine_side_chain_and_terminal_amine_are_independent_groups(self):
        st = structure([['LYS', 'LYS']])
        result = inspect_structure(st)
        self.assertEqual([r.context for r in result.residues], ['n_terminal', 'c_terminal'])
        self.assertEqual([(c.residue_ordinal, c.group, c.target_spec['name']) for c in result.candidates],
                         [(1, 'side', 'LSN'), (1, 'terminal', 'LYZ'), (2, 'side', 'LSC')])
        self.assertEqual(len({c.candidate_id for c in result.candidates}), 3)
        side, terminal, c_side = result.candidates
        self.assertEqual(side.frame_indices, tuple(atom_named(st, 0, n).idx for n in ('CE', 'NZ', 'CD')))
        self.assertEqual(terminal.frame_indices, tuple(atom_named(st, 0, n).idx for n in ('CA', 'N', 'C')))
        self.assertEqual(c_side.frame_indices, tuple(atom_named(st, 1, n).idx for n in ('CE', 'NZ', 'CD')))

    def test_only_chain_starts_and_lysines_are_targetable(self):
        result = inspect_structure(structure([['ALA', 'LYS', 'LEU']]))
        self.assertEqual([(c.residue_ordinal, c.group, c.target_spec['name']) for c in result.candidates],
                         [(1, 'terminal', 'ALZ'), (2, 'side', 'LSU')])

    def test_neutral_lysine_is_reactive_and_keeps_its_parent(self):
        result = inspect_structure(structure([['ALA', 'LYN', 'LEU']]))
        self.assertEqual(result.residues[1].parent, 'LYS')
        self.assertEqual([c.target_spec['name'] for c in result.candidates], ['ALZ', 'LSU'])

    def test_proline_amino_terminus_is_a_secondary_amine(self):
        st = structure([['PRO', 'ALA']])
        result = inspect_structure(st)
        self.assertEqual([(c.group, c.target_spec['name']) for c in result.candidates], [('terminal', 'PRZ')])
        self.assertEqual(result.candidates[0].frame_indices,
                         tuple(atom_named(st, 0, n).idx for n in ('CA', 'N', 'C')))

    def test_modified_states_select_only_remaining_group(self):
        for source, group, target in [('LSN', 'terminal', 'LSB'), ('LYZ', 'side', 'LSB')]:
            with self.subTest(source=source):
                result = inspect_structure(structure([[source, 'ALA']]))
                self.assertEqual([(c.group, c.target_spec['name']) for c in result.candidates], [(group, target)])
        for chains in ([['LSB', 'ALA']], [['ALA', 'LSU', 'LEU']], [['ALA', 'LSC']]):
            with self.subTest(chains=chains):
                result = inspect_structure(structure(chains))
                self.assertFalse(any(c.group == 'side' for c in result.candidates))
        self.assertEqual(inspect_structure(structure([['LSB', 'LSC']])).candidates, ())
        result = inspect_structure(structure([['ALZ', 'LEU']]))
        self.assertEqual(result.candidates, ())
        self.assertEqual(result.residues[0].modified_groups, ('terminal',))

    def test_chain_and_original_residue_identity_survive_repeated_numbers(self):
        result = inspect_structure(structure([['LYS', 'LEU'], ['LYS', 'LEU']]))
        self.assertEqual(len(result.chains), 2)
        self.assertEqual(len({c.candidate_id for c in result.candidates}), 4)
        self.assertEqual(result.residues[0].original_id, '42')
        self.assertEqual(result.residues[2].chain_id, 'B')
        self.assertIn('A', result.candidates[0].candidate_id)

    def test_disulfides_do_not_merge_peptide_chains_and_drive_cyx_state(self):
        st = structure([['CYS', 'LEU'], ['CYS', 'LEU']])
        a, b = atom_named(st, 0, 'SG'), atom_named(st, 2, 'SG')
        st.bonds.append(NS(atom1=a, atom2=b))
        result = inspect_structure(st)
        self.assertEqual(len(result.chains), 2)
        self.assertEqual(result.disulfide_bonds, ((a.idx, b.idx),))
        self.assertEqual(result.residues[0].parent, 'CYX')
        self.assertIn(a.idx, result.protected_atoms)
        self.assertIn(b.idx, result.protected_atoms)
        self.assertEqual([c.target_spec['name'] for c in result.candidates], ['CXZ', 'CXZ'])

    def test_unsupported_protonation_and_nonprotein_residues_are_rejected(self):
        for name in ['HOH', 'HIS']:
            with self.subTest(name=name), self.assertRaises(UnsupportedTopology):
                inspect_structure(structure([[name, 'LEU']]))

    def test_modified_context_mismatch_and_unbonded_cyx_are_rejected(self):
        for sequence in [['ALA', 'LSN'], ['ALA', 'ALZ'], ['LSU', 'LEU'],
                         ['ALA', 'LYZ'], ['CYX', 'LEU']]:
            with self.subTest(sequence=sequence), self.assertRaises(UnsupportedTopology):
                inspect_structure(structure([sequence]))

    def test_single_residue_chain_and_unknown_crosslink_are_rejected(self):
        with self.assertRaises(UnsupportedTopology):
            inspect_structure(structure([['LYS']]))
        st = structure([['ALA', 'LEU']])
        st.bonds.append(NS(atom1=atom_named(st, 0, 'CB'), atom2=atom_named(st, 1, 'CB')))
        with self.assertRaises(UnsupportedTopology):
            inspect_structure(st)

    def test_branching_peptide_and_cyclic_peptide_are_rejected(self):
        for kind in ['branch', 'cycle']:
            st = structure([['ALA', 'LEU'], ['ALA', 'LEU']])
            if kind == 'branch':
                st.bonds.append(NS(atom1=atom_named(st, 0, 'C'), atom2=atom_named(st, 2, 'N')))
            else:
                st.bonds.append(NS(atom1=atom_named(st, 1, 'C'), atom2=atom_named(st, 0, 'N')))
            with self.subTest(kind=kind), self.assertRaises(UnsupportedTopology):
                inspect_structure(st)

    def test_missing_amine_bond_and_nonfinite_input_are_rejected(self):
        for defect in ['nitrogen_bond', 'charge', 'radius', 'coordinates']:
            st = structure([['ALA', 'LYS', 'LEU']])
            if defect == 'nitrogen_bond':
                atom = atom_named(st, 1, 'NZ')
                carbon = atom_named(st, 1, 'CE')
                st.bonds = [bond for bond in st.bonds
                            if not ((bond.atom1 is atom and bond.atom2 is carbon)
                                    or (bond.atom1 is carbon and bond.atom2 is atom))]
            elif defect == 'charge':
                st.atoms[0].charge = float('nan')
            elif defect == 'radius':
                st.atoms[0].solvent_radius = -1
            else:
                st.coordinates[0, 0] = float('inf')
            with self.subTest(defect=defect), self.assertRaises(UnsupportedTopology):
                inspect_structure(st)

    def test_an_amine_that_cannot_react_or_is_not_an_amine_is_rejected(self):
        for defect in ['one_hydrogen', 'extra_carbon', 'element', 'terminal_no_hydrogen']:
            st = structure([['ALA', 'LYS', 'LEU']])
            nz = atom_named(st, 1, 'NZ')
            if defect == 'one_hydrogen':
                for name in ('HZ2', 'HZ3'):
                    hydrogen = atom_named(st, 1, name)
                    drop_bond(st, hydrogen)
                    st.residues[1].atoms.remove(hydrogen)
                    st.atoms.remove(hydrogen)
                for index, atom in enumerate(st.atoms):
                    atom.idx = index
                st.coordinates = st.coordinates[:len(st.atoms)]
            elif defect == 'extra_carbon':
                extra = NS(name='CX', idx=len(st.atoms), residue=st.residues[1], charge=.1,
                           solvent_radius=1.5, rmin=1.7, atomic_number=6)
                st.atoms.append(extra)
                st.residues[1].atoms.append(extra)
                st.bonds.append(NS(atom1=nz, atom2=extra))
                st.coordinates = np.vstack([st.coordinates, [[0, 0, 0]]])
            elif defect == 'element':
                nz.atomic_number = 6
            else:
                for name in ('H1', 'H2', 'H3'):
                    hydrogen = atom_named(st, 0, name)
                    drop_bond(st, hydrogen)
                    st.residues[0].atoms.remove(hydrogen)
                    st.atoms.remove(hydrogen)
                for index, atom in enumerate(st.atoms):
                    atom.idx = index
                st.coordinates = st.coordinates[:len(st.atoms)]
            with self.subTest(defect=defect), self.assertRaises(UnsupportedTopology):
                inspect_structure(st)

    def test_zero_pb_radii_are_not_accepted_as_parameterized_protein(self):
        st = structure([['ALA', 'LEU']])
        st.atoms[0].solvent_radius = 0
        with self.assertRaises(UnsupportedTopology):
            inspect_structure(st)

    def test_non_sulfur_disulfide_endpoint_is_rejected(self):
        st = structure([['CYS', 'LEU'], ['CYS', 'LEU']])
        a, b = atom_named(st, 0, 'SG'), atom_named(st, 2, 'SG')
        a.atomic_number = 6
        st.bonds.append(NS(atom1=a, atom2=b))
        with self.assertRaises(UnsupportedTopology):
            inspect_structure(st)

    def test_inspection_copies_data_and_preserves_original_input_identity(self):
        st = structure([['CYS', 'LEU'], ['CYS', 'LEU']])
        a, b = atom_named(st, 0, 'SG'), atom_named(st, 2, 'SG')
        st.bonds.append(NS(atom1=a, atom2=b))
        st.residues[0].insertion_code = 'A'
        result = inspect_structure(st, provenance={'source': 'test'})
        self.assertEqual(result.residues[0].original_id, '42A')
        self.assertEqual(st.residues[0].name, 'CYS')
        result.coordinates[0, 0] = -999
        self.assertEqual(st.coordinates[0, 0], 0)
        self.assertEqual(result.provenance, {'source': 'test'})

    def test_load_checks_input_paths_before_optional_dependency(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaises(FileNotFoundError):
                load_amber(Path(temp) / 'missing.parm7', Path(temp) / 'missing.rst7')


if __name__ == '__main__':
    unittest.main()
