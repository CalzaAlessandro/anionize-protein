import os
from pathlib import Path
import unittest

from anionize_protein.catalog import templates
from anionize_protein.models import SUCCINYL_HEAVY, SUCCINYL_HYDROGEN, acylation_atom_types, chain_torsions


class AcylationTypes(unittest.TestCase):
    def test_reacted_nitrogen_becomes_an_amide_nitrogen(self):
        atoms = [dict(name='NZ', atomic_number=7, amber_type='N3')]
        acylation_atom_types(atoms, 0)
        self.assertEqual(atoms[0]['amber_type'], 'N')

    def test_non_nitrogen_is_rejected(self):
        with self.assertRaises(ValueError):
            acylation_atom_types([dict(atomic_number=6, amber_type='CT')], 0)

    def test_succinyl_fragment_is_a_connected_butanedioic_amide(self):
        labels = {label for label, *_ in SUCCINYL_HEAVY}
        self.assertEqual(labels, set('1234567'))
        types = {label: atype for label, atype, _, _ in SUCCINYL_HEAVY}
        self.assertEqual((types['1'], types['2'], types['5'], types['6'], types['7']), ('C', 'O', 'C', 'O2', 'O2'))
        for label, _, _, parent in SUCCINYL_HEAVY:
            self.assertTrue(parent == 'N' or parent in labels)
        for suffix, parent in SUCCINYL_HYDROGEN:
            self.assertIn(parent, labels)
            self.assertIn(suffix[0], '34')

    def test_chain_torsions_follow_the_groups_present_and_ignore_other_atoms(self):
        def model(*names):
            return [dict(name=n, central=True) for n in names] + [dict(name='S1', central=False)]
        side = chain_torsions(model('N', 'CA', 'CB', 'CG', 'CD', 'CE', 'NZ', 'S1', 'S3', 'S4', 'S5'))
        self.assertEqual(len(side), 6)
        self.assertEqual(side[0], [3, 4, 5, 6])
        self.assertEqual(side[-1], [8, 9, 10, 11])
        self.assertEqual(len(chain_torsions(model('N', 'CA', 'T1', 'T3', 'T4', 'T5'))), 3)
        self.assertEqual(chain_torsions(model('N', 'CA', 'CB', 'CG', 'CD', 'CE', 'NZ')), [[3, 4, 5, 6], [4, 5, 6, 7]])


AMBERHOME = os.environ.get('AMBERHOME')


@unittest.skipUnless(AMBERHOME and (Path(AMBERHOME) / 'dat/leap/lib/amino12.lib').is_file(), 'needs AmberTools libraries')
class CappedModels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import rdkit  # noqa: F401
        except ImportError:
            raise unittest.SkipTest('needs RDKit')
        import tempfile
        from anionize_protein import models
        cls.tmp = tempfile.TemporaryDirectory()
        cls.records = models.prepare(cls.tmp.name, amberhome=AMBERHOME, names=['LSU', 'LSN', 'LSC', 'LYZ', 'LSB', 'ALZ', 'PRZ', 'GLZ', 'HPZ', 'CXZ', 'CMZ'])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def mapping(self, name):
        import json
        return json.loads((Path(self.tmp.name) / name / 'atom_mapping.json').read_text())

    def test_charges_match_the_catalog(self):
        expected = {s['name']: s['formal_charge'] for s in templates()}
        self.assertEqual({r['name']: r['charge'] for r in self.records}, {r['name']: expected[r['name']] for r in self.records})

    def test_acylated_lysine_has_amide_types_and_one_amide_hydrogen(self):
        m = self.mapping('LSU')
        atoms = {a['name']: a for a in m['atoms'] if a['central']}
        self.assertEqual(atoms['NZ']['amber_type'], 'N')
        self.assertEqual(atoms['HZ1']['amber_type'], 'H')
        self.assertNotIn('HZ2', atoms)
        self.assertNotIn('HZ3', atoms)
        for name in ('CB', 'CG', 'CD'):
            self.assertEqual(atoms[name]['amber_type'], 'CT')
        self.assertEqual(atoms['CE']['amber_type'], 'ZC')
        self.assertEqual(atoms['HE2']['amber_type'], 'H1')
        self.assertEqual({atoms[f'S{i}']['name'] for i in range(1, 8)}, {f'S{i}' for i in range(1, 8)})

    def test_both_groups_of_an_n_terminal_lysine_are_acylated(self):
        names = {a['name'] for a in self.mapping('LSB')['atoms'] if a['central']}
        self.assertTrue({f'S{i}' for i in range(1, 8)} <= names and {f'T{i}' for i in range(1, 8)} <= names)

    def test_chain_torsions_are_frozen_trans_in_the_gaussian_inputs(self):
        import numpy as np
        for name, expected in {'LSU': 6, 'LSN': 6, 'LSC': 6, 'LYZ': 5, 'LSB': 9, 'ALZ': 3, 'PRZ': 3}.items():
            m = self.mapping(name)
            self.assertEqual(len(m['chain_torsions']), expected, name)
            for label in ('alpha', 'extended'):
                text = (Path(self.tmp.name) / name / label / 'opt_esp.gjf').read_text().splitlines()
                start = next(i for i, l in enumerate(text) if l.strip() == f"{m['formal_charge']} 1") + 1
                xyz = np.array([[float(v) for v in l.split()[1:]] for l in text[start:start + len(m['atoms'])]])
                for quad in m['chain_torsions']:
                    self.assertIn('D ' + ' '.join(map(str, quad)) + ' F', text)
                    p0, p1, p2, p3 = (xyz[i - 1] for i in quad)
                    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
                    b1 = b1 / np.linalg.norm(b1)
                    v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
                    angle = np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))
                    self.assertAlmostEqual(abs(angle), 180., delta=.5, msg=f'{name} {label} {quad}')

    def test_proline_amide_nitrogen_keeps_no_hydrogen(self):
        m = self.mapping('PRZ')
        atoms = [a for a in m['atoms'] if a['central']]
        nitrogen = next(a for a in atoms if a['name'] == 'N')['index']
        bonded_h = [b for pair in m['bonds'] for b in pair if nitrogen in pair and b != nitrogen and m['atoms'][b - 1]['atomic_number'] == 1]
        self.assertEqual(bonded_h, [])


if __name__ == '__main__':
    unittest.main()
