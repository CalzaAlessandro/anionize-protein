"""Native state changes preserve the molecular graph and fixed product chemistry."""
from types import SimpleNamespace as NS
import importlib.util
from pathlib import Path
import unittest
from fixture_paths import SYNTHETIC_LIBRARY
from anionize_protein.native_states import plan_native_states, UnsupportedNativeState


def topology(names):
    residues=[NS(ordinal=i+1,canonical_name=n,parent=n,modified_groups=(),chain_id='B',original_id=str(42+i)) for i,n in enumerate(names)]
    return NS(residues=tuple(residues),chains=(tuple(range(1,len(names)+1)),),peptide_bonds=(),disulfide_bonds=(),atoms=())


class NativeStatePlanTests(unittest.TestCase):
    def test_histidine_change_and_acid_change_have_physical_formal_charge_delta(self):
        info=topology(['HIE','ASP','LYS','CYS','TYR'])
        plan=plan_native_states(info,{'1':'HIP','2':'ASH','3':'LYN','4':'CYM','5':'TYM'})
        self.assertEqual(plan['expected_charge_change_e'],-1)
        self.assertEqual(plan['changes'][0]['chain_id'],'B')
        self.assertEqual(plan['changes'][0]['original_id'],'42')

    def test_invalid_residue_and_cross_family_state_are_rejected(self):
        for changes in [{'0':'HIP'},{'x':'HIP'},{'1':'ASH'},{'1':'HIS'},{True:'HIP'}]:
            with self.subTest(changes=changes),self.assertRaises(UnsupportedNativeState):
                plan_native_states(topology(['HIE']),changes)

    def test_modified_product_is_held_until_matching_fitted_template_is_supported(self):
        info=topology(['HET']);info.residues[0].parent='HIE';info.residues[0].modified_groups=('terminal',)
        with self.assertRaisesRegex(UnsupportedNativeState,'modified'):
            plan_native_states(info,{'1':'HIP'})

    def test_noop_requests_are_not_applied(self):
        self.assertEqual(plan_native_states(topology(['HID']),{'1':'HID'})['changes'],[])


_RUNTIME=all(importlib.util.find_spec(n) for n in ('numpy','parmed','openmm'))


def native_peptide(state):
    """Native Ala-X-Gly tripeptide (fixture PDB, heavy atoms only); every native charge is assigned afresh."""
    from anionize_protein.workflow import _pdb_structure
    typed,_=_pdb_structure(Path(__file__).parent/'fixtures'/'native_peptides'/f'{state}.pdb',SYNTHETIC_LIBRARY)
    return typed


@unittest.skipUnless(_RUNTIME,'OpenMM/ParmEd/numpy not installed in this interpreter')
class RealNativeStateTests(unittest.TestCase):
    def test_actual_hydrogens_charges_and_exact_heavy_coordinates_for_supported_families(self):
        import numpy as np
        from anionize_protein.native_states import apply_native_states
        for source,target,delta in [('HIE','HIP',1),('ASP','ASH',1),('GLU','GLH',1),('LYS','LYN',-1),('CYS','CYM',-1)]:
            with self.subTest(source=source,target=target):
                original=native_peptide(source);before=original.coordinates.copy();q=sum(a.charge for a in original.atoms)
                typed,system,record=apply_native_states(original,{'2':target},SYNTHETIC_LIBRARY)
                self.assertEqual(typed.residues[1].name,target)
                self.assertAlmostEqual(sum(a.charge for a in typed.atoms)-q,delta,places=5)
                self.assertEqual(record['expected_charge_change_e'],delta)
                self.assertTrue(record['heavy_coordinates_exact'])
                np.testing.assert_array_equal(original.coordinates,before)
                self.assertEqual(system.getNumParticles(),len(typed.atoms))
                restored,_,reverse=apply_native_states(typed,{'2':source},SYNTHETIC_LIBRARY)
                self.assertAlmostEqual(sum(a.charge for a in restored.atoms)-q,0.,places=5)
                self.assertEqual(restored.residues[1].name,source)

    def test_other_native_change_preserves_added_carboxylate_hydrogens_and_charge(self):
        import numpy as np
        import parmed
        from parmed.modeller import ResidueTemplate
        from anionize_protein.builder import replace_residue
        from anionize_protein.off import read_units
        from anionize_protein.parameter_assignment import parameterize
        from anionize_protein.native_states import apply_native_states
        source=native_peptide('HIE');u=read_units(SYNTHETIC_LIBRARY/'ALZ.lib')['ALZ'];t=ResidueTemplate('ALZ')
        for a,xyz in zip(u['atoms'],u['positions']):
            atom=parmed.Atom(name=a['name'],atomic_number=a['atomic_number'],mass=float(a['atomic_number']*2),charge=a['initial_template_charge_e'],type=a['amber_type'])
            atom.xx,atom.xy,atom.xz=xyz;t.add_atom(atom)
        for i,j in u['bonds']:t.add_bond(i,j)
        replaced=replace_residue(source,0,t)
        modified,_=parameterize(replaced,SYNTHETIC_LIBRARY)
        before={a.name:np.array([a.xx,a.xy,a.xz]) for a in modified.residues[0].atoms}
        result,_,record=apply_native_states(modified,{'2':'HIP'},SYNTHETIC_LIBRARY)
        self.assertEqual(record['introduced_carboxylates_retained'],1)
        for a in result.residues[0].atoms:np.testing.assert_array_equal([a.xx,a.xy,a.xz],before[a.name])
        self.assertEqual(sum(a.atomic_number==1 for a in result.residues[0].atoms),sum(a.atomic_number==1 for a in modified.residues[0].atoms))
        self.assertEqual(result.residues[0].name,'ALZ')

    def test_missing_forcefield_state_is_explicitly_rejected_before_rebuild(self):
        from anionize_protein.native_states import apply_native_states
        with self.assertRaisesRegex(UnsupportedNativeState,'template'):
            apply_native_states(native_peptide('TYR'),{'2':'TYM'},SYNTHETIC_LIBRARY)
