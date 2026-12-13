"""Conservative decisions and real-PROPKA boundary checks without remote tools."""
from pathlib import Path
from types import SimpleNamespace as NS
import importlib.util
import tempfile
import unittest
from fixture_paths import SYNTHETIC_LIBRARY
from fixture_paths import SYNTHETIC_LIBRARY
from anionize_protein.protonation import assess_predictions, prepare_input, calculate, ProtonationError


def row(ordinal=2,group='HIS',state='HIE',pka=9.,**extra):
    return dict(residue_ordinal=ordinal,chain_id='B',chain_ordinal=2,original_id='42',
                group=group,atom='CG',source_state=state,pKa=pka,introduced_carboxylate=False,
                modified_residue=False,**extra)


def fixture():
    # A dipeptide with sane geometry; all heavy bonds are explicit.
    atoms=[]; residues=[]; bonds=[]; xyz=[]
    data=[('ALA',[('N',7,(0.,0.,0.)),('CA',6,(1.45,0.,0.)),('C',6,(2.,1.4,0.)),('O',8,(1.4,2.4,0.)),('CB',6,(1.8,-.8,1.2))]),
          ('GLY',[('N',7,(3.30,1.5,0.)),('CA',6,(4.,2.7,0.)),('C',6,(5.5,2.5,0.)),('O',8,(6.,1.4,0.)),('OXT',8,(6.2,3.5,0.))])]
    for ri,(name,rows) in enumerate(data):
        native={}; indices=[]
        for name_a,z,coord in rows:
            i=len(atoms); atoms.append(NS(index=i,name=name_a,atomic_number=z));xyz.append(coord);native[name_a]=i;indices.append(i)
        residues.append(NS(ordinal=ri+1,input_name=name,canonical_name=name,parent=name,context='n_terminal' if ri==0 else 'c_terminal',modified_groups=(),chain_id='original-chain',chain_ordinal=1,original_id=str(42+ri),atom_indices=tuple(indices),native_atom_indices=native,native_atom_names={n:n for n in native},source_spec=None))
        for a,b in [('N','CA'),('CA','C'),('C','O')]+([('CA','CB')] if ri==0 else [('C','OXT')]):
            bonds.append((native[a],native[b]))
    bonds.append((residues[0].native_atom_indices['C'],residues[1].native_atom_indices['N']))
    return NS(atoms=tuple(atoms),residues=tuple(residues),coordinates=xyz,bonds=tuple(bonds),peptide_bonds=(bonds[-1],),chains=((1,2),))


def template_fixture(name):
    """Place a C-terminal GLY after one fitted N-terminal product, for API and PROPKA checks."""
    import numpy as np
    from anionize_protein.off import read_units
    from anionize_protein.catalog import by_name
    spec=by_name(name);u=read_units(SYNTHETIC_LIBRARY/f'{name}.lib')[name]
    atoms=[NS(index=i,name=a['name'],atomic_number=a['atomic_number']) for i,a in enumerate(u['atoms'])]
    coords=[tuple(p) for p in u['positions']];native={a.name:a.index for a in atoms}
    xyz=lambda n:np.array(coords[native[n]])
    c,ca,o=xyz('C'),xyz('CA'),xyz('O')
    v=-((ca-c)/np.linalg.norm(ca-c)+(o-c)/np.linalg.norm(o-c));v/=np.linalg.norm(v)
    seed=np.array([1.,0,0]) if abs(v[0])<.8 else np.array([0.,1.,0]);p=seed-np.dot(seed,v)*v;p/=np.linalg.norm(p)
    n=c+1.33*v;gca=n+1.45*(.5*v+.8660254*p);gc=gca+1.52*v
    offset=len(atoms);added={}
    for k,(nm,z,pt) in enumerate([('N',7,n),('CA',6,gca),('C',6,gc),('O',8,gc+1.23*(.5*v+.8660254*p)),('OXT',8,gc+1.25*(.5*v-.8660254*p))]):
        atoms.append(NS(index=offset+k,name=nm,atomic_number=z));coords.append(tuple(pt));added[nm]=offset+k
    bonds=list(u['bonds'])+[(native['C'],added['N']),(added['N'],added['CA']),(added['CA'],added['C']),(added['C'],added['O']),(added['C'],added['OXT'])]
    first=NS(ordinal=1,input_name=name,canonical_name=name,parent=spec['parent'],context='n_terminal',modified_groups=tuple(spec['modified_groups']),chain_id='B',chain_ordinal=1,original_id='42',atom_indices=tuple(range(offset)),native_atom_indices=dict(native),native_atom_names={k:k for k in native},source_spec=spec)
    second=NS(ordinal=2,input_name='GLY',canonical_name='GLY',parent='GLY',context='c_terminal',modified_groups=(),chain_id='B',chain_ordinal=1,original_id='43',atom_indices=tuple(range(offset,len(atoms))),native_atom_indices=dict(added),native_atom_names={k:k for k in added},source_spec=None)
    return NS(atoms=tuple(atoms),residues=(first,second),coordinates=coords,bonds=tuple(bonds),peptide_bonds=((native['C'],added['N']),),chains=((1,2),))


class ProtonationDecisionTests(unittest.TestCase):
    def test_two_controls_and_consecutive_proposals_required(self):
        first=assess_predictions([row()],[row(pka=8.5)])
        self.assertEqual(first['proposed_native_states'],{'2':'HIP'})
        self.assertEqual(first['applicable_native_states'],{})
        second=assess_predictions([row()],[row(pka=8.5)],first)
        self.assertEqual(second['applicable_native_states'],{'2':'HIP'})
        self.assertEqual(second['decisions'][0]['chain_id'],'B')

    def test_borderline_or_disagreeing_controls_reset_persistence(self):
        for pka in [7.9,5.0]:
            result=assess_predictions([row()],[row(pka=pka)],{'2':'HIP'})
            self.assertEqual(result['proposed_native_states'],{})
            self.assertEqual(result['applicable_native_states'],{})
            self.assertEqual(result['decisions'][0]['status'],'held_borderline_or_disagreement')

    def test_histidine_neutral_tautomer_is_retained_not_invented(self):
        for state,target in [('HID','HID'),('HIE','HIE'),('HIP','HIE')]:
            result=assess_predictions([row(state=state,pka=5.)],[row(state=state,pka=5.)],{'2':target})
            self.assertEqual(result['decisions'][0]['target_state'],target)
        result=assess_predictions([row(state='HIP',pka=5.)],[row(state='HIP',pka=5.)])
        self.assertIn('tautomer',result['decisions'][0]['reason'].lower())

    def test_unsupported_nonhistidine_change_is_explicit_and_can_be_capability_enabled(self):
        r=row(group='ASP',state='ASP',pka=9.)
        result=assess_predictions([r],[r],{'2':'ASH'})
        self.assertEqual(result['proposed_native_states'],{'2':'ASH'})
        self.assertEqual(result['applicable_native_states'],{})
        self.assertEqual(result['decisions'][0]['status'],'held_unsupported_state')
        result=assess_predictions([r],[r],{'2':'ASH'},supported_native_states={'ASH'})
        self.assertEqual(result['applicable_native_states'],{'2':'ASH'})

    def test_native_terminal_and_introduced_carboxylate_groups_are_held(self):
        for group,introduced in [('N+',False),('C-',False),('OCO',True)]:
            r=row(group=group,pka=1.);r['introduced_carboxylate']=introduced
            result=assess_predictions([r],[r],{'2':'HIE'})
            self.assertEqual(result['proposed_native_states'],{})
            self.assertEqual(result['decisions'][0]['status'],'held_fixed_group')

    def test_missing_control_is_a_hard_error_not_a_silent_skip(self):
        with self.assertRaisesRegex(ProtonationError,'control'):
            assess_predictions([row()],[])

    def test_extra_native_group_in_one_control_is_rejected(self):
        with self.assertRaisesRegex(ProtonationError,'control'):
            assess_predictions([],[row()])

    def test_modified_native_group_change_requires_matching_validated_template(self):
        r=row(state='HET',pka=9.);r['modified_residue']=True;r['native_state']='HIE'
        result=assess_predictions([r],[r],{'2':'HIP'})
        self.assertEqual(result['decisions'][0]['status'],'held_modified_template')
        self.assertEqual(result['applicable_native_states'],{})

    def test_added_carboxylate_that_is_missing_fails_before_propka(self):
        info=fixture();r=info.residues[0];r.canonical_name='LSN';r.modified_groups=('side',)
        with self.assertRaisesRegex(ProtonationError,'carboxylate carbon'):
            prepare_input(info)

    def test_mapping_uses_global_ordinals_and_preserves_original_identity(self):
        info=fixture(); info.residues[1].chain_ordinal=2;info.residues[1].chain_id='B';info.residues[1].original_id='42';info.chains=((1,),(2,));info.peptide_bonds=()
        text,metadata=prepare_input(info)
        self.assertEqual(metadata['residues'][0]['chain_id'],'original-chain')
        self.assertEqual(metadata['residues'][1]['original_id'],'42')
        lines=[s for s in text.splitlines() if s.startswith('ATOM')]
        self.assertEqual({s[22:26].strip() for s in lines},{'1','2'})
        self.assertEqual({s[21] for s in lines},{'A','B'})

    def test_added_carboxylate_is_found_and_an_acylated_terminus_is_not_a_native_n_terminus(self):
        for state,group,carbon,expect_nterm in [('LSN','side','S5',True),('ALZ','terminal','T5',False)]:
            info=fixture(); r=info.residues[0]; r.canonical_name=state;r.input_name=state;r.modified_groups=(group,);r.source_spec={}
            indices=list(r.atom_indices);at=list(info.atoms);xyz=list(info.coordinates);edges=list(info.bonds)
            root=len(at);at.append(NS(index=root,name=carbon,atomic_number=6));xyz.append((0.,0.,5.));indices.append(root)
            c4=len(at);at.append(NS(index=c4,name='C4x',atomic_number=6));xyz.append((0.,0.,6.));indices.append(c4);edges.append((root,c4))
            for k,name in enumerate(('O6','O7')):
                i=len(at);at.append(NS(index=i,name=name,atomic_number=8));xyz.append((1.2*(k+1),0.,5.));indices.append(i);edges.append((root,i))
            r.atom_indices=tuple(indices);info.atoms=tuple(at);info.coordinates=xyz;info.bonds=tuple(edges)
            text,metadata=prepare_input(info)
            self.assertEqual(metadata['introduced_carboxylates'][0]['atom'],carbon)
            self.assertEqual(metadata['introduced_carboxylates'][0]['fixed_charge_e'],-1)
            self.assertEqual([x['atom'] for x in metadata['native_n_termini']],['N'] if expect_nterm else [])
            if not expect_nterm:
                records=[l for l in text.splitlines() if l[12:16].strip()=='N' and l[22:26].strip()=='1']
                self.assertTrue(records and all(l.startswith('HETATM') for l in records))


@unittest.skipUnless(importlib.util.find_spec('propka'),'PROPKA not installed in this interpreter')
class RealPropkaTests(unittest.TestCase):
    def test_detailed_propka_log_stays_in_file(self):
        from anionize_protein.protonation import calculate
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'quiet'
            with self.assertNoLogs(level='INFO'):
                calculate(template_fixture('ALZ'),out)
            self.assertGreater((out/'propka.log').stat().st_size,0)

    def test_real_modified_n_terminal_states_are_recognized_with_the_right_native_groups(self):
        # name: (native N+ expected, native side group expected)
        for name,(nplus,side) in {'LSN':(True,None),'LYZ':(False,'LYS'),'LSB':(False,None)}.items():
            info=template_fixture(name)
            with self.subTest(name=name),tempfile.TemporaryDirectory() as d:
                standard=calculate(info,Path(d)/'standard')
                fixed=calculate(info,Path(d)/'fixed',fixed=True)
                groups={g['group'] for g in standard['predictions']}
                added=len(info.residues[0].modified_groups)
                self.assertEqual(standard['recognized_added_carboxylates'],added)
                self.assertEqual(fixed['recognized_added_carboxylates'],added)
                self.assertEqual('N+' in groups,nplus)
                if side:self.assertIn(side,groups)
                self.assertEqual(sum(g['group']=='OCO' for g in standard['predictions']),added)
                self.assertNotIn('OCO',{g['group'] for g in fixed['predictions']})
                for row in standard['predictions']:
                    if row['group']=='OCO':self.assertTrue(3.5<row['pKa']<5.5,row)

    def test_real_n_terminal_products_keep_carboxylates_and_native_side_groups(self):
        expected={'ALZ':None,'HEZ':'HIS','HDZ':'HIS','HPZ':'HIS','ASZ':'ASP','GLZ':'GLU','CYZ':'CYS','TYZ':'TYR','ARZ':'ARG'}
        for name,native_group in expected.items():
            info=template_fixture(name)
            with self.subTest(name=name),tempfile.TemporaryDirectory() as d:
                result=calculate(info,Path(d)/'standard')
                self.assertEqual(result['recognized_added_carboxylates'],len(info.residues[0].modified_groups))
                if native_group:self.assertIn(native_group,{r['group'] for r in result['predictions']})
                self.assertNotIn('N+',{r['group'] for r in result['predictions']})
                fixed=calculate(info,Path(d)/'fixed',fixed=True)
                self.assertEqual(fixed['recognized_added_carboxylates'],result['recognized_added_carboxylates'])

    def test_real_inferred_extra_bond_blocks_calculation(self):
        info=fixture();info.coordinates[-1]=(1.5,1.,.5)
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(ProtonationError,'graph differs'):
                calculate(info,Path(d)/'standard')
            self.assertTrue((Path(d)/'standard'/'graph_mismatch.json').is_file())

    def test_real_package_calculation_checks_graph_and_preserves_source(self):
        info=fixture(); before=list(info.coordinates)
        with tempfile.TemporaryDirectory() as d:
            result=calculate(info,Path(d)/'standard')
            self.assertTrue(result['exact_heavy_graph_match'])
            self.assertIn('N+',{r['group'] for r in result['predictions']})
            self.assertIn('C-',{r['group'] for r in result['predictions']})
            self.assertEqual(info.coordinates,before)
