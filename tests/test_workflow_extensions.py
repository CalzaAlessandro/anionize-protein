"""Public choices and charge-aware protonation integration."""
from dataclasses import replace
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

from anionize_protein.cli import parser
from anionize_protein.workflow import WorkflowConfig, validate_inputs
from test_workflow import WorkflowTests
from test_topology import structure, atom_named
from anionize_protein.topology import inspect_structure, UnsupportedTopology


class ExtensionTests(unittest.TestCase):
    def test_declared_disulfide_must_exist_in_prepared_pdb_graph(self):
        from anionize_protein.workflow import _verify_declared_disulfides,WorkflowError
        residues=[NS(index=0),NS(index=1)]
        a,b=[NS(name='SG',residue=r) for r in residues]
        report={'ssbond_declarations':[{'residue_ordinals':[1,2]}]}
        pdb=NS(topology=NS(bonds=lambda:[]))
        with self.assertRaisesRegex(WorkflowError,'disulfide'):_verify_declared_disulfides(pdb,report)
        pdb.topology.bonds=lambda:[(a,b)]
        _verify_declared_disulfides(pdb,report)
    def test_stage_export_recovers_after_copy_interruption_without_exposing_partial_stage(self):
        import hashlib,shutil
        from anionize_protein.workflow import _export_stage
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);checkpoint=root/'internal/steps/a/checkpoint';checkpoint.mkdir(parents=True)
            (checkpoint/'protein.pdb').write_text('coordinates')
            record=dict(protein_charge_e=0.,artifacts={'protein.pdb':hashlib.sha256(b'coordinates').hexdigest()})
            (checkpoint/'STEP_COMPLETE.json').write_text(json.dumps(record))
            with patch('anionize_protein.workflow._copy_artifact',side_effect=OSError('interrupted copy')):
                with self.assertRaises(OSError):_export_stage(root,'25',checkpoint,{'step':1})
            self.assertFalse((root/'25').exists())
            _export_stage(root,'25',checkpoint,{'step':1})
            self.assertTrue((root/'25/STAGE_COMPLETE.json').is_file())

    def test_baseline_failure_is_preserved_and_automatically_retried(self):
        import hashlib
        from anionize_protein.workflow import run
        with tempfile.TemporaryDirectory() as tmp:
            cfg=replace(WorkflowTests().config(Path(tmp)),percentages=(0,))
            residue=NS(ordinal=1,modified_groups=(),native_atom_indices={},source_spec=None)
            info=NS(residues=[residue],candidates=[],coordinates=[],protected_atoms=[],charges_e=NS(sum=lambda:0.))
            attempts=[]
            def save(s,system,directory,metadata,**kw):
                directory.mkdir(parents=True);attempts.append(directory)
                if len(attempts)==1:
                    (directory/'partial.txt').write_text('preserve this');raise OSError('interrupted baseline')
                (directory/'protein.pdb').write_text('coordinates')
                record=dict(metadata,artifacts={'protein.pdb':hashlib.sha256(b'coordinates').hexdigest()})
                (directory/'STEP_COMPLETE.json').write_text(json.dumps(record));return record
            def read(directory):return NS(),NS(),json.loads((directory/'STEP_COMPLETE.json').read_text())
            with patch('anionize_protein.workflow._initial_structure',return_value=(NS(),NS())), \
                 patch('anionize_protein.workflow._plan_site_order', return_value=[]), \
                 patch('anionize_protein.workflow._minimize',return_value=(NS(),{})), \
                 patch('anionize_protein.workflow._vacuum_system',return_value=(NS(),NS())), \
                 patch('anionize_protein.workflow.inspect_structure',return_value=info), \
                 patch('anionize_protein.workflow._save_checkpoint',side_effect=save), \
                 patch('anionize_protein.workflow._read_checkpoint',side_effect=read):
                with self.assertRaises(OSError):run(cfg)
                result=run(cfg)
            self.assertEqual(result['final_modified_groups'],0)
            self.assertEqual(len(list(cfg.output_dir.rglob('partial.txt'))),1)

    def test_resume_rejects_parameter_bundle_changes_even_before_template_first_use(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=WorkflowTests().config(Path(tmp))
            signature=validate_inputs(cfg);cfg.output_dir.mkdir()
            (cfg.output_dir/'RUN.json').write_text(json.dumps(signature))
            (cfg.parameters_dir/'manifest.json').write_text('{"templates":[],"revision":2}')
            from anionize_protein.workflow import WorkflowError
            with self.assertRaises(WorkflowError):validate_inputs(cfg)
    def test_cli_accepts_explicit_physics_and_exports(self):
        args=parser().parse_args(['run','--pdb','input.pdb','--output','out','--probe-radius','1.369',
            '--force-field','ff19SB','--engine','openmm',
            '--formats','amber','gromacs','--ph','7.4'])
        self.assertEqual(args.force_field,'ff19SB')
        self.assertEqual(args.formats,['amber','gromacs'])

    def test_signature_records_force_field_and_has_no_external_solver(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg=WorkflowTests().config(Path(tmp))
            cfg=replace(cfg,force_field='ff19SB',protonation='fixed')
            signature=validate_inputs(cfg)
            self.assertEqual(signature['force_field'],'ff19SB')
            self.assertNotIn('solver',signature)
            self.assertNotIn('apbs',signature)
            self.assertFalse(cfg.output_dir.exists())

    def test_neutral_lysine_retains_identity_and_targetable_group(self):
        s=structure([['ALA','LYN','LEU']])
        info=inspect_structure(s)
        self.assertEqual(info.residues[1].canonical_name,'LYN')
        self.assertEqual(info.residues[1].parent,'LYS')
        self.assertEqual([c.group for c in info.candidates if c.residue_ordinal==2],['side'])
        # A lysine whose nitrogen has lost every hydrogen cannot be acylated and must not be accepted.
        for name in ('HZ2','HZ3'):
            h=atom_named(s,1,name);s.bonds=[b for b in s.bonds if b.atom1 is not h and b.atom2 is not h]
        with self.assertRaises(UnsupportedTopology):inspect_structure(s)

    def test_protonation_rebuild_minimize_then_audit_without_counting_as_another_chemical_step(self):
        from anionize_protein.workflow import _protonate
        with tempfile.TemporaryDirectory() as tmp:
            cfg=replace(WorkflowTests().config(Path(tmp)),protonation='propka')
            s=NS(); min_s=NS(); events=[]
            info=NS(residues=[NS(ordinal=1,context='internal')])
            records=[dict(applicable_native_states={'1':'HIP'},proposed_native_states={'1':'HIP'},decisions=[]),
                     dict(applicable_native_states={},proposed_native_states={},decisions=[])]
            def audit(*a,**kw):events.append('audit');return records.pop(0)
            def apply(*a,**kw):events.append('rebuild');return s,NS(),{'expected_charge_change_e':1}
            def minimize(*a,**kw):events.append('minimize');return min_s,{'RMS_force_kcal_mol_A':.01}
            with patch('anionize_protein.protonation.audit',side_effect=audit), \
                 patch('anionize_protein.native_states.apply_native_states',side_effect=apply), \
                 patch('anionize_protein.native_states.supported_native_contexts',return_value={'HIP':['internal']}), \
                 patch('anionize_protein.workflow.inspect_structure',return_value=info), \
                 patch('anionize_protein.workflow._minimize',side_effect=minimize), \
                 patch('anionize_protein.workflow._reference_positions',return_value=[]):
                result,record=_protonate(s,Path(tmp)/'audit',cfg,{},previous={'proposed_native_states':{'1':'HIP'}})
            self.assertIs(result,min_s)
            self.assertEqual(events,['audit','rebuild','minimize','audit'])
            self.assertEqual(record['state_changes']['expected_charge_change_e'],1)
            self.assertEqual(record['history']['proposed_native_states'],{})


if __name__=='__main__':unittest.main()
