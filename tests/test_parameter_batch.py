import hashlib,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from anionize_protein.parameter_batch import template_state, collect

class BatchTests(unittest.TestCase):
 def test_missing_fit_is_not_validated(self):
  with tempfile.TemporaryDirectory() as d:
   self.assertEqual(template_state(Path(d),'LSN')['status'],'awaiting_QM_RESP_validation')
 def test_incomplete_library_without_marker_is_rejected(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'parameters').mkdir();(p/'parameters/LSN.lib').write_text('incomplete')
   r=template_state(p,'LSN');self.assertEqual(r['status'],'incomplete_or_invalid');self.assertIn('marker',r['reason'])
 def test_collect_marks_templates_without_a_fit_and_flags_unmarked_libraries(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'parameters').mkdir();lib=p/'parameters/LSU.lib';lib.write_text('library without a fit marker')
   manifest=dict(schema=1,templates=[dict(name='LSU',status='awaiting_QM_RESP_validation'),dict(name='LSN',status='awaiting_QM_RESP_validation')])
   (p/'parameters/manifest.json').write_text(json.dumps(manifest))
   r=collect(p);states={t['name']:t['status'] for t in r['templates']}
   self.assertEqual(states,{'LSU':'incomplete_or_invalid','LSN':'awaiting_QM_RESP_validation'})
