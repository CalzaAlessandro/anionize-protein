import tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from anionize_protein.parameter_serial import run_serial
from anionize_protein.cli import main

class SerialExecution(unittest.TestCase):
 def test_parameterization_runs_sequentially_without_scheduler(self):
  with tempfile.TemporaryDirectory() as d:
   calls=[]
   with patch('anionize_protein.parameter_jobs.worker',side_effect=lambda p,n:calls.append(n)),patch('anionize_protein.parameter_batch.collect',return_value={'templates':[]}),patch('subprocess.run',side_effect=AssertionError('Scheduler/external process unexpectedly called')):
    result=run_serial(Path(d),['ALZ','ARZ'])
   self.assertEqual(calls,['ALZ','ARZ']);self.assertEqual(result['completed'],calls)
 def test_invalid_or_reused_requests_do_not_start_calculations(self):
  for names in (['ALZ','ALZ'],['ZZZ'],['ASC']):
   with patch('anionize_protein.parameter_jobs.worker') as worker:
    with self.assertRaises(ValueError):run_serial(Path('.'),names)
    worker.assert_not_called()
 def test_serial_parameterization_cli_does_not_require_apbs_or_slurm(self):
  with patch('anionize_protein.parameter_serial.run_serial',return_value={'completed':['ALZ']} ) as run:
   self.assertEqual(main(['parameterize','--project','example','--names','ALZ']),0)
   run.assert_called_once_with(Path('example'),['ALZ'])
