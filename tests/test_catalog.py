import unittest
from anionize_protein.catalog import templates,resolve,by_name,TERMINALS
class Catalog(unittest.TestCase):
 def test_states(self):
  specs=templates();self.assertEqual(len(specs),28);self.assertEqual(len({x['name'] for x in specs}),28)
  self.assertEqual(sum(s['parent']=='LYS' for s in specs),5)
  self.assertEqual({s['parent'] for s in specs if s['parent']!='LYS'},set(TERMINALS)-{'LYS'})
  self.assertEqual(resolve('LYS','internal',{'side'})['name'],'LSU')
  self.assertEqual(resolve('LYS','n_terminal',{'side'})['name'],'LSN')
  self.assertEqual(resolve('LYS','c_terminal',{'side'})['name'],'LSC')
  self.assertEqual(resolve('LYS','n_terminal',{'terminal'})['name'],'LYZ')
  self.assertEqual(resolve('LYS','n_terminal',{'side','terminal'})['name'],'LSB')
  self.assertEqual(resolve('ALA','n_terminal',{'terminal'})['name'],'ALZ')
  self.assertEqual(resolve('PRO','n_terminal',{'terminal'})['name'],'PRZ')
 def test_each_modified_amine_lowers_the_charge_by_two(self):
  # An ammonium (+1) becomes a succinyl carboxylate (-1); every other group is unchanged.
  self.assertEqual(resolve('LYS','internal',{'side'})['formal_charge'],-1)
  self.assertEqual(resolve('LYS','c_terminal',{'side'})['formal_charge'],-2)
  self.assertEqual(resolve('LYS','n_terminal',{'terminal'})['formal_charge'],0-1+1)   # side +1, amide terminus -1
  self.assertEqual(resolve('LYS','n_terminal',{'side','terminal'})['formal_charge'],-2)
  self.assertEqual(resolve('ALA','n_terminal',{'terminal'})['formal_charge'],-1)
  self.assertEqual(resolve('HIP','n_terminal',{'terminal'})['formal_charge'],0)
  self.assertEqual(resolve('ASP','n_terminal',{'terminal'})['formal_charge'],-2)
  self.assertEqual(resolve('ARG','n_terminal',{'terminal'})['formal_charge'],0)
  self.assertEqual(resolve('CYM','n_terminal',{'terminal'})['formal_charge'],-2)
 def test_context_and_source_unit(self):
  self.assertEqual(by_name('LSC')['source_unit'],'CLYS')
  self.assertEqual(by_name('LSN')['source_unit'],'NLYS')
  self.assertEqual(by_name('LSU')['source_unit'],'LYS')
  self.assertTrue(by_name('CXZ')['disulfide'])
  self.assertFalse(by_name('LSU')['disulfide'])
 def test_unsupported(self):
  with self.assertRaises(ValueError):resolve('ALA','internal',{'side'})
  with self.assertRaises(ValueError):resolve('LEU','both_terminal',{'terminal'})
  with self.assertRaises(ValueError):resolve('LEU','c_terminal',{'terminal'})
  with self.assertRaises(ValueError):resolve('ASP','internal',{'side'})
if __name__=='__main__':unittest.main()
