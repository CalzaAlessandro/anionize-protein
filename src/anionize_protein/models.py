"""Build exact capped chemical models of succinylated residues from the user's installed Amber templates."""
import json,os,hashlib
from pathlib import Path
import numpy as np
from .catalog import templates
from .off import read_units

# Succinyl fragment attached to a reacted amine nitrogen: label, ff14SB atom type,
# atomic number, atom it is bonded to. Hydrogens follow as (suffix, parent label).
SUCCINYL_HEAVY=[('1','C',6,'N'),('2','O',8,'1'),('3','CT',6,'1'),('4','CT',6,'3'),('5','C',6,'4'),('6','O2',8,'5'),('7','O2',8,'5')]
SUCCINYL_HYDROGEN=[('31','3'),('32','3'),('41','4'),('42','4')]

# Torsions of the introduced chain, frozen trans in the gas-phase RESP optimisation. A free optimisation folds the
# carboxylate onto the amide N-H or the backbone N-H (O...H 1.8-2.0 A), and that gas-phase hydrogen bond leaks into the
# fitted charges (amide H 0.43 instead of 0.27 e). In water the contact does not exist; freezing gave the same charges as
# PCM-water geometries and a lower ESP error (ANION_PARAM_AUDIT_20261212).
CHAIN_TORSIONS=[('CB','CG','CD','CE'),('CG','CD','CE','NZ'),('CD','CE','NZ','S1'),('CE','NZ','S1','S3'),('NZ','S1','S3','S4'),('S1','S3','S4','S5'),
                ('CA','N','T1','T3'),('N','T1','T3','T4'),('T1','T3','T4','T5')]

def chain_torsions(atoms):
 """1-based atom-index quadruples of the introduced succinyl chain present in this capped model."""
 central={a['name']:i+1 for i,a in enumerate(atoms) if a['central']}
 return [[central[n] for n in quad] for quad in CHAIN_TORSIONS if all(n in central for n in quad)]

def acylation_atom_types(atoms,nitrogen):
 # The reacted ammonium nitrogen now forms a neutral amide; the retained hydrogen
 # keeps the ff14SB amide H type, and the new carbonyl uses the Asn/Gln C and O types.
 if atoms[nitrogen]['atomic_number']!=7:
  raise ValueError('Acylation requires a nitrogen')
 atoms[nitrogen]['amber_type']='N'

def build(spec,units):
 from rdkit import Chem
 from rdkit.Chem import rdDetermineBonds
 atoms=[];edges=[];positions=[]
 def fragment(unit,residue,label,central=False):
  source=units[unit];offset=len(atoms);lut={}
  for i,row in enumerate(source['atoms']):
   lut[row['name']]=offset+i
   atoms.append(dict(row,residue=residue,residue_index=label,central=central));positions.append(source['positions'][i])
  edges.extend((a+offset,b+offset) for a,b in source['bonds'])
  return lut
 name=spec['name'];context=spec['context'];parent=spec['parent']
 # A CYX model includes an explicitly disulfide-linked native capped Cys partner.
 unit=spec['source_unit'];special_thiolate=unit not in units and parent=='CYM'
 if special_thiolate:unit={'n_terminal':'N','c_terminal':'C','internal':''}[context]+'CYS'
 if unit not in units:raise ValueError('Missing Amber unit '+unit)
 central=fragment(unit,name,2,True);fixed=[]
 if context!='n_terminal':
  cap=fragment('ACE','ACE',1);edges.append((cap['C'],central['N']));fixed.extend(cap.values())
 if context!='c_terminal':
  cap=fragment('NME','NME',3);edges.append((central['C'],cap['N']));fixed.extend(cap.values())
 if parent=='CYX':
  partner=fragment('CYX','CYX',5);a=fragment('ACE','ACE',4);b=fragment('NME','NME',6)
  edges.extend([(a['C'],partner['N']),(partner['C'],b['N']),(central['SG'],partner['SG'])]);fixed.extend(partner.values());fixed.extend(a.values());fixed.extend(b.values())
 remove=set()
 if special_thiolate:
  remove.add(central['HG'])
  for aname in ('CB','SG'):
   native_a=next(a for a in units['CYM']['atoms'] if a['name']==aname)
   atoms[central[aname]]['amber_type']=native_a['amber_type']
   atoms[central[aname]]['initial_template_charge_e']=native_a['initial_template_charge_e']
 def modify(nitrogen,prefix):
  n=central[nitrogen];hydrogens=sorted((atoms[j]['name'],j) for a_,b_ in edges for i,j in ((a_,b_),(b_,a_)) if i==n and atoms[j]['atomic_number']==1)
  # A primary amine keeps one hydrogen (the amide N-H); a secondary one (proline) keeps none.
  kept=0 if parent=='PRO' else 1
  if len(hydrogens)<kept+1:raise ValueError('Amine has too few hydrogens to acylate: '+nitrogen)
  for hname,j in hydrogens[kept:]:remove.add(j)
  for hname,j in hydrogens[:kept]:atoms[j]['amber_type']='H'
  acylation_atom_types(atoms,n)
  # ff14SB has no bond or angle terms between the lysine side-chain type C8 and an amide
  # nitrogen, so an acylated lysine chain takes CT, as an N-acyl lysine does in Amber.
  if nitrogen=='NZ':
    for cname in ('CB','CG','CD','CE'):
      if atoms[central[cname]]['amber_type']=='C8':atoms[central[cname]]['amber_type']='ZC' if cname=='CE' else 'CT'
  # Hydrogens on a carbon bonded to the reacted nitrogen lose the HP type of a charged
  # neighbour and take H1, the type used for a carbon bearing one electron-withdrawing group.
  for c in [j for a_,b_ in edges for i,j in ((a_,b_),(b_,a_)) if i==n and atoms[j]['atomic_number']==6]:
   for a_,b_ in edges:
    for i,j in ((a_,b_),(b_,a_)):
     if i==c and atoms[j]['atomic_number']==1 and atoms[j]['amber_type']=='HP':atoms[j]['amber_type']='H1'
  index={}
  for label,atype,z,parent_label in SUCCINYL_HEAVY:
   idx=len(atoms);index[label]=idx;an=f'{prefix}{label}'
   atoms.append(dict(name=an,amber_type=atype,atomic_number=z,initial_template_charge_e=0.,residue=name,residue_index=2,central=True));positions.append([0.,0.,0.])
   edges.append((n if parent_label=='N' else index[parent_label],idx))
  for suffix,parent_label in SUCCINYL_HYDROGEN:
   hi=len(atoms)
   atoms.append(dict(name=f'H{prefix}{suffix}',amber_type='HC',atomic_number=1,initial_template_charge_e=0.,residue=name,residue_index=2,central=True));positions.append([0.,0.,0.]);edges.append((index[parent_label],hi))
 for group in spec['modified_groups']:
  if group=='side':modify('NZ','S')
  else:modify('N','T')
 keep=[i for i in range(len(atoms)) if i not in remove];renumber={old:new for new,old in enumerate(keep)}
 atoms=[atoms[i] for i in keep];edges=[(renumber[a],renumber[b]) for a,b in edges if a in renumber and b in renumber];positions=np.array([positions[i] for i in keep]);central={k:renumber[v] for k,v in central.items() if v in renumber};fixed=[renumber[i] for i in fixed]
 rw=Chem.RWMol()
 for a in atoms:rw.AddAtom(Chem.Atom(a['atomic_number']))
 for a,b in edges:rw.AddBond(a,b,Chem.BondType.SINGLE)
 mol=rw.GetMol();conf=Chem.Conformer(len(atoms))
 for i,x in enumerate(positions):conf.SetAtomPosition(i,x)
 mol.AddConformer(conf)
 rdDetermineBonds.DetermineBondOrders(mol,charge=spec['formal_charge'],allowChargedFragments=True,embedChiral=False)
 mol.UpdatePropertyCache(strict=False)
 Chem.SanitizeMol(mol)
 # Preserve all inherited alpha/beta stereochemistry from Amber's exact geometry.
 # Only centers whose neighbors already have known coordinates are assigned here.
 Chem.AssignAtomChiralTagsFromStructure(mol)
 for a in mol.GetAtoms():
  if not atoms[a.GetIdx()]['name'] in ('CA','CB'):a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
 Chem.AssignStereochemistry(mol,cleanIt=True,force=True)
 expected={i:a.GetProp('_CIPCode') for i,a in enumerate(mol.GetAtoms()) if a.HasProp('_CIPCode')}
 Chem.SanitizeMol(mol)
 if Chem.GetFormalCharge(mol)!=spec['formal_charge']:raise ValueError('Incorrect model formal charge')
 if abs(sum(atoms[i]['initial_template_charge_e'] for i in fixed))>2e-5:raise ValueError('Caps/partner are not charge neutral')
 for i,a in enumerate(atoms):a['index']=i+1
 phi=[]
 if context!='n_terminal':
  ace=next(i for i,a in enumerate(atoms) if a['residue_index']==1 and a['name']=='C');phi.append([ace,central['N'],central['CA'],central['C']])
 else:
  nme=next(i for i,a in enumerate(atoms) if a['residue']=='NME' and a['name']=='N');phi.append([central['N'],central['CA'],central['C'],nme])
 mapping=dict(**spec,atoms=atoms,bonds=[[a+1,b+1] for a,b in edges],bond_orders=[mol.GetBondBetweenAtoms(a,b).GetBondTypeAsDouble() for a,b in edges],caps=[[i+1 for i in fixed]],central_atoms=[i+1 for i,a in enumerate(atoms) if a['central']],chirality_CIP={str(i+1):x for i,x in expected.items()},torsions=[[v+1 for v in t] for t in phi],chain_torsions=chain_torsions(atoms),charge=spec['formal_charge'],multiplicity=1,source_note='Amber installed residue types and native atoms; ACE/NME or explicit neutral disulfide partner fixed during RESP')
 return mol,mapping

def prepare(output,amberhome=None,names=None):
 from rdkit import Chem
 from rdkit.Chem import AllChem,rdMolTransforms
 amberhome=Path(amberhome or os.environ['AMBERHOME']);lib=amberhome/'dat/leap/lib';units={}
 sources={}
 for filename in ('amino12.lib','aminont12.lib','aminoct12.lib'):
  path=lib/filename;units.update(read_units(path));sources[filename]=hashlib.sha256(path.read_bytes()).hexdigest()
 output=Path(output);output.mkdir(parents=True,exist_ok=True);records=[]
 generation_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
 for spec in templates():
  name=spec['name']
  if names and name not in names:continue
  dest=output/name
  if dest.exists():
   if (dest/'atom_mapping.json').exists() and json.loads((dest/'atom_mapping.json').read_text()).get('generation_sha256')==generation_sha and all((dest/c/'opt_esp.gjf').exists() for c in ('alpha','extended')):
    old=json.loads((dest/'atom_mapping.json').read_text());records.append(dict(name=name,atoms=len(old['atoms']),charge=old['formal_charge']));continue
   failed=output.parent/'model_failures';failed.mkdir(exist_ok=True);index=1
   while (failed/f'{name}_{index:03d}').exists():index+=1
   dest.rename(failed/f'{name}_{index:03d}')
  mol,mapping=build(spec,units);mapping['source_library_sha256']=sources;mapping['generation_sha256']=generation_sha;dest.mkdir()
  for j,label in enumerate(('alpha','extended')):
   m=Chem.Mol(mol);m.RemoveAllConformers();params=AllChem.ETKDGv3();params.randomSeed=27411+j;params.enforceChirality=True
   if AllChem.EmbedMolecule(m,params)!=0:raise ValueError('Embedding failed '+name)
   if AllChem.MMFFHasAllMoleculeParams(m):AllChem.MMFFOptimizeMolecule(m,mmffVariant='MMFF94s',maxIters=2000);method='MMFF94s'
   else:AllChem.UFFOptimizeMolecule(m,maxIters=2000);method='UFF'
   target=(-45. if spec['context']=='n_terminal' else -60.) if j==0 else 135.
   for t in mapping['torsions']:rdMolTransforms.SetDihedralDeg(m.GetConformer(),*(i-1 for i in t),target)
   for t in mapping['chain_torsions']:rdMolTransforms.SetDihedralDeg(m.GetConformer(),*(i-1 for i in t),180.)
   Chem.AssignStereochemistryFrom3D(m)
   for i,expected in mapping['chirality_CIP'].items():
    atom=m.GetAtomWithIdx(int(i)-1)
    if not atom.HasProp('_CIPCode') or atom.GetProp('_CIPCode')!=expected:raise ValueError('Stereochemistry changed '+name)
   xyz=np.array(m.GetConformer().GetPositions());folder=dest/label;folder.mkdir();Chem.MolToMolFile(m,str(folder/'initial.mol'))
   for i,(a,b) in enumerate(mapping['bonds']):
    d=np.linalg.norm(xyz[a-1]-xyz[b-1]);limit=2.3 if 16 in (mapping['atoms'][a-1]['atomic_number'],mapping['atoms'][b-1]['atomic_number']) else 1.9
    if not .7<d<limit:raise ValueError(f'Bad starting bond {name} {a} {b}: {d}')
   zwitterion=spec['formal_charge']==0
   if zwitterion:
    # Zwitterions (q = 0) collapse into intramolecular salt bridges in vacuum HF/6-31G(d).
    # Optimize the geometry in PCM water, then evaluate the standard gas-phase MK ESP on it.
    route='#p HF/6-31G(d) SCRF=(PCM,Solvent=Water) Opt=(ModRedundant,CalcFC,MaxCycles=250) SCF=(Tight,XQC) NoSymm'
   else:
    route='#p HF/6-31G(d) Opt=(ModRedundant,CalcFC,MaxCycles=250) SCF=(Tight,XQC) NoSymm Pop=MK IOp(6/33=2,6/42=6)'
   text=f'%chk=state.chk\n%mem=12GB\n%nprocshared=16\n{route}\n\n{name} {label} capped model\n\n{spec["formal_charge"]} 1\n'
   text+=''.join(f'{a["atomic_number"]} {x[0]:.9f} {x[1]:.9f} {x[2]:.9f}\n' for a,x in zip(mapping['atoms'],xyz))
   constraints=''.join('D '+' '.join(map(str,t))+' F\n' for t in mapping['torsions']+mapping['chain_torsions'])
   # Preserve the specified protonation state during geometry optimization.
   for atom in m.GetAtoms():
    if atom.GetAtomicNum() in (7,8,16):
     for neighbor in atom.GetNeighbors():
      if neighbor.GetAtomicNum()==1:constraints+=f'B {atom.GetIdx()+1} {neighbor.GetIdx()+1} F\n'
   text+='\n'+constraints+'\n'
   if zwitterion:
    text+=(f'--Link1--\n%chk=state.chk\n%mem=12GB\n%nprocshared=16\n'
           f'#p HF/6-31G(d) Geom=Check Guess=Read SCF=(Tight,XQC) NoSymm Pop=MK IOp(6/33=2,6/42=6)\n\n'
           f'{name} {label} gas-phase MK ESP on PCM geometry\n\n{spec["formal_charge"]} 1\n\n')
   (folder/'opt_esp.gjf').write_text(text)
   (folder/'initial_geometry.json').write_text(json.dumps(dict(method=method,formal_charge=spec['formal_charge'],frozen_angle_deg=target,frozen_chain_torsions=len(mapping['chain_torsions']),pcm_geometry_opt=zwitterion,production_forcefield=False),indent=2))
  (dest/'atom_mapping.json').write_text(json.dumps(mapping,indent=2)+'\n');records.append(dict(name=name,atoms=len(mapping['atoms']),charge=spec['formal_charge']))
 (output/'models.json').write_text(json.dumps(records,indent=2)+'\n');return records
