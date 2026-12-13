"""Complete, explicit chemical states for amine succinylation.

A modified group is a primary or secondary amine turned into the amide
``-NH-C(=O)-CH2-CH2-COO-``: the Lys side chain (``side``) or the free amino
terminus of a chain (``terminal``). Each modification changes the formal
charge by -2 (an ammonium, +1, becomes a carboxylate, -1).
"""
# Amino-terminal state of each parent whose terminal amine is succinylated.
TERMINALS={'ALA':'ALZ','ARG':'ARZ','ASN':'ANZ','ASP':'ASZ','CYS':'CYZ','GLN':'GNZ','GLU':'GLZ','GLY':'GYZ','HIE':'HEZ','ILE':'ILZ','LEU':'LEZ','LYS':'LYZ','MET':'MTZ','PHE':'PHZ','PRO':'PRZ','SER':'SEZ','THR':'THZ','TRP':'TRZ','TYR':'TYZ','VAL':'VAZ','HID':'HDZ','HIP':'HPZ','CYX':'CXZ','CYM':'CMZ'}
SIDE_CHARGE={'ARG':1,'LYS':1,'HIP':1,'ASP':-1,'GLU':-1,'CYM':-1}
CHARGE_CHANGE=-2
# Lys carries the only modifiable side chain: internal, N-terminal and C-terminal contexts.
LYS_STATES=[('LSU','internal',{'side'}),('LSN','n_terminal',{'side'}),('LSC','c_terminal',{'side'}),('LYZ','n_terminal',{'terminal'}),('LSB','n_terminal',{'side','terminal'})]

def templates():
 rows=[]
 def add(name,parent,context,groups):
  native=SIDE_CHARGE.get(parent,0)+(1 if context=='n_terminal' else -1 if context=='c_terminal' else 0)
  rows.append(dict(name=name,parent=parent,context=context,modified_groups=sorted(groups),formal_charge=native+CHARGE_CHANGE*len(groups),source_unit=('N' if context=='n_terminal' else 'C' if context=='c_terminal' else '')+parent,disulfide=parent=='CYX'))
 for name,context,groups in LYS_STATES:add(name,'LYS',context,groups)
 for parent,name in TERMINALS.items():
  if parent!='LYS':add(name,parent,'n_terminal',{'terminal'})
 return rows

def resolve(parent,context,groups):
 matches=[s for s in templates() if (s['parent'],s['context'],set(s['modified_groups']))==(parent,context,set(groups))]
 if len(matches)!=1:raise ValueError(f'Unsupported chemical state: {parent} / {context} / {sorted(groups)}')
 return matches[0]

def by_name(name):
 return next(s for s in templates() if s['name']==name)
