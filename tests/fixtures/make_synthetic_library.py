"""Build the SYNTHETIC residue library used only by software tests.

The charges are NOT fitted and must never be used for simulations. Retained
atoms keep their Amber ff14SB charges and the succinyl atoms take Asn/Asp-like
values; the residue net charge is then restored to its integer value by a
uniform shift. This exercises topology, mutation, parameter assignment,
protonation and export code without Gaussian or RESP.

Needs RDKit and AmberTools (tleap). Usage:
    AMBERHOME=/path/to/amber python make_synthetic_library.py OUTPUT_DIR
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from anionize_protein import models
from anionize_protein.catalog import templates
from anionize_protein.resp import rename_off_unit

CHARGES = {'S1': 0.5973, 'S2': -0.5679, 'S3': -0.0, 'S4': -0.0, 'S5': 0.7994, 'S6': -0.8014, 'S7': -0.8014}
AMIDE = {'N': -0.4157, 'H': 0.2719}


def synthetic_charges(mapping):
    atoms = mapping['atoms']
    central = [a for a in atoms if a['central']]
    q = {a['index']: a['initial_template_charge_e'] for a in atoms}
    for a in central:
        prefix = a['name'][0]
        if a['name'][:1] in 'ST' and a['name'][1:].isdigit() and a['name'] not in ('SG',):
            q[a['index']] = CHARGES['S' + a['name'][1:]]
    for a in central:
        if a['amber_type'] == 'N' and a['name'] in ('N', 'NZ'):
            q[a['index']] = AMIDE['N']
    # The retained amide hydrogen of an acylated nitrogen.
    nitrogens = {a['index'] for a in central if a['amber_type'] == 'N' and a['name'] in ('N', 'NZ')}
    for i, j in mapping['bonds']:
        for n, h in ((i, j), (j, i)):
            if n in nitrogens and atoms[h - 1]['atomic_number'] == 1 and atoms[h - 1]['central']:
                q[h] = AMIDE['H']
    total = sum(q[a['index']] for a in central)
    shift = (mapping['formal_charge'] - total) / len(central)
    for a in central:
        q[a['index']] += shift
    return q


def build_unit(name, mapping, q, out, conformer):
    from rdkit import Chem
    central = [a for a in mapping['atoms'] if a['central']]
    ids = {a['index']: i + 1 for i, a in enumerate(central)}
    xyz = Chem.MolFromMolFile(str(conformer), removeHs=False).GetConformer().GetPositions()
    positions = {a['index']: [float(v) for v in xyz[a['index'] - 1]] for a in central}
    mol = f'@<TRIPOS>MOLECULE\n{name}\n{len(central)} 0 1 0 0\nSMALL\nUSER_CHARGES\n\n@<TRIPOS>ATOM\n'
    for a in central:
        x = positions[a['index']]
        mol += f"{ids[a['index']]} {a['name']} {x[0]:.4f} {x[1]:.4f} {x[2]:.4f} {a['amber_type']} 1 {name} {q[a['index']]:.8f}\n"
    bonds = [(ids[a], ids[b], o) for (a, b), o in zip(mapping['bonds'], mapping['bond_orders']) if a in ids and b in ids]
    mol = mol.replace(f'{len(central)} 0 1 0 0', f'{len(central)} {len(bonds)} 1 0 0')
    mol += '@<TRIPOS>BOND\n' + ''.join(f'{i} {a} {b} {"ar" if o == 1.5 else int(o)}\n' for i, (a, b, o) in enumerate(bonds, 1))
    mol += f'@<TRIPOS>SUBSTRUCTURE\n1 {name} 1 RESIDUE 0 A {name} 0 ROOT\n'
    (out / f'{name}.mol2').write_text(mol)
    head = 'null' if mapping['context'] == 'n_terminal' else 'u.1.N'
    tail = 'null' if mapping['context'] == 'c_terminal' else 'u.1.C'
    text = f'source leaprc.protein.ff14SB\nu = loadmol2 {out}/{name}.mol2\nset u head {head}\nset u tail {tail}\nset u.1 connect0 {head}\nset u.1 connect1 {tail}\n'
    if mapping['parent'] == 'CYX':
        text += 'set u.1 connect2 u.1.SG\n'
    text += f'saveoff u {out}/{name}.lib\nquit\n'
    (out / 'tleap.in').write_text(text)
    subprocess.run(['tleap', '-f', 'tleap.in'], cwd=out, check=True, capture_output=True)
    lib = out / f'{name}.lib'
    lib.write_text(rename_off_unit(lib.read_text(), 'u', name))
    return lib


def main(destination):
    destination = Path(destination)
    destination.mkdir(parents=True)
    amberhome = Path(os.environ['AMBERHOME'])
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        models.prepare(tmp, amberhome=amberhome)
        for spec in templates():
            name = spec['name']
            mapping = json.loads((Path(tmp) / name / 'atom_mapping.json').read_text())
            work = Path(tmp) / f'build_{name}'
            work.mkdir()
            lib = build_unit(name, mapping, synthetic_charges(mapping), work, Path(tmp) / name / 'alpha' / 'initial.mol')
            shutil.copy2(lib, destination / f'{name}.lib')
            rows.append(dict(spec, status='validated',
                             library_sha256=hashlib.sha256((destination / f'{name}.lib').read_bytes()).hexdigest()))
    (destination / 'manifest.json').write_text(json.dumps(
        dict(schema=1, forcefield='ff14SB-compatible', fixed_introduced_carboxylate=True,
             synthetic_test_library=True, templates=rows), indent=2) + '\n')
    (destination / 'README.md').write_text(
        '# SYNTHETIC test library\n\nCharges are placeholders (retained Amber charges plus Asn/Asp-like values, '
        'shifted to the integer net charge). They are not fitted and must never be used for simulations.\n'
        'Regenerate with make_synthetic_library.py.\n')


if __name__ == '__main__':
    main(sys.argv[1])
