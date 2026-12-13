"""Orientation-independent ranking of the remaining free amines.

Each amine samples its own lattice, built in axes attached to the group (the
nitrogen, the carbon it is bonded to, and one further atom that fixes the plane).
Rotating or translating the protein therefore leaves every sample point, and the
resulting order, unchanged. A point counts with a weight between 0 and 1 that
falls smoothly across the sphere edge and across each atom's contact distance, so
a small coordinate change moves a score a small amount.

The score of a group is minus the natural logarithm of its accessible volume in
cubic angstroms: the most open amine has the lowest score and is modified first.
Sites whose scores agree within a tolerance are ordered by residue ordinal and
group name, never by the text of an identifier.

The criterion is accessibility alone. Published work on acylation of lysine
residues by anhydrides and activated esters finds reactivity to track solvent
accessibility, modulated by microenvironment and pKa in ways that are not
captured by a single predictor (see the README, "How sites are chosen").
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import io
import math
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree

from . import catalog

SITE_RULE = 'accessible-volume-v1'
TOLERANCE = 1e-6       # Only exact symmetry copies fall inside; platform noise does not.
WINDOW_A = 0.25        # Half width of the smooth sphere edge and contact transition.


@dataclass(frozen=True)
class SiteSamples:
    """Accessible sample points of all groups.

    ``indices`` maps each group to its rows in ``points``; ``weights`` is the
    accessibility of each point, between 0 and 1.
    """

    points: np.ndarray
    indices: dict[str, np.ndarray]
    weights: np.ndarray


@dataclass(frozen=True)
class SiteRank:
    candidate_id: str
    score: float
    accessible_volume_A3: float
    accessible_points: int


def _smooth(x, half):
    """0 for x <= -half, 1 for x >= half, cubic in between."""
    t = np.clip((np.asarray(x) + half) / (2 * half), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def _positive(value, name):
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f'{name} must be finite and positive')


def sample_sites(coordinates, lj_radii_A, groups, probe_radius_A, *, spacing_A=1.0,
                 sphere_radius_A=5.0, window_A=WINDOW_A, tree=None):
    """Sample every group on a lattice fixed to its own frame.

    ``groups`` maps an identifier to ``(anchor, nitrogen, plane)`` atom indices. The
    lattice is centred on the nitrogen, with its first axis along anchor to nitrogen
    and its second in the plane of the three atoms.
    """
    xyz = np.asarray(coordinates, float)
    radii = np.asarray(lj_radii_A, float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all() or radii.shape != (len(xyz),):
        raise ValueError('coordinates must be a finite N by 3 array with one radius per atom')
    if np.any(radii < 0) or not np.isfinite(radii).all() or not math.isfinite(probe_radius_A) or probe_radius_A < 0:
        raise ValueError('radii and probe radius must be finite and nonnegative')
    for value, name in ((spacing_A, 'spacing'), (sphere_radius_A, 'sphere radius'), (window_A, 'window')):
        _positive(value, name)
    contact = radii + probe_radius_A
    tree = cKDTree(xyz) if tree is None else tree
    reach = float(contact.max()) + window_A if len(contact) else window_A
    extent = sphere_radius_A + window_A
    n = int(math.ceil(extent / spacing_A))
    if (2 * n + 1) ** 3 > 50_000_000:
        raise ValueError('Candidate sphere exceeds the sample limit')
    axes = np.arange(-n, n + 1) * spacing_A
    base = np.stack(np.meshgrid(axes, axes, axes, indexing='ij'), axis=-1).reshape(-1, 3)
    base_weight = _smooth(sphere_radius_A - np.linalg.norm(base, axis=1), window_A)
    sphere_keep = base_weight > 0
    base = base[sphere_keep]
    base_weight = base_weight[sphere_keep]
    pieces, weights, indices, offset = [], [], {}, 0
    for candidate_id, (anchor, nitrogen, plane) in groups.items():
        center = xyz[nitrogen]
        axis = center - xyz[anchor]
        axis_norm = float(np.linalg.norm(axis))
        if not math.isfinite(axis_norm) or axis_norm <= 1e-12:
            raise ValueError(f'Degenerate amine geometry for {candidate_id}')
        axis = axis / axis_norm
        side = xyz[plane] - xyz[anchor]
        side = side - axis * (side @ axis)
        side_norm = float(np.linalg.norm(side))
        if not math.isfinite(side_norm) or side_norm <= 1e-12:
            raise ValueError(f'Degenerate amine geometry for {candidate_id}')
        side = side / side_norm
        frame = np.array([axis, side, np.cross(axis, side)])
        points = center + base @ frame
        weight = base_weight
        pairs = cKDTree(points).sparse_distance_matrix(tree, reach, output_type='ndarray')
        factor = _smooth(pairs['v'] - contact[pairs['j']], window_A)
        blocked = np.bincount(pairs['i'][factor == 0], minlength=len(points)) > 0
        live = factor > 0
        log_factor = np.bincount(pairs['i'][live], weights=np.log(factor[live]), minlength=len(points))
        weight = np.where(blocked, 0.0, weight * np.exp(log_factor))
        keep = weight > 0
        pieces.append(points[keep])
        weights.append(weight[keep])
        indices[candidate_id] = np.arange(offset, offset + int(keep.sum()))
        offset += int(keep.sum())
    points = np.concatenate(pieces) if pieces else np.empty((0, 3))
    weight = np.concatenate(weights) if weights else np.empty(0)
    return SiteSamples(points, indices, weight)


def rank_sites(samples, *, spacing_A=1.0):
    """Return ``(rows, unavailable)``; rows are not yet ordered."""
    rows, unavailable = [], []
    for candidate_id, index in samples.indices.items():
        if not len(index):
            unavailable.append(candidate_id)
            continue
        volume = float(samples.weights[index].sum()) * spacing_A ** 3
        rows.append(SiteRank(candidate_id, -math.log(volume), volume, int(len(index))))
    return rows, sorted(unavailable)


def site_key(candidate):
    return candidate.residue_ordinal, candidate.group


def order_sites(rows, candidates, tolerance=TOLERANCE):
    """Order by score; sites within ``tolerance`` of the best go by residue ordinal and group.

    Returns ``(ordered rows, ids of the tied sites in key order)``.
    """
    if not rows:
        return [], []
    keys = {candidate.candidate_id: site_key(candidate) for candidate in candidates}
    ordered = sorted(rows, key=lambda row: (row.score, keys[row.candidate_id]))
    tied = sorted((row for row in ordered if row.score <= ordered[0].score + tolerance),
                  key=lambda row: keys[row.candidate_id])
    winner = tied[0]
    ordered = [winner] + [row for row in ordered if row is not winner]
    return ordered, [row.candidate_id for row in tied]


SITE_ORDER_COLUMNS = ('step', 'candidate_id', 'chain', 'residue', 'residue_name', 'group',
                      'score', 'gap_to_next', 'tied_sites', 'replayed')


def render_site_order(records):
    """CSV text for committed steps; ``records`` are the per-step ``selection`` dictionaries."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator='\n')
    writer.writerow(SITE_ORDER_COLUMNS)
    for record in records:
        writer.writerow([record['step'], record['candidate_id'], record['chain'], record['residue'],
                         record['residue_name'], record['group'],
                         '' if record['score'] is None else f"{record['score']:.6f}",
                         '' if record['gap_to_next'] is None else f"{record['gap_to_next']:.6f}",
                         '' if record['tied_sites'] is None else record['tied_sites'],
                         'yes' if record['replayed'] else 'no'])
    return buffer.getvalue()


_CANONICAL_ID_RE = re.compile(r'^r\d+:chain=.*:pdb=.*:group=(side|terminal)$')
_PDB_NUM_RE = re.compile(r'^-?\d+[A-Za-z]?$')
_RESIDUE_TOKEN_RE = re.compile(r'^(?:([A-Za-z]{3}))?(-?\d+[A-Za-z]?)$')
_GROUPS = frozenset(('side', 'terminal'))
_KNOWN_RESNAMES = frozenset((
    'ALA', 'ARG', 'ASN', 'ASP', 'ASH', 'CYS', 'CYX', 'GLN', 'GLU', 'GLH',
    'GLY', 'HIS', 'HID', 'HIE', 'HIP', 'ILE', 'LEU', 'LYS', 'LYN', 'MET',
    'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'TYM', 'VAL',
))


def _format_site_spec(chain, resname, pdb_id, group):
    res = f'{resname}{pdb_id}' if resname else pdb_id
    parts = ([chain] if chain else []) + [res] + ([group] if group else [])
    return ':'.join(parts)


def _parse_residue_token(token, context):
    match = _RESIDUE_TOKEN_RE.match(token)
    if not match:
        raise ValueError(f'{context}: invalid residue identifier {token!r}')
    resname, pdb_id = match.groups()
    if resname is not None:
        resname = resname.upper()
    return resname, pdb_id


def _parse_human_tokens(tokens, context):
    if len(tokens) == 1:
        resname, pdb_id = _parse_residue_token(tokens[0], context)
        return None, resname, pdb_id, None
    if len(tokens) == 2:
        if tokens[1].lower() in _GROUPS:
            resname, pdb_id = _parse_residue_token(tokens[0], context)
            return None, resname, pdb_id, tokens[1].lower()
        if tokens[0].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[1]):
            return None, tokens[0].upper(), tokens[1], None
        resname, pdb_id = _parse_residue_token(tokens[1], context)
        return tokens[0], resname, pdb_id, None
    if len(tokens) == 3:
        if tokens[2].lower() in _GROUPS:
            if tokens[0].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[1]):
                return None, tokens[0].upper(), tokens[1], tokens[2].lower()
            resname, pdb_id = _parse_residue_token(tokens[1], context)
            return tokens[0], resname, pdb_id, tokens[2].lower()
        if tokens[1].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[2]):
            return tokens[0], tokens[1].upper(), tokens[2], None
        raise ValueError(f'{context}: expected CHAIN:RESIDUE[:side|terminal], got {":".join(tokens)!r}')
    if len(tokens) == 4 and tokens[1].upper() in _KNOWN_RESNAMES and _PDB_NUM_RE.match(tokens[2]) and tokens[3].lower() in _GROUPS:
        return tokens[0], tokens[1].upper(), tokens[2], tokens[3].lower()
    raise ValueError(f'{context}: invalid site specification {" ".join(tokens)!r}')


def _parse_human_spec(spec, context):
    if ':' in spec:
        tokens = [part.strip() for part in spec.split(':')]
        if any(not part for part in tokens):
            raise ValueError(f'{context}: empty field in site specification {spec!r}')
    else:
        tokens = spec.split()
    return _parse_human_tokens(tokens, context)


def _check_steps(values):
    try:
        steps = [int(value) for value in values]
    except ValueError as exc:
        raise ValueError('Site order steps must be integers') from exc
    if steps != list(range(1, len(steps) + 1)):
        raise ValueError('Site order steps must be consecutive from 1')


def read_site_order(path):
    """Read a site order from ``SITE_ORDER.csv``, a custom CSV, or a plain-text list.

    Accepted formats:

    - Saved ``SITE_ORDER.csv`` with ``step`` and ``candidate_id`` columns.
    - Custom CSV with a ``residue`` column and optional ``step``, ``chain``,
      ``residue_name``, and ``group`` (``side`` or ``terminal``) columns.
    - Plain-text file with one site per line (blank lines and ``#`` comments
      ignored), such as ``A:199``, ``A:199:side``, ``A:1:terminal``, ``LYS199``,
      ``199``, or a full ``candidate_id``.
    """
    file_path = Path(path)
    raw_text = file_path.read_text(encoding='utf-8-sig')
    content_lines = []
    for line_no, raw in enumerate(raw_text.splitlines(), 1):
        stripped = raw.split('#', 1)[0].strip()
        if stripped:
            content_lines.append((line_no, stripped))
    if not content_lines:
        if file_path.suffix.lower() == '.csv':
            raise ValueError('A site order file needs the columns step and candidate_id, or a residue column')
        raise ValueError('Site order file contains no sites')
    first_line = content_lines[0][1]
    is_csv = file_path.suffix.lower() == '.csv' or ',' in first_line
    if is_csv:
        csv_text = '\n'.join(line for _, line in content_lines) + '\n'
        reader = csv.DictReader(io.StringIO(csv_text))
        raw_fields = reader.fieldnames or []
        fields = [name.strip().lower() for name in raw_fields]
        field_set = set(fields)
        rows = [
            {key.strip().lower(): (value or '').strip() for key, value in row.items() if key is not None}
            for row in reader
        ]
        if 'candidate_id' in field_set:
            if 'step' not in field_set:
                raise ValueError('A site order file needs the columns step and candidate_id')
            _check_steps([row['step'] for row in rows])
            ids = [row['candidate_id'] for row in rows]
            if len(set(ids)) != len(ids) or not all(ids):
                raise ValueError('Site order identifiers must be nonempty and unique')
            return ids
        if 'residue' not in field_set:
            raise ValueError('A site order CSV needs either (step, candidate_id) or a residue column (e.g. chain,residue,group)')
        if not rows:
            raise ValueError('Site order file contains no sites')
        if 'step' in field_set:
            _check_steps([row['step'] for row in rows])
        specs = []
        for idx, row in enumerate(rows, 1):
            context = f'Site order row {idx}'
            residue = row.get('residue', '')
            if not residue:
                raise ValueError(f'{context}: missing residue identifier')
            chain = row.get('chain', '') or None
            group = row.get('group', '').lower() or None
            if group is not None and group not in _GROUPS:
                raise ValueError(f'{context}: group must be side or terminal, got {group!r}')
            resname, pdb_id = _parse_residue_token(residue, context)
            col_resname = row.get('residue_name', '').upper()
            if col_resname:
                if resname and resname != col_resname:
                    raise ValueError(f'{context}: residue_name {col_resname!r} conflicts with {residue!r}')
                resname = col_resname
            specs.append(_format_site_spec(chain, resname, pdb_id, group))
        if len(set(specs)) != len(specs):
            raise ValueError('Site order entries must be unique')
        return specs

    specs = []
    for line_no, text in content_lines:
        context = f'Site order line {line_no}'
        if ',' in text:
            raise ValueError(f'{context}: unexpected comma in plain-text site order (add a CSV header such as chain,residue,group)')
        if _CANONICAL_ID_RE.match(text):
            specs.append(text)
            continue
        chain, resname, pdb_id, group = _parse_human_spec(text, context)
        specs.append(_format_site_spec(chain, resname, pdb_id, group))
    if len(set(specs)) != len(specs):
        raise ValueError('Site order entries must be unique')
    return specs


def resolve_site_order(entries, topology):
    """Resolve user-supplied site specifications against ``topology`` into canonical ``candidate_id``s."""
    by_id = {candidate.candidate_id: candidate for candidate in topology.candidates}
    residues_by_ordinal = {residue.ordinal: residue for residue in topology.residues}
    resolved = []
    seen = {}
    for step, entry in enumerate(entries, 1):
        if entry in by_id:
            cid = entry
        elif _CANONICAL_ID_RE.match(entry):
            raise ValueError(f'Site order step {step}: {entry} is not an unmodified amine of the structure')
        else:
            try:
                chain, resname, pdb_id, group = _parse_human_spec(entry, f'Site order step {step}')
            except ValueError as exc:
                raise ValueError(f'Site order step {step}: {entry!r} is not an unmodified amine of the structure') from exc
            pdb_upper = pdb_id.upper()
            matches = []
            for candidate in topology.candidates:
                residue = residues_by_ordinal[candidate.residue_ordinal]
                res_id = residue.original_id if residue.original_id is not None else str(residue.ordinal)
                if res_id.upper() != pdb_upper:
                    continue
                if chain is not None and residue.chain_id != chain:
                    continue
                if group is not None and candidate.group != group:
                    continue
                matches.append((candidate, residue))
            if not matches:
                res_hits = [
                    r for r in topology.residues
                    if (r.original_id if r.original_id is not None else str(r.ordinal)).upper() == pdb_upper
                    and (chain is None or r.chain_id == chain)
                ]
                if res_hits:
                    labels = ', '.join(f'{r.chain_id}:{r.original_id or r.ordinal} ({r.canonical_name})' for r in res_hits)
                    raise ValueError(
                        f'Site order step {step}: {entry!r} matches {labels}, which has no unmodified amine'
                        + (f' for group {group!r}' if group else '')
                    )
                raise ValueError(f'Site order step {step}: {entry!r} does not match any unmodified amine of the structure')
            if len(matches) > 1:
                ordinals = {r.ordinal for _, r in matches}
                if len(ordinals) == 1:
                    r = matches[0][1]
                    raise ValueError(
                        f'Site order step {step}: {entry!r} is ambiguous on {r.chain_id}:{r.original_id or r.ordinal} '
                        f'(both side and terminal amines are unmodified); specify :side or :terminal'
                    )
                chains = ', '.join(sorted({r.chain_id for _, r in matches}))
                raise ValueError(
                    f'Site order step {step}: {entry!r} matches multiple chains ({chains}); specify the chain (e.g. {matches[0][1].chain_id}:{pdb_id})'
                )
            candidate, residue = matches[0]
            if resname is not None:
                allowed = {residue.input_name.upper(), residue.canonical_name.upper(), residue.parent.upper()}
                if resname not in allowed:
                    parent = next((t['parent'].upper() for t in catalog.templates() if t['name'].upper() == resname), None)
                    if parent != residue.parent.upper():
                        raise ValueError(
                            f'Site order step {step}: {entry!r} specifies {resname}, but '
                            f'{residue.chain_id}:{residue.original_id or residue.ordinal} is {residue.canonical_name}'
                        )
            cid = candidate.candidate_id
        if cid in seen:
            raise ValueError(f'Site order step {step}: {entry!r} duplicates site {cid} from step {seen[cid]}')
        seen[cid] = step
        resolved.append(cid)
    return resolved
