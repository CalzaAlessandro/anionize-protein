"""Site ranking: rotation invariance, continuity, numeric tie order, replay files."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from anionize_protein.site_selection import (
    SiteRank, order_sites, rank_sites, read_site_order, render_site_order, resolve_site_order, sample_sites)
from anionize_protein.topology import Candidate, ResidueState
from types import SimpleNamespace


def amine(origin, direction):
    """CD, CE and NZ of a lysine tip: CD-CE 1.52 Å, CE-NZ 1.47 Å, CD-CE-NZ 111°."""
    direction = np.asarray(direction, float) / np.linalg.norm(direction)
    helper = np.array([0., 0., 1.]) if abs(direction[2]) < .9 else np.array([1., 0., 0.])
    side = np.cross(direction, helper)
    side /= np.linalg.norm(side)
    ce = np.asarray(origin, float)
    cd = ce - 1.52 * direction
    bend = np.deg2rad(180 - 111)
    nz = ce + 1.47 * (np.cos(bend) * direction + np.sin(bend) * side)
    return np.array([cd, ce, nz])


def system():
    """Two lysine tips and a neutral obstacle."""
    xyz = np.vstack([amine([0., 0., 0.], [1, 0, 0]),
                     amine([9., 3., 1.], [0, 1, .3]),
                     [[1.5, -2.5, 1.]]])
    radii = np.array([1.9, 1.9, 1.82] * 2 + [2.0])
    groups = {'r1:side': (1, 2, 0), 'r2:side': (4, 5, 3)}
    return xyz, radii, groups


def scores(xyz, radii, groups, **options):
    samples = sample_sites(xyz, radii, groups, 1.4, **options)
    rows, unavailable = rank_sites(samples)
    return {row.candidate_id: row.score for row in rows}, unavailable


class SamplingTests(unittest.TestCase):
    def test_scores_do_not_depend_on_orientation_or_position(self):
        xyz, radii, groups = system()
        reference, _ = scores(xyz, radii, groups)
        for seed in range(4):
            rotation = Rotation.random(random_state=seed).as_matrix()
            moved = xyz @ rotation.T + np.array([13., -7., 2.])
            result, _ = scores(moved, radii, groups)
            for name, value in reference.items():
                self.assertAlmostEqual(result[name], value, places=7)

    def test_score_is_minus_the_log_of_the_accessible_volume(self):
        xyz, radii, groups = system()
        samples = sample_sites(xyz, radii, groups, 1.4)
        rows, _ = rank_sites(samples)
        for row in rows:
            self.assertAlmostEqual(row.score, -np.log(row.accessible_volume_A3), places=12)
            self.assertGreater(row.accessible_volume_A3, 0.)
        # An isolated nitrogen sees nearly the whole 5 Å sphere (524 Å3) minus its own residue.
        self.assertLess(max(row.accessible_volume_A3 for row in rows), 4 / 3 * np.pi * 5 ** 3)

    def test_a_nearby_obstacle_lowers_the_accessible_volume(self):
        xyz, radii, groups = system()
        open_scores, _ = scores(xyz, radii, groups)
        nz = xyz[2]
        wall = nz + np.array([[2.8, y, z] for y in np.arange(-2, 2.1, 1.) for z in np.arange(-2, 2.1, 1.)])
        crowded = np.vstack([xyz, wall])
        blocked, _ = scores(crowded, np.r_[radii, np.full(len(wall), 1.7)], groups)
        self.assertGreater(blocked['r1:side'], open_scores['r1:side'])
        # The wall also reaches the edge of the second sphere, but it costs the first site far more.
        self.assertLess(abs(blocked['r2:side'] - open_scores['r2:side']),
                        (blocked['r1:side'] - open_scores['r1:side']) / 5)
        ordered, _ = order_sites(rank_sites(sample_sites(crowded, np.r_[radii, np.full(len(wall), 1.7)], groups, 1.4))[0],
                                 [Candidate(f'r{i}:side', i, 'side', (0, 1, 2), {}) for i in (1, 2)])
        self.assertEqual(ordered[0].candidate_id, 'r2:side')

    def test_a_tiny_move_changes_a_score_by_a_tiny_amount(self):
        xyz, radii, groups = system()
        largest, previous = 0., None
        for shift in np.linspace(-.4, .4, 161):
            moved = xyz.copy()
            moved[-1] = [1.5 + shift * .3, -2.5 + shift, 1.]
            value, _ = scores(moved, radii, groups)
            if previous is not None:
                largest = max(largest, abs(value['r1:side'] - previous))
            previous = value['r1:side']
        self.assertLess(largest, 2e-3)

    def test_covered_group_is_unavailable_and_open_one_scores(self):
        xyz, radii, groups = system()
        wall = np.array([[x, y, z] for x in np.arange(-6, 6.1, 1.) for y in np.arange(-6, 6.1, 1.)
                         for z in np.arange(-6, 6.1, 1.) if np.linalg.norm([x, y, z] - xyz[2]) < 6.5])
        crowded = np.vstack([xyz, wall])
        extended = np.r_[radii, np.full(len(wall), 2.5)]
        ids, unavailable = scores(crowded, extended, {'r1:side': groups['r1:side']})
        self.assertEqual((ids, unavailable), ({}, ['r1:side']))
        both, unavailable = scores(xyz, radii, groups)
        self.assertEqual(sorted(both), ['r1:side', 'r2:side'])
        self.assertEqual(unavailable, [])

    def test_degenerate_frames_are_rejected(self):
        xyz, radii, _ = system()
        with self.assertRaises(ValueError):
            sample_sites(xyz, radii, {'a': (1, 1, 0)}, 1.4)
        collinear = np.array([[0., 0., 0.], [1.5, 0., 0.], [3., 0., 0.]])
        with self.assertRaises(ValueError):
            sample_sites(collinear, np.full(3, 1.7), {'a': (1, 2, 0)}, 1.4)


class OrderTests(unittest.TestCase):
    def candidates(self, *specs):
        return [Candidate(f'r{ordinal}:chain=A:pdb={ordinal}:group={group}', ordinal, group, (0, 1, 2), {})
                for ordinal, group in specs]

    def test_equal_scores_are_ordered_by_number_not_identifier_text(self):
        candidates = self.candidates((10, 'side'), (9, 'side'), (252, 'side'), (6, 'side'))
        rows = [SiteRank(c.candidate_id, -3.0 + (1e-12 if c.residue_ordinal == 9 else 0.), 1., 1) for c in candidates]
        ordered, tied = order_sites(rows, candidates)
        self.assertEqual(ordered[0].candidate_id.split(':')[0], 'r6')
        self.assertEqual([t.split(':')[0] for t in tied], ['r6', 'r9', 'r10', 'r252'])
        reverse, _ = order_sites(rows[::-1], candidates[::-1])
        self.assertEqual([r.candidate_id for r in reverse], [r.candidate_id for r in ordered])

    def test_a_clearly_better_score_wins_over_a_smaller_residue_number(self):
        candidates = self.candidates((1, 'side'), (300, 'side'))
        rows = [SiteRank(candidates[0].candidate_id, -1., 1., 1), SiteRank(candidates[1].candidate_id, -2., 1., 1)]
        ordered, tied = order_sites(rows, candidates)
        self.assertEqual(ordered[0].candidate_id, candidates[1].candidate_id)
        self.assertEqual(tied, [candidates[1].candidate_id])

    def test_side_and_terminal_groups_of_one_residue_are_ordered_by_name(self):
        candidates = self.candidates((1, 'terminal'), (1, 'side'))
        rows = [SiteRank(c.candidate_id, -2., 1., 1) for c in candidates]
        ordered, _ = order_sites(rows, candidates)
        self.assertTrue(ordered[0].candidate_id.endswith('group=side'))


class SiteOrderFileTests(unittest.TestCase):
    def record(self, step, name):
        return dict(step=step, candidate_id=name, chain='A', residue=str(step), residue_name='LYS', group='side',
                    score=-1.5, gap_to_next=None, tied_sites=1, replayed=False)

    def test_written_order_can_be_read_back(self):
        text = render_site_order([self.record(1, 'r5:chain=A:pdb=5:group=side'),
                                  self.record(2, 'r3:chain=A:pdb=3:group=side')])
        self.assertTrue(text.startswith('step,candidate_id,chain,residue,residue_name,group,score,gap_to_next,'))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'SITE_ORDER.csv'
            path.write_text(text)
            self.assertEqual(read_site_order(path), ['r5:chain=A:pdb=5:group=side', 'r3:chain=A:pdb=3:group=side'])

    def test_malformed_orders_are_rejected(self):
        bad = {'gap': 'step,candidate_id\n1,a\n3,b\n', 'repeat': 'step,candidate_id\n1,a\n2,a\n',
               'columns': 'step,site\n1,a\n', 'text': 'step,candidate_id\none,a\n',
               'bad_group': 'chain,residue,group\nA,199,backbone\n',
               'empty_csv': 'chain,residue\n',
               'conflict_name': 'chain,residue,residue_name\nA,LYS199,ASP\n'}
        with tempfile.TemporaryDirectory() as tmp:
            for name, text in bad.items():
                with self.subTest(name):
                    path = Path(tmp) / f'{name}.csv'
                    path.write_text(text)
                    with self.assertRaises(ValueError):
                        read_site_order(path)
            empty_txt = Path(tmp) / 'empty.txt'
            empty_txt.write_text('# comments only\n\n')
            with self.assertRaises(ValueError):
                read_site_order(empty_txt)
            bad_txt = Path(tmp) / 'comma.txt'
            bad_txt.write_text('A:199\nA,200\n')
            with self.assertRaises(ValueError):
                read_site_order(bad_txt)

    def test_custom_text_and_csv_orders_parse_and_resolve(self):
        def res(ordinal, name, parent, chain, pdb_id, context='internal'):
            return ResidueState(ordinal, name, name, parent, context, (), chain, 1, pdb_id, (), {}, {}, None)

        topology = SimpleNamespace(
            residues=(
                res(1, 'LYS', 'LYS', 'A', '1', 'n_terminal'),
                res(2, 'ALA', 'ALA', 'A', '10'),
                res(3, 'LYN', 'LYS', 'A', '100A'),
                res(4, 'LYS', 'LYS', 'A', '199'),
                res(5, 'LYS', 'LYS', 'B', '199'),
            ),
            candidates=(
                Candidate('r1:chain=A:pdb=1:group=side', 1, 'side', (0, 1, 2), {}),
                Candidate('r1:chain=A:pdb=1:group=terminal', 1, 'terminal', (0, 1, 2), {}),
                Candidate('r3:chain=A:pdb=100A:group=side', 3, 'side', (0, 1, 2), {}),
                Candidate('r4:chain=A:pdb=199:group=side', 4, 'side', (0, 1, 2), {}),
                Candidate('r5:chain=B:pdb=199:group=side', 5, 'side', (0, 1, 2), {}),
            ),
        )
        with tempfile.TemporaryDirectory() as tmp:
            txt = Path(tmp) / 'sites.txt'
            txt.write_text(
                '# Experimental site order\n'
                'A:LYS199  # inline comment\n'
                'LYS 100A side\n'
                'A:1:terminal\n'
                'A 1 side\n'
                'r5:chain=B:pdb=199:group=side\n'
            )
            entries = read_site_order(txt)
            self.assertEqual(resolve_site_order(entries, topology), [
                'r4:chain=A:pdb=199:group=side',
                'r3:chain=A:pdb=100A:group=side',
                'r1:chain=A:pdb=1:group=terminal',
                'r1:chain=A:pdb=1:group=side',
                'r5:chain=B:pdb=199:group=side',
            ])
            custom_csv = Path(tmp) / 'custom.csv'
            custom_csv.write_text(
                'step,chain,residue,residue_name,group\n'
                '1,A,1,LYS,terminal\n'
                '2,A,199,,\n'
                '3,,100A,LYS,side\n'
            )
            self.assertEqual(resolve_site_order(read_site_order(custom_csv), topology), [
                'r1:chain=A:pdb=1:group=terminal',
                'r4:chain=A:pdb=199:group=side',
                'r3:chain=A:pdb=100A:group=side',
            ])
            with self.assertRaisesRegex(ValueError, 'specify :side or :terminal'):
                resolve_site_order(['A:1'], topology)
            with self.assertRaisesRegex(ValueError, 'multiple chains'):
                resolve_site_order(['199:side'], topology)
            with self.assertRaisesRegex(ValueError, 'specifies ASP'):
                resolve_site_order(['A:ASP199'], topology)
            with self.assertRaisesRegex(ValueError, 'no unmodified amine'):
                resolve_site_order(['A:10'], topology)
            with self.assertRaisesRegex(ValueError, 'duplicates site'):
                resolve_site_order(['A:199', 'A:LYS199:side'], topology)


if __name__ == '__main__':
    unittest.main()
