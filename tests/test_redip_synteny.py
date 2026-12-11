"""Regression tests for fractional self-syntenic block colouring."""
import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts/rediploidisation'
sys.path.insert(0, str(SCRIPTS))
from prep_circos import (compatible_branches, index_pair_calls, pair_key,
                         summarize_block, assign_magma_branch_colors)

BRANCHES = {str(i) for i in range(1, 6)}


def call(a, b, branches):
    return {'link_gene1': a, 'link_gene2': b,
            'compatible_redip_branches': branches}


class FractionalBlockTest(unittest.TestCase):
    def summary(self, sets, min_pairs=1):
        rows = [call(f'a{i}', f'b{i}', branches) for i, branches in enumerate(sets)]
        calls = index_pair_calls(rows, BRANCHES)
        return summarize_block(calls, calls, min_pairs)

    def test_single_and_multiple_branches(self):
        for branches, expected in [('3', {'3': Fraction(1)}),
                                   ('3,4', {'3': Fraction(1, 2), '4': Fraction(1, 2)}),
                                   ('3,4,5', dict.fromkeys('345', Fraction(1, 3))),
                                   ('3,5', {'3': Fraction(1, 2), '5': Fraction(1, 2)})]:
            with self.subTest(branches=branches):
                weights, n, _, _, _, _ = self.summary([branches])
                self.assertEqual(weights, expected)
                self.assertEqual(sum(weights.values()), n)

    def test_explicit_set_precedes_range(self):
        self.assertEqual(compatible_branches({'compatible_redip_branches': '3,5',
                                              'redip_branch_range': '3-5'}, BRANCHES), {'3', '5'})
        self.assertEqual(compatible_branches({'redip_branch_range': '3-5'}, BRANCHES), {'3', '4', '5'})
        self.assertEqual(compatible_branches({'redip_branch': '3', 'oldest_possible_redip_branch': '5'}, BRANCHES), {'3', '4', '5'})
        with self.assertRaises(ValueError):
            compatible_branches({'compatible_redip_branches': '9'}, BRANCHES)

    def test_fractional_not_conservative(self):
        weights, n, _, branch, fraction, status = self.summary(['3', '3', '3,4,5', '3,4,5', '5'])
        self.assertEqual(weights, {'3': Fraction(8, 3), '4': Fraction(2, 3), '5': Fraction(5, 3)})
        self.assertEqual((n, branch, fraction, status), (5, '3', Fraction(8, 15), 'majority'))

    def test_thresholds_and_conservation(self):
        for sets, status, expected_fraction in [
            (['3'] * 6 + ['5'] * 4, 'majority', Fraction(3, 5)),
            (['3'] * 4 + ['4'] * 3 + ['5'] * 3, 'no_majority', Fraction(2, 5)),
            (['5', '5', '3', '3,4,5', '3,4,5', '3,4,5'], 'no_majority', Fraction(1, 2)),
            (['3', '5'], 'no_majority', Fraction(1, 2)),
            ([], 'no_data', Fraction(0)),
        ]:
            with self.subTest(sets=sets):
                weights, n, _, _, fraction, got = self.summary(sets)
                self.assertEqual(got, status)
                self.assertEqual(fraction, expected_fraction)
                self.assertEqual(sum(weights.values()), n)
        self.assertEqual(self.summary(['3'], min_pairs=3)[-1], 'insufficient_pairs')

    def test_unique_pairs_and_conflicts(self):
        rows = [call('a', 'b', '3,5'), call('b', 'a', '5,3'),
                call('c', 'd', '1'), call('d', 'c', '2'), call('e', 'f', '5')]
        calls = index_pair_calls(rows, BRANCHES)
        weights, n, conflicts, _, _, _ = summarize_block(
            [pair_key('a', 'b'), pair_key('a', 'b'), pair_key('c', 'd')], calls, 1)
        self.assertEqual((n, conflicts), (1, 1))
        self.assertEqual(weights, {'3': Fraction(1, 2), '5': Fraction(1, 2)})

    def test_cli_track_and_layer_isolation(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            defs = p / 'defs.tsv'
            defs.write_text(''.join(f'{i}\tA\n' for i in range(1, 6)))
            colors = assign_magma_branch_colors(defs)
            bed = p / 'chr.bed'
            bed.write_text('chrA10\t0\t1000\nchrA2\t0\t1000\n')
            hits = p / 'A_vs_A.synHits.txt.gz'
            fields = ['genome1','genome2','blkID','isAnchor','id1','id2','chr1','start1','end1','chr2','start2','end2']
            with gzip.open(hits, 'wt', newline='') as handle:
                writer = csv.writer(handle, delimiter='\t')
                writer.writerow(fields)
                for i in range(5):
                    writer.writerow(['A','A','blk1','TRUE',f'a{i}',f'b{i}','chrA2',10+i*10,15+i*10,'chrA10',100+i*10,105+i*10])
                # Reciprocal anchor, non-anchor, self-hit, and block with no calls.
                writer.writerow(['A','A','blk1','TRUE','b0','a0','chrA10',100,105,'chrA2',10,15])
                writer.writerow(['A','A','blk1','FALSE','x','y','chrA2',1,2,'chrA10',1,2])
                writer.writerow(['A','A','diagonal','TRUE','z','z','chrA2',1,2,'chrA2',1,2])
                writer.writerow(['A','A','blk2','TRUE','u','v','chrA2',200,205,'chrA10',300,305])
            links = p / 'links.tsv'
            fields = ['chr1','start1','end1','chr2','start2','end2','redip_branch','compatible_redip_branches','link_gene1','link_gene2']
            def run(layer, sets):
                with links.open('w', newline='') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(fields)
                    for i, branches in enumerate(sets):
                        writer.writerow(['chrA2',10+i*10,15+i*10,'chrA10',100+i*10,105+i*10,branches[0],branches,f'a{i}',f'b{i}'])
                    # Classified non-anchor pair: must not contribute.
                    writer.writerow(['chrA2',1,2,'chrA10',1,2,'5','5','x','y'])
                out = p / layer
                subprocess.run([sys.executable, str(SCRIPTS / 'prep_circos.py'), '--species',f'A.{layer}',
                                '--focal-species','A','--self-synteny',str(hits),'--circos-links',str(links),
                                '--chr-bed',str(bed),'--branch-definitions',str(defs),'--output-dir',str(out)], check=True)
                with (out / 'syntenic_block_redip_summary.tsv').open() as handle:
                    summary = {r['block_id']: r for r in csv.DictReader(handle, delimiter='\t')}
                return out, summary
            out, summary = run('recent', ['3','3','3,4,5','3,4,5','5'])
            self.assertEqual(set(summary), {'blk1','blk2'})
            self.assertEqual(summary['blk1']['n_anchor_pairs'], '5')
            self.assertEqual(summary['blk1']['n_classified_pairs'], '5')
            self.assertEqual(summary['blk1']['block_colour_branch'], '3')
            self.assertEqual(json.loads(summary['blk1']['branch_weights']), {'3':'8/3','4':'2/3','5':'5/3'})
            self.assertEqual(summary['blk2']['block_colour_status'], 'no_data')
            track = (out / 'complete/syntenic_blocks.track.txt').read_text()
            self.assertEqual(track.splitlines(), ['chrA2\t10\t55\tfill_color=redip_block_3',
                                                  'chrA10\t100\t145\tfill_color=redip_block_3',
                                                  'chrA2\t200\t205\tfill_color=redip_block_grey',
                                                  'chrA10\t300\t305\tfill_color=redip_block_grey'])
            for branch in ('3','5'):
                self.assertEqual((out / f'branch_specific/branch_{branch}/syntenic_blocks.track.txt').read_text(), track)
            conf = (out / 'complete/circos.conf').read_text()
            self.assertIn(f"redip_block_3 = {colors['3'].split('=')[1]}", conf)
            self.assertIn('label_size       = 80p', conf)
            self.assertIn('label_size     = 34p', conf)
            self.assertIn('size           = 16p', conf)
            self.assertIn('file = syntenic_blocks.track.txt', conf)
            link_rows = (out / 'complete/A.recent.links.tsv').read_text().splitlines()
            self.assertTrue(link_rows[2].endswith(colors['5']))
            _, ancestral = run('ancestral', ['5'] * 5)
            self.assertEqual(ancestral['blk1']['block_colour_branch'], '5')
            self.assertEqual(summary['blk1']['block_colour_branch'], '3')


if __name__ == '__main__':
    unittest.main()
