import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts/rediploidisation'
sys.path.insert(0, str(SCRIPTS))
from prep_circos import get_plot_branch, assign_magma_branch_colors
from make_links import summarise_compatible_branches, classify_species_set

class RedipCircosTest(unittest.TestCase):
    def test_range(self):
        self.assertEqual(get_plot_branch({'redip_branch':'3','oldest_possible_redip_branch':'5'}), '5')
        self.assertEqual(get_plot_branch({'redip_branch':'3','redip_branch_range':'3-5'}), '5')
        self.assertEqual(get_plot_branch({'compatible_redip_branches':'3,5'}), '5')
        self.assertEqual(summarise_compatible_branches(['3','4','5']), ('3','5','3-5','3,4,5'))

    def test_missing_species(self):
        definitions = {str(i): set("ABCDE"[:i]) for i in range(1,6)}
        self.assertEqual(classify_species_set(set("ABC"), set("ABC"), definitions), ["3", "4", "5"])

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            defs = p/'defs.tsv'
            defs.write_text(''.join(f'{i}\tA\n' for i in range(1,6)))
            colors = assign_magma_branch_colors(defs)
            self.assertEqual(colors['1'], 'color=252,253,191')
            self.assertEqual(colors['5'], 'color=28,16,68')
            bed = p/'chr.bed'
            bed.write_text('chrA10\t0\t1000\nchrA2\t0\t1000\n')
            links = p/'links.tsv'
            header = 'chr1\tstart1\tend1\tchr2\tstart2\tend2\tredip_branch\toldest_possible_redip_branch\n'
            links.write_text(header+'chrA2\t1\t2\tchrA10\t3\t4\t3\t5\n')
            cmd = [sys.executable, str(SCRIPTS/'prep_circos.py'), '--species','A.standard','--circos-links',str(links),'--chr-bed',str(bed),'--branch-definitions',str(defs),'--output-dir',str(p/'out')]
            subprocess.run(cmd,check=True)
            with (p/'out/branch_summary.tsv').open() as f:
                rows = list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(rows[1]['plotted_branch_id'],'5')
            self.assertEqual(rows[1]['color'],colors['5'])
            self.assertTrue((p/'out/branch_specific/branch_5/circos.conf').exists())
            self.assertFalse((p/'out/branch_specific/branch_3').exists())
            links.write_text(header)
            subprocess.run(cmd[:-1]+[str(p/'empty')],check=True)
            self.assertTrue((p/'empty/NO_LINKS.txt').exists())

if __name__ == '__main__':
    unittest.main()
