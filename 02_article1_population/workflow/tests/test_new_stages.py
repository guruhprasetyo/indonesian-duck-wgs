"""Tests for stages added for duck low-depth WGS: sitefilter, relatedness, diversity, roh."""
import io
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'python'))
import site_mask  # noqa: E402
import relatedness  # noqa: E402
import diversity_summary  # noqa: E402


class SiteMaskTests(unittest.TestCase):
    def test_median_even_and_odd(self):
        self.assertEqual(site_mask.median_from_stream(io.StringIO('1\n3\n2\n')), 2)
        self.assertEqual(site_mask.median_from_stream(io.StringIO('1\n2\n3\n10\n.\n')), 2.5)

    def test_exact_test_matches_known_values(self):
        # all heterozygous, n=30: strong excess; HWE-consistent counts: not significant
        self.assertLess(site_mask.hwe_excess_het_p(30, 0, 0), 1e-6)
        self.assertGreater(site_mask.hwe_excess_het_p(15, 8, 7), 0.05)
        self.assertAlmostEqual(site_mask.hwe_excess_het_p(0, 30, 0), 1.0)

    def test_mask_flags_depth_and_paralog_windows(self):
        args = Namespace(dp_low=0.5, dp_high=1.5, exhet_f=-0.95, exhet_p=1e-6, exhet_pad=100, min_called=10)
        het = '\t'.join(['0/1'] * 30); normal = '\t'.join(['0/0'] * 10 + ['0/1'] * 6 + ['1/1'] * 4)
        stream = io.StringIO(f'c1\t1000\t100\t{normal}\nc1\t2000\t10\t{normal}\nc1\t3000\t100\t{het}\n'
                             f'c1\t3050\t100\t{normal}\nc1\t4000\t500\t{normal}\n')
        out = io.StringIO()
        stats = site_mask.mask(stream, out, 100, args)
        self.assertEqual(out.getvalue().splitlines(), ['c1\t1999\t2000', 'c1\t2899\t3100', 'c1\t3999\t4000'])
        self.assertEqual((stats['dp_low'], stats['dp_high'], stats['excess_het']), (1, 1, 1))


class RelatednessTests(unittest.TestCase):
    def test_drops_higher_missingness_member_once(self):
        pairs = [('a', 'b', 0.49), ('a', 'c', 0.25), ('d', 'e', 0.1)]
        excluded, reasons = relatedness.choose_exclusions(pairs, {'a': 0.01, 'b': 0.2, 'c': 0.3}, 0.177)
        self.assertEqual(excluded, ['b', 'c'])
        self.assertEqual(reasons['c'], ('a', 0.25))
        self.assertEqual(relatedness.degree(0.2), 'first')


class DiversityTests(unittest.TestCase):
    def test_population_ho_he_fis(self):
        with tempfile.TemporaryDirectory() as tmp:
            stream = io.StringIO('#SAMPLES\ts1\ts2\ts3\n'
                                 'c\t1\t0/1:5\t0/1:5\t0/0:4\n'
                                 'c\t2\t1/1:5\t./.:.\t0/0:6\n')
            diversity_summary.gt_summary(stream, {'s1': 'A', 's2': 'A', 's3': 'B'}, Path(tmp), 2)
            rows = (Path(tmp) / 'population_heterozygosity.tsv').read_text().splitlines()
            # Pop A: only site 1 has >=2 calls: HO=1, p=0.5, HE=0.5, FIS=-1. Pop B: n=1 -> no sites.
            self.assertTrue(rows[1].startswith('A\t2\t1\t1.00000\t0.50000\t-1.0000\t0.66667\t-0.5000'))
            sample = (Path(tmp) / 'per_sample_heterozygosity.tsv').read_text().splitlines()
            self.assertEqual(sample[1].split('\t')[2:6], ['2', '1', '0.50000', '5.00'])


    def test_pi_reads_column_by_header(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / 'A.windowed.pi').write_text('CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tN_MONOMORPHIC\tPI\n'
                                             'c\t1\t50000\t28\t49972\t0.0002\nc\t25001\t75000\t33\t49967\t0.0004\n')
            (d / 'B.windowed.pi').write_text('CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tPI\nc\t1\t50000\t28\t0.001\n')
            diversity_summary.pi_summary([str(d / 'A.windowed.pi'), str(d / 'B.windowed.pi')], d)
            rows = (d / 'population_pi.tsv').read_text().splitlines()
            self.assertTrue(rows[1].startswith('A\t2\t0.000300'))
            self.assertTrue(rows[2].startswith('B\t1\t0.001000'))


class EvalAdmixTests(unittest.TestCase):
    def test_summary_within_between(self):
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / 'samples.fam').write_text('a a 0 0 0 -9\nb b 0 0 0 -9\nc c 0 0 0 -9\n')
            (d / 'meta.csv').write_text('ID,Group Label\na,P1\nb,P1\nc,P2\n')
            (d / 'K2.corres.txt').write_text('nan 0.2 -0.1\n0.2 nan 0.0\n-0.1 0.0 nan\n')
            subprocess.run([sys.executable, str(ROOT / 'python/evaladmix_summary.py'), '--dir', tmp,
                            '--fam', str(d / 'samples.fam'), '--meta', str(d / 'meta.csv')], check=True)
            rows = (d / 'evaladmix_by_population.tsv').read_text().splitlines()
            self.assertEqual(rows[1], 'P1\t2\t0.2000')
            self.assertEqual(rows[2], 'P2\t1\tNA')
            overall = (d / 'evaladmix_overall.tsv').read_text().splitlines()[1].split('\t')
            self.assertEqual(overall, ['2', '0.2000', '-0.0500', '0.1000', '0.2000'])



class FstatsTests(unittest.TestCase):
    def test_f4_lookup_symmetries(self):
        import fstats_summary as fs
        table = {('A', 'B', 'C', 'D'): (0.01, 0.001, 10.0)}
        self.assertEqual(fs.f4_lookup(table, 'A', 'B', 'C', 'D'), (0.01, 0.001, 10.0))
        self.assertEqual(fs.f4_lookup(table, 'B', 'A', 'C', 'D'), (-0.01, 0.001, -10.0))
        self.assertEqual(fs.f4_lookup(table, 'C', 'D', 'A', 'B'), (0.01, 0.001, 10.0))
        self.assertEqual(fs.f4_lookup(table, 'D', 'C', 'A', 'B'), (-0.01, 0.001, -10.0))
        self.assertIsNone(fs.f4_lookup(table, 'A', 'C', 'B', 'D'))


if __name__ == '__main__':
    unittest.main()
