"""Adversarial checks without participant data or external executables."""
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import linregress

import polyfun_diagnostic as diag
from sparse_genome import read_odds
from assess import calibration, credible_sets, verify, align, mapping, metrics, ridge
from freeze import complete
from settings import block_ld, settings
from shuffle import shuffle
from prepare import overlap, pack, read_bed, regress, residual, split, unpack


class PolyFunDiagnostic(unittest.TestCase):
    def test_eligibility(self):
        log = ('in compute_h2_bins\nin _prop\ncat / tot, numer_delete_vals, denom_delete_vals\n'
               'FloatingPointError: invalid value encountered in divide')
        self.assertEqual(diag.primary_case('0', ''), 'control')
        self.assertEqual(diag.primary_case('1', log), 'zero_total')
        self.assertEqual(diag.primary_case('1', 'in delete_values_to_pseudovalues\n'+log),
                         'zero_delete')
        for code, text in [('1', 'out of memory'), ('2', log), ('1', log.replace('_prop', 'other'))]:
            with self.assertRaises(ValueError):
                diag.primary_case(code, text)

    def test_only_undefined_summaries_are_missing(self):
        class Healthy:
            n_annot = 5

            def _prop(self, *args):
                return 'ordinary proportions'

            def _enrichment(self, *args):
                return 'ordinary enrichment'

        rg = SimpleNamespace(Hsq=Healthy, jk=SimpleNamespace(LstsqJackknifeSlow=SimpleNamespace))
        j = SimpleNamespace(chr_list=np.arange(1, 23), est_loco=np.ones((22, 6)),
                            delete_values=np.ones((2, 6)))
        cat = np.array([[1., 0., 0., 2., 1.]])
        m = np.ones_like(cat)
        control = diag.diagnostic_hsq(rg, 'control', {})()
        self.assertEqual(control._prop(j, m, 10, cat, 4), 'ordinary proportions')
        j.delete_values[0] = 0
        j.est_loco[1, :5] = 0
        before = j.est_loco.copy()
        with self.assertRaises(ValueError):
            control._prop(j, m, 10, cat, 4)
        for case, amounts in [('zero_total', cat*0), ('zero_delete', cat)]:
            record = {}
            fit = diag.diagnostic_hsq(rg, case, record)()
            prop, cov, se = fit._prop(j, m, 10, amounts, amounts.sum())
            self.assertTrue(np.isnan(cov).all() and np.isnan(se).all())
            self.assertEqual(record['zero_loco_chr'], [2])
            self.assertEqual(record['delete_h2'], [0., .5])
            if case == 'zero_total':
                self.assertTrue(np.isnan(prop).all())
                enrich, prevalence = fit._enrichment(m, 5, amounts, 0)
                self.assertTrue(np.isnan(enrich).all())
                np.testing.assert_array_equal(prevalence, m/5)
            else:
                np.testing.assert_array_equal(prop, cat/4)
                self.assertEqual(fit._enrichment(m, 5, amounts, 4), 'ordinary enrichment')
            np.testing.assert_array_equal(j.est_loco, before)
        j.chr_list = j.chr_list[::-1]
        with self.assertRaises(ValueError):
            fit._prop(j, m, 10, cat, 4)

    def test_insufficient_support(self):
        for weights in [np.zeros((22, 5)), np.ones((21, 5)), np.full((22, 5), -1.),
                        np.full((22, 5), np.nan)]:
            with self.assertRaises(ValueError):
                diag.summary_case(np.zeros((1, 5)), 0., np.zeros((2, 5)), weights)
        raw = np.array([1., 0., 0.])
        diag.verify_floor(raw, np.array([1., .01, .01])/1.02)
        for initial, final in [(raw*0, raw), (raw, raw), (raw, np.ones(3)/3)]:
            with self.assertRaises(ValueError):
                diag.verify_floor(initial, final)

    def test_bin_contract(self):
        sites = pd.DataFrame([[1, 'a', 3, 'A', 'C'], [1, 'b', 6, 'C', 'T']], columns=diag.SITE)
        bins = pd.concat([sites, pd.DataFrame(np.eye(2, 5), columns=diag.BINS)], axis=1)
        counts = np.array([1, 1, 0, 0, 0])
        weight = sites.assign(base=1.)
        diag.check_bins(sites, bins, bins, counts, weight)
        for bad in [bins.iloc[::-1], bins.assign(A1='T'), bins.rename(columns={'snpvar_bin1':'bad'}),
                    bins.assign(snpvar_bin1=.5), bins.assign(snpvar_bin2=1)]:
            with self.assertRaises(ValueError):
                diag.check_bins(sites, bad, bins, counts, weight)
        with self.assertRaises(ValueError):
            diag.check_bins(sites, bins, bins, counts[::-1], weight)
        with self.assertRaises(ValueError):
            diag.check_bins(sites, bins, bins, counts, weight.assign(base=.1))

    def test_private_target_and_uncached_fit(self):
        with patch.dict('os.environ', SUSIE_LD_CACHE='elsewhere', SUSIE_LD_SHA256='foreign'):
            env = diag.fit_env('projected')
            self.assertNotIn('SUSIE_LD_CACHE', env)
            self.assertNotIn('SUSIE_LD_SHA256', env)
            self.assertEqual(env['BLOCK_LD'], 'projected')
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            primary = root/'primary'
            primary.mkdir()
            alias = root/'alias'
            alias.symlink_to(primary, target_is_directory=True)
            existing = root/'existing'
            existing.mkdir()
            for out in (primary, alias/'subfolder', existing):
                with patch('sys.argv', ['diagnostic', '--polyfun', str(root/'polyfun'),
                                        '--primary', str(primary), '--out', str(out),
                                        '--logs', str(root/'logs'), '--registration',
                                        str(root/'private'/'registration.json')]):
                    with self.assertRaises((ValueError, FileExistsError)):
                        diag.main()
            self.assertEqual(list(primary.iterdir()), [])

    def test_projected_release_and_fit_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = root/'null-5'
            source.mkdir()
            (source/'scan.tsv').write_text('irrelevant\n')
            (source/'block_ld.txt').write_text('projected\n')
            reg = root/'registration.json'
            reg.write_text(json.dumps(dict(trait='null', seed=5, methods=['polyfun'],
                                           settings=dict(block_ld='projected'),
                                           inputs={f'null-5/{p.name}': diag.digest(p)
                                                   for p in source.iterdir()})))
            stage = root/'stage'
            stage.mkdir()
            with patch.object(diag, 'digest', side_effect=lambda path:
                              'mismatch' if str(path) == 'discovery/q.tsv' else
                              json.loads(reg.read_text())['inputs']['null-5/'+path.name]):
                with self.assertRaisesRegex(ValueError, 'q.tsv registration'):
                    diag.stage_inputs(source, stage, reg, True)

            scan = pd.DataFrame(dict(SNP=['a'], A1=['C'], A2=['G']))
            scan.assign(PIP=.4, A1Effect=-.1).to_csv(stage/'polyfun.tsv', sep='\t', index=False)
            receipt = {'blocks': 1}
            with patch.object(diag.subprocess, 'run'):
                with self.assertRaisesRegex(ValueError, 'incomplete SuSiE'):
                    diag.fit_secondary(root, stage, 'raw', scan, receipt)
            self.assertNotIn('prediction_sha256', receipt)

            def complete(*args, **kwargs):
                for c in range(1, 23):
                    print('Finished chromosome', c, file=kwargs['stdout'])

            with patch.object(diag.subprocess, 'run', side_effect=complete):
                diag.fit_secondary(root, stage, 'raw', scan, receipt)
            self.assertEqual(receipt['prediction_sha256'], diag.digest(stage/'polyfun.tsv'))
            self.assertEqual(receipt['converged_blocks'], 1)


class Contracts(unittest.TestCase):
    def test_calibration(self):
        y = np.array([True, True, False, False])
        d = calibration(y, np.array([.95, .01, .90, .89]))
        self.assertEqual(d['true_90'], 1)
        self.assertEqual(d['false_90'], 1)
        self.assertEqual(d['false_95'], 0)
        self.assertEqual(d['recall_95'], .5)
        self.assertAlmostEqual(d['expected_false_90'], .15)
        self.assertAlmostEqual(d['fdp_90'], .5)
        null = calibration(np.zeros(4, dtype=bool), np.zeros(4))
        self.assertTrue(np.isnan(null['recall_90']))
        self.assertTrue(np.isnan(null['fdp_90']))
        self.assertEqual(null['calls_90'], 0)

    def test_scale_and_order(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'odds'
            ids = pd.Series(['v1', 'v2'])
            p.write_text('variant_names\todds\nv1\t0.02\nv2\t0.08\n')
            np.testing.assert_allclose(read_odds(p, ids), [.4, 1.6])
            with self.assertRaises(ValueError):
                read_odds(p, pd.Series(['v2', 'v1']))
            p.write_text('variant_names\todds\nv1\t0\nv2\t0.08\n')
            with self.assertRaises(ValueError):
                read_odds(p, ids)

    def test_method_registration(self):
        self.assertEqual(settings({})['fb_seed'], 47)
        self.assertNotEqual(settings({})['fb_revision'], settings({'FB_VERSION':'original'})['fb_revision'])
        self.assertEqual(settings({'FB_SEED':'74'})['fb_seed'], 74)
        for bad in [{'FB_VERSION':'latest'}, {'FB_SEED':'-1'}, {'BLOCK_LD':'auto'}]:
            with self.assertRaises(ValueError):
                settings(bad)

    def test_registration_drift(self):
        from freeze import METHODS
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)/'null-101'
            run.mkdir()
            config = settings({})
            private = Path(tmp)
            reg = dict(settings=config, methods=METHODS, trait=str(Path(tmp)/'null'),
                       seed=101, inputs={}, assessor={})
            (private/'registration.json').write_text(json.dumps(reg))
            (run/'settings.json').write_text(json.dumps(config))
            (run/'block_ld.txt').write_text('raw\n')
            verify(run, private)
            (run/'block_ld.txt').write_text('projected\n')
            with self.assertRaises(ValueError):
                verify(run, private)
            (run/'block_ld.txt').write_text('raw\n')
            (run/'settings.json').write_text(json.dumps(settings({'FB_SEED':'3'})))
            with self.assertRaises(ValueError):
                verify(run, private)

    def test_projection(self):
        g = np.array([[0,0],[1,1],[1,0],[2,1],[1,2],[2,2]])
        design = np.column_stack([np.ones(6), np.repeat([0,1], 3)])
        q = np.linalg.qr(design)[0]
        residuals = g - design @ np.linalg.lstsq(design, g, rcond=None)[0]
        np.testing.assert_allclose(block_ld(g, q), np.corrcoef(residuals.T), atol=1e-9)
        np.testing.assert_allclose(block_ld(g, None), np.corrcoef(g.T))
        self.assertFalse(np.allclose(block_ld(g, q), block_ld(g, None)))
        for bad in [q[:-1], q * 2, q[:,1:]]:
            with self.assertRaises(ValueError):
                block_ld(g, bad)

    def test_plink(self):
        # Hand-coded PLINK genotypes 00=hom A1, 01=missing, 10=het, 11=hom A2.
        raw = np.array([[0xe4, 0]], dtype='u1')
        np.testing.assert_equal(unpack(raw, np.arange(5)).ravel(), [2,-1,1,0,2])
        self.assertEqual(pack(np.array([[2,1,0,2,1]]).T), bytes([0x38, 2]))
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)/'tiny.bed'
            p.write_bytes(bytes([108,27,1,228,0]))
            np.testing.assert_equal(read_bed(p, 5, 1), raw)
            with self.assertRaises(ValueError):
                read_bed(p, 5, 2)

    def test_decode_all_bytes(self):
        # Independent scalar decoding of all four slots, including the missing code.
        raw = np.arange(256, dtype=np.uint8)[:, None]
        rows = np.array([2, 0, 2, 1, 3])
        expect = [[(2, -1, 1, 0)[(b // 4**int(i)) % 4] for b in range(256)] for i in rows]
        x = unpack(raw, rows)
        np.testing.assert_array_equal(x, expect)
        self.assertTrue(x.flags.c_contiguous)
        self.assertEqual(x.dtype, np.int8)
        for bad in [np.array([-1]), np.array([4]), np.array([.5])]:
            with self.assertRaises(ValueError):
                unpack(raw, bad)
        # A wide, non-contiguous view straddles the tile boundary.
        wide = np.broadcast_to(raw, (256, 5000))
        np.testing.assert_array_equal(unpack(wide, 19996 + rows), expect)

    def test_bed_selection(self):
        from unittest.mock import patch
        from freeze import train
        g = np.array([[0, 1, 2], [1, 0, 2], [2, 2, 0], [0, 1, 1], [2, 0, 1]])
        sites = pd.DataFrame({'N': [len(g)]*g.shape[1]})
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'example.bed'
            path.write_bytes(bytes([108, 27, 1]) + pack(g))
            with patch('freeze.Path', return_value=path):
                for keep in [np.array([True, False, True]), np.zeros(3, bool),
                             np.array([2, 0, 0]), np.array([], int)]:
                    subset = train(1, sites, keep)
                    np.testing.assert_array_equal(subset, g[:, keep])
                    self.assertTrue(subset.flags.f_contiguous)
                for bad in [np.array([True]), [-1], [3], [0.5]]:
                    with self.assertRaises(ValueError):
                        train(1, sites, bad)
                # A valid requested prefix cannot disguise a truncated file.
                path.write_bytes(path.read_bytes()[:-1])
                with self.assertRaises(ValueError):
                    train(1, sites, [0])

    def test_independence(self):
        ids = [str(i) for i in range(100)]
        m = pd.DataFrame(dict(population=['a']*50+['b']*50,
            continentalGroup=['AFR']*50+['EAS']*50, y=np.arange(100)), index=ids)
        r = split(m)
        self.assertEqual((r == 'within').sum(), 10)
        self.assertTrue((r.iloc[50:] == 'shift').all())
        y = m.y.to_numpy(dtype=float)**2
        design = np.column_stack([np.ones(100), np.arange(100)])
        before = residual(y, design, 40)[0]
        y[40:] += 1e6
        np.testing.assert_equal(before[:40], residual(y, design, 40)[0][:40])
        pd.testing.assert_series_equal(r, split(m.assign(y=y).iloc[::-1]).loc[r.index])

    def test_scan(self):
        x = np.array([0,1,2,2,1,0,1,2], dtype=float)
        y = np.array([1,3,5,6,3,2,4,4], dtype=float)
        y -= y.mean()
        q = np.ones((len(x), 1))/np.sqrt(len(x))
        b, se, z, p = regress(x[:,None], y, q)
        ref = linregress(x,y)
        np.testing.assert_allclose([b[0],se[0],p[0]], [ref.slope,ref.stderr,ref.pvalue])
        self.assertAlmostEqual(z[0], ref.slope/ref.stderr)
        self.assertAlmostEqual(ridge(x[:,None], y, q)[0], ref.slope/1.1)
        self.assertAlmostEqual(ridge((2-x)[:,None], y, q)[0], -ref.slope/1.1)

    def test_alleles_and_coverage(self):
        scan = pd.DataFrame(dict(SNP=['a','b'], A1=['G','T'], A2=['A','C']))
        d = scan.assign(A1=['A','T'], A2=['G','C'], PIP=[0.1,0.5], A1Effect=[0.2,0.1])
        np.testing.assert_allclose(align(d.iloc[::-1], scan)[1], [-0.2,0.1])
        for bad in [d.iloc[:1], d.assign(SNP=['a','a']), d.assign(A1=['C','T']),
                    d.assign(PIP=[0,1.1]), d.assign(A1Effect=[np.nan,0])]:
            with self.assertRaises(ValueError):
                align(bad, scan)
        with self.assertRaises(ValueError):
            complete(scan.assign(CHR=[1, 22]))

    def test_shuffle(self):
        frame = pd.DataFrame(dict(block=[1]*10+[2]*10, low_maf=[0,1]*10,
                                  transcript=np.arange(20), exon=np.arange(20)**2,
                                  near_tss=-np.arange(20)))
        control = shuffle(frame)
        self.assertFalse(frame.equals(control))
        self.assertTrue(frame.low_maf.equals(control.low_maf))
        np.testing.assert_equal(control.exon.to_numpy(), control.transcript.to_numpy()**2)
        np.testing.assert_equal(control.near_tss.to_numpy(), -control.transcript.to_numpy())
        for k in (1,2):
            np.testing.assert_equal(np.sort(control[control.block == k].transcript),
                                    np.sort(frame[frame.block == k].transcript))

    def test_scores(self):
        y = np.array([-1.,1.])
        self.assertEqual(metrics(y,-y)['skill'], -3)
        self.assertEqual(metrics(y,-y)['signed_r'].round(8), -1)
        self.assertTrue(np.isnan(metrics(y,np.zeros(2))['r2']))
        stats = mapping(np.array([False,True,False]), np.array([.9,.9,.1]),
                        np.array([1,1,2]), True)
        self.assertEqual(stats['ap'], .5)
        self.assertEqual(stats['positive_blocks'], 1)
        self.assertEqual(stats['false_high'], 1)
        np.testing.assert_equal(overlap([4,5,6,7], [(4,6)]), [0,1,1,0])

    def test_credible_sets(self):
        scan = pd.DataFrame(dict(SNP=['s1', 's2', 's3', 's4'], A1='A', A2='G'))
        truth = np.array([True, False, True, False])
        null_truth = np.zeros(4, dtype=bool)
        with tempfile.TemporaryDirectory() as d:
            run = Path(d)
            self.assertIsNone(credible_sets(truth, scan, run, 'susie'))
            self.assertIsNone(credible_sets(truth, scan, run, 'gwfm'))
            self.assertIsNone(credible_sets(truth, scan, run, 'fb'))

            # SuSiE credible sets: 1 true (size 2), 1 false (size 1)
            (run / 'susie.cs.tsv').write_text(
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n'
                '1\tL1\t2\t0.96\t0.85\t0.90\ts1,s2\n'
                '2\tL1\t1\t0.95\t1.00\t1.00\ts4\n'
            )
            res = credible_sets(truth, scan, run, 'susie')
            self.assertEqual(res['source'], 'susie_cs')
            self.assertEqual(res['n_cs'], 2)
            self.assertEqual(res['true_cs'], 1)
            self.assertEqual(res['false_cs'], 1)
            self.assertAlmostEqual(res['empirical_coverage'], 0.5)
            self.assertEqual(res['causal_covered'], 1)
            self.assertAlmostEqual(res['recall_cs'], 0.5)
            self.assertAlmostEqual(res['mean_size'], 1.5)
            self.assertAlmostEqual(res['median_size'], 1.5)
            self.assertAlmostEqual(res['claimed_coverage'], 0.955)
            self.assertAlmostEqual(res['mean_min_abs_corr'], 0.925)
            self.assertEqual(res['unconverged_cs'], 0)

            # Null truth: all CS are false, recall is NaN
            null_res = credible_sets(null_truth, scan, run, 'susie')
            self.assertEqual(null_res['false_cs'], 2)
            self.assertAlmostEqual(null_res['empirical_coverage'], 0.0)
            self.assertTrue(np.isnan(null_res['recall_cs']))

            # Header-only empty CS file: 0 CS
            (run / 'polyfun.cs.tsv').write_text(
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n'
            )
            empty_res = credible_sets(truth, scan, run, 'polyfun')
            self.assertEqual(empty_res['n_cs'], 0)
            self.assertTrue(np.isnan(empty_res['empirical_coverage']))
            self.assertAlmostEqual(empty_res['recall_cs'], 0.0)

            # GWFM .lcs with 1 true CS (unconverged) and 1 false CS
            (run / 'gwfm.lcs').write_text(
                'CS Size PIP PGV PGVenrich PEP NumUnconvgSNPs SNP\n'
                '1 2 1.10 0.05 100.0 0.91 1 s1,s2\n'
                '2 1 0.95 0.02 50.0 0.80 0 s4\n'
            )
            g_res = credible_sets(truth, scan, run, 'gwfm')
            self.assertEqual(g_res['source'], 'gwfm_lcs')
            self.assertEqual(g_res['n_cs'], 2)
            self.assertEqual(g_res['true_cs'], 1)
            self.assertEqual(g_res['false_cs'], 1)
            self.assertEqual(g_res['unconverged_cs'], 1)
            self.assertTrue(np.isnan(g_res['mean_min_abs_corr']))

            # GCTB 2.5.5 omits NumUnconvgSNPs when zero local CS are emitted
            (run / 'gwfm.lcs').write_text(
                '          CS         Size          PIP          PGV    PGVenrich          PEP          SNP \n'
            )
            g_empty = credible_sets(truth, scan, run, 'gwfm')
            self.assertEqual(g_empty['n_cs'], 0)
            self.assertEqual(g_empty['unconverged_cs'], 0)
            self.assertTrue(np.isnan(g_empty['empirical_coverage']))
            self.assertAlmostEqual(g_empty['recall_cs'], 0.0)

            # Malformed CS files must raise ValueError
            for bad in [
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n1\tL1\t2\t0.95\t0.8\t0.9\ts1\n',
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n1\tL1\t2\t0.95\t0.8\t0.9\ts1,s1\n',
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n1\tL1\t1\t0.95\t0.8\t0.9\tmissing_snp\n',
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n1\tL1\t1\t1.20\t0.8\t0.9\ts1\n',
                'block\tcs_id\tsize\tcoverage\tmin_abs_corr\tmedian_abs_corr\tsnps\n1\tL1\t1\t0.95\t1.5\t0.9\ts1\n',
            ]:
                (run / 'susie.cs.tsv').write_text(bad)
                with self.assertRaises(ValueError):
                    credible_sets(truth, scan, run, 'susie')


if __name__ == '__main__':
    unittest.main()
