"""Adversarial checks without participant data or external executables."""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress

from sparse_genome import read_odds
from assess import calibration, verify, align, mapping, metrics, ridge
from freeze import complete
from settings import block_ld, settings
from shuffle import shuffle
from prepare import overlap, pack, read_bed, regress, residual, split, unpack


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


if __name__ == '__main__':
    unittest.main()
