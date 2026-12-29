"""Synthetic panel integrity and publication tests, with optional Blood export."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import tempfile
from threading import Barrier
import unittest
from unittest import mock

import numpy as np
import pandas as pd

import methods


class PanelTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.ld = self.root/'ld-exact.npy'
        self.dest = self.root/'ld-exact-gctb'
        self.r = np.array([[[1., x], [x, 1.]] for x in (.91, -.85, .03)])
        np.save(self.ld, self.r)
        self.scan = pd.DataFrame(dict(snp=list('abcdef'), chrom=1, n=100, pos=range(6),
                                      block=np.repeat(np.arange(3), 2), freq=.25))

    def build(self, workers=1, scan=None):
        if scan is None:
            scan = self.scan
        return methods.eigen(self.ld, scan, scan.freq, workers)

    def replace(self):
        np.save(self.root/'new.npy', self.r[:, ::-1, ::-1]*np.array([[1, -1], [-1, 1]]))
        (self.root/'new.npy').replace(self.ld)

    def test_serial_parallel_and_python_pairs(self):
        dest = self.build()
        other = self.root/'ld-copy.npy'
        np.save(other, self.r)
        duplicate = methods.eigen(other, self.scan, self.scan.freq, 2)
        expected = b'SNP1 SNP2 LDcorrelation\nb a 0.910000\nd c -0.850000\n'
        self.assertEqual((dest/'rsq0.5.pwld').read_bytes(), expected)
        self.assertEqual({p.name: p.read_bytes() for p in dest.iterdir()},
                         {p.name: p.read_bytes() for p in duplicate.iterdir()})
        for i, matrix in enumerate(self.r):
            raw = (duplicate/f'block{i+1}.eigen.bin').read_bytes()
            m, k = np.frombuffer(raw[:8], '<i4')
            w = np.frombuffer(raw[16:16+4*k], '<f4')
            v = np.frombuffer(raw[16+4*k:], '<f4').reshape(k, m)
            np.testing.assert_allclose(v.T*w @ v, matrix, atol=1e-6)

    def test_cache_identity(self):
        self.build()
        with mock.patch.object(methods, '_build', side_effect=AssertionError):
            # Independent scores can share an LD panel.
            self.assertEqual(self.build(scan=self.scan.assign(z=10.)), self.dest)
        for scan in (self.scan.assign(freq=.3), self.scan.assign(n=99),
                     self.scan.assign(snp=list('bacdef'))):
            with self.assertRaisesRegex(ValueError, 'stale'):
                self.build(scan=scan)
        self.replace()
        with self.assertRaisesRegex(ValueError, 'stale'):
            self.build()

    def test_cache_corruption(self):
        self.build()
        for name in ('block1.eigen.bin', 'snp.info', 'rsq0.5.pwld', 'ldm.info', 'arena.json'):
            path = self.dest/name
            original = path.read_bytes()
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                self.build()
            path.write_bytes(b'x'*len(original))
            with self.assertRaisesRegex(ValueError, 'stale'):
                self.build()
            path.write_bytes(original)

    def test_nonfinite_ld_never_publishes(self):
        self.r[0, 0, 1] = np.nan
        np.save(self.ld, self.r)
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            self.build(2)
        self.assertFalse(self.dest.exists())

    def test_bad_order(self):
        for scan in (self.scan.assign(block=[1, 1, 0, 0, 2, 2]),
                     self.scan.assign(snp=list('abbdef')),
                     self.scan.assign(snp=['a b', 'b', 'c', 'd', 'e', 'f'])):
            with self.assertRaisesRegex(ValueError, 'invalid LD'):
                self.build(scan=scan)
        self.assertFalse(self.dest.exists())

    def test_concurrent_builders(self):
        barrier = Barrier(2, timeout=10)
        original = methods._build

        def overlap(*args):
            barrier.wait()
            original(*args)

        with mock.patch.object(methods, '_build', side_effect=overlap), \
                ThreadPoolExecutor(max_workers=2) as pool:
            self.assertEqual(list(pool.map(self.build, [1, 1])), [self.dest]*2)
        self.assertEqual(self.build(), self.dest)

    def test_failure_does_not_publish_partial_panel(self):
        with mock.patch.object(methods, 'write_tags', side_effect=OSError('failure')):
            with self.assertRaises(OSError):
                self.build()
        self.assertFalse(self.dest.exists())
        self.assertEqual(self.build(), self.dest)

    def test_source_change_during_build(self):
        original = methods.write_tags

        def change(*args, **kwargs):
            self.replace()
            return original(*args, **kwargs)

        with mock.patch.object(methods, 'write_tags', side_effect=change):
            with self.assertRaisesRegex(ValueError, 'changed'):
                self.build()
        self.assertFalse(self.dest.exists())

    @mock.patch.dict(os.environ, FM_LDTAGS='unused')
    def test_native_rejects_wrong_mapping_before_launch(self):
        r = np.load(self.ld, mmap_mode='r')
        output = self.root/'pairs'
        names = self.scan.snp.to_numpy()
        with mock.patch.object(methods.subprocess, 'run', side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, 'mapping'):
                methods.write_tags(output, r[1:], names[2:])
            self.replace()
            with self.assertRaisesRegex(ValueError, 'mapping'):
                methods.write_tags(output, r, names)
        self.assertFalse(output.exists())

    @mock.patch.dict(os.environ, FM_LDTAGS='unused')
    def test_empty_successful_export_is_an_error(self):
        with mock.patch.object(methods.subprocess, 'run'):
            with self.assertRaisesRegex(ValueError, 'header'):
                self.build()
        self.assertFalse(self.dest.exists())

    @mock.patch.dict(os.environ, FM_LDTAGS='unused')
    def test_native_failure_keeps_original(self):
        output = self.root/'pairs'
        output.write_bytes(b'original')
        r = np.load(self.ld, mmap_mode='r')
        with mock.patch.object(methods.subprocess, 'run', side_effect=OSError('failure')):
            with self.assertRaises(OSError):
                methods.write_tags(output, r, self.scan.snp.to_numpy())
        self.assertEqual(output.read_bytes(), b'original')


if __name__ == '__main__':
    unittest.main()
