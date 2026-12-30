"""Private synthetic LD cache checks. Requires Rscript, susieR 0.15.57 and digest."""
from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
import pandas as pd

from prepare import SITE, write_bed

HERE = Path(__file__).resolve().parent


@contextmanager
def replace(path, changed):
    old = path.read_bytes()
    path.write_bytes(changed)
    try:
        yield
    finally:
        path.write_bytes(old)


def swapped(path):
    a, b, *rest = path.read_bytes().splitlines(keepends=True)
    return b + a + b''.join(rest)


def simulate(root, n=97, width=29):
    rng = np.random.default_rng(1437)
    panel = root / 'discovery'
    panel.mkdir()
    run = root / 'cell'
    run.mkdir()
    (run / 'block_ld.txt').write_text('raw\n')
    # The odd sample count exercises BED padding.
    ids = [f'p{i}' for i in range(n)]
    np.savetxt(panel / 'q.tsv', np.ones(n) / np.sqrt(n))
    blocks, scans = [], []
    for chrom in range(1, 23):
        dosage = rng.binomial(2, .33, (n, width))
        sites = pd.DataFrame(dict(CHR=chrom, SNP=[f'rs{chrom}_{i}' for i in range(width)],
                                  BP=100 + np.arange(width), A1='G', A2='A', N=n,
                                  freq=dosage.mean(0)/2, sd=dosage.std(0, ddof=1)))
        for ix in np.array_split(np.arange(width), 2):
            blocks.append((len(blocks)+1, chrom, sites.BP[ix[0]], sites.BP[ix[-1]]))
            sites.loc[ix, 'block'] = len(blocks)
        sites['block'] = sites.block.astype(int)
        prefix = panel / f'ref.{chrom}'
        write_bed(prefix, sites, dosage, ids)
        sites.to_csv(f'{prefix}.tsv', sep='\t', index=False)
        prior = sites[SITE+['N']].assign(SNPVAR=rng.uniform(.2, 3., width))
        prior.to_csv(run / f'pf.{chrom}.snpvar_constrained.gz', sep='\t', index=False)
        z = rng.normal(size=width)
        z[0] = 5.3
        scans.append(sites[SITE+['N']].assign(Z=z))
    pd.concat(scans).to_csv(run / 'scan.tsv', sep='\t', index=False)
    pd.DataFrame(blocks, columns=['Block', 'Chrom', 'Start', 'End']).to_csv(
        panel / 'blocks', sep='\t', index=False)
    (panel / 'all.fam').write_bytes((panel / 'ref.1.fam').read_bytes())


class Cache(unittest.TestCase):
    def r(self, script, *args, fail=False, **env):
        fixed = dict(os.environ)
        for key in ('SUSIE_LD_CACHE', 'SUSIE_LD_SHA256'):
            fixed.pop(key, None)
        fixed.update(BLOCK_LD='raw', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                     OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
        result = subprocess.run(['Rscript', '--vanilla', HERE / script, *args],
                                cwd=self.root, env={**fixed, **env},
                                capture_output=True, text=True)
        self.assertEqual(result.returncode != 0, fail, result.stderr)
        return result.stdout.strip()

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cell = self.root / 'cell'
        self.panel = self.root / 'discovery'
        simulate(self.root)

    def build(self):
        pin = self.r('susie_cache.R', 'cache')
        path = self.root / 'cache' / 'manifest.rds'
        self.assertEqual(pin, hashlib.sha256(path.read_bytes()).hexdigest())
        return dict(SUSIE_LD_CACHE='cache', SUSIE_LD_SHA256=pin)

    def test_two_arms(self):
        cached = self.build()
        predictions = []
        for method in ('susie', 'polyfun'):
            output = self.cell / f'{method}.tsv'
            cs_out = self.cell / f'{method}.cs.tsv'
            self.r('susie.R', 'cell', method)
            reference = output.read_bytes()
            cs_ref = cs_out.read_bytes()
            output.unlink()
            cs_out.unlink()
            self.r('susie.R', 'cell', method, **cached)
            self.assertEqual(reference, output.read_bytes())
            self.assertEqual(cs_ref, cs_out.read_bytes())
            df = pd.read_csv(output, sep='\t')
            self.assertEqual(len(df), 22*29)
            self.assertGreater(df.PIP.max(), 0.8)
            cs_df = pd.read_csv(cs_out, sep='\t')
            self.assertEqual(list(cs_df.columns),
                             ['block', 'cs_id', 'size', 'coverage', 'min_abs_corr', 'median_abs_corr', 'snps'])
            self.assertGreater(len(cs_df), 0)
            self.assertTrue(((cs_df.coverage >= 0.95) & (cs_df.coverage <= 1.0)).all())
            predictions.append(reference)
        self.assertNotEqual(*predictions)

    def test_builder_rejects_malformed_inputs(self):
        bed = self.panel / 'ref.1.bed'
        data = bed.read_bytes()
        missing = data[:3] + bytes([(data[3] & 252) | 1]) + data[4:]
        bim = self.panel / 'ref.1.bim'
        fam = self.panel / 'ref.1.fam'
        for j, (path, bad) in enumerate([(bed, missing), (bed, data[:-1]), (bed, data+b'x'),
                                       (bed, b'bad'+data[3:]), (bim, swapped(bim)),
                                       (fam, swapped(fam))]):
            with self.subTest(j=j), replace(path, bad):
                self.r('susie_cache.R', f'bad{j}', fail=True)
                self.assertFalse((self.root / f'bad{j}/manifest.rds').exists())

    def test_reader_rejects_drift(self):
        cached = self.build()
        dest = self.cell / 'susie.tsv'
        cs_dest = self.cell / 'susie.cs.tsv'

        def refuse(**opts):
            self.r('susie.R', 'cell', 'susie', fail=True, **opts)
            self.assertFalse(dest.exists())
            self.assertFalse(cs_dest.exists())

        refuse(SUSIE_LD_CACHE='cache')
        refuse(SUSIE_LD_SHA256=cached['SUSIE_LD_SHA256'])
        refuse(SUSIE_LD_CACHE='cache', SUSIE_LD_SHA256='0'*64)
        with replace(self.cell / 'block_ld.txt', b'projected\n'):
            refuse(BLOCK_LD='projected', **cached)
        for name in ('ref.1.fam', 'all.fam', 'ref.1.bim', 'ref.1.tsv', 'blocks'):
            path = self.panel / name
            with self.subTest(name=name), replace(path, swapped(path)):
                refuse(**cached)
        for path in (self.panel / 'ref.1.bed', self.root / 'cache/manifest.rds'):
            data = path.read_bytes()
            with replace(path, data[:-1] + bytes([data[-1] ^ 1])):
                refuse(**cached)
        block = self.root / 'cache/1.bin'
        with replace(block, block.read_bytes()[:-1]):
            refuse(**cached)
        scan = self.cell / 'scan.tsv'
        header, records = scan.read_bytes().split(b'\n', 1)
        a, b, rest = records.split(b'\n', 2)
        with replace(scan, b'\n'.join([header, b, a, rest])):
            refuse(**cached)
        with replace(scan, scan.read_bytes().replace(b'\tG\tA\t', b'\tA\tG\t', 1)):
            refuse(**cached)
        # The last block fails after many successful fits. No partial file is scored.
        block = self.root / 'cache/44.bin'
        data = block.read_bytes()
        with replace(block, data[:-1] + bytes([data[-1] ^ 1])):
            refuse(**cached)
        self.assertTrue((self.cell / 'susie.tsv.part').exists())


if __name__ == '__main__':
    unittest.main()
