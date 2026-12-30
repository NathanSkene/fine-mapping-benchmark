"""Arena checks on synthetic genotypes. No participant data or external programs."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import warnings
from unittest import mock

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'genome'))
import assess
import decoys
import methods
import population
import receipts
import run
import score


def panel(rng, people=60, m=80):
    """Correlated genotypes with fewer people than variants."""
    x = rng.normal(size=(2*people, m))
    for j in range(1, m):
        x[:, j] = .93*x[:, j-1]+np.sqrt(1-.93**2)*x[:, j]
    hap = x > rng.uniform(-1, 1, m)
    return (hap[:people]+hap[people:].astype(int)).astype(float), np.arange(m)*4000.


def single(z, n, slab=2.5e-4):
    """Exact posterior mean of a one-causal model, a calibrated stand-in for a method."""
    lbf = .5*z**2*n*slab/(1+n*slab)-.5*np.log1p(n*slab)
    p = np.exp(lbf-lbf.max(1, keepdims=True))
    p /= p.sum(1, keepdims=True)
    return p, p*z*np.sqrt(n)*slab/(1+n*slab)


class TestRepeatedRuns(unittest.TestCase):
    def test_repeatability(self):
        from chain_audit import audit
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ld = root/'ld'
            ld.mkdir()
            (ld/'snp.info').write_text('ID A1 A2\na A C\nb C G\n')
            ma, annot = root/'sum', root/'ann'
            ma.write_text('SNP A1 A2\na A C\nb C G\n')
            annot.write_text('SNP mark\na 1\nb 0\n')

            def make(i, seed, body, mode='sbayes', length=3000):
                p = root/str(i)
                log = root/f'{i}.log'
                log.write_text(f'GCTB 2.5.5\nAnalysis started: today\n--{mode} RC\n'
                               f'--ldm-eigen {ld}\n--gwas-summary {ma}\n--annot {annot}\n'
                               f'--seed {seed}\n--out {p}\nChain length: {length} iterations\n'
                               'Burn-in: 1000 iterations\nMCMC cycles completed.\n'
                               'Analysis finished: today\n')
                Path(str(p)+'.snpRes').write_text('Name A1 A2 PIP\n'+body)
                return p, log

            a = make(1, 47, 'a A C .99\nb C G .95\n')
            b = make(2, 83, 'b C G .93\na A C .03\n')
            r = audit(ma, annot, ld, [a, b], root/'ok')
            self.assertEqual((r['original'], r['unanimous'], r['average'],
                              r['original_unstable']), (2, 1, 1, 1))
            d = pd.read_csv(root/'ok/chain_audit.csv')
            np.testing.assert_allclose(d.mean_pip, [.51, .94])
            for bad in (a, make(8, 47, 'a A C .8\nb C G .3\n'), make(3, 9, 'a A C .8\n'),
                        make(4, 9, 'a C A .8\nb C G .3\n'),
                        make(5, 9, 'a A C .8\nb C G .3\n', mode='gwfm'),
                        make(6, 9, 'a A C .8\nb C G .3\n', length=10000),
                        make(7, 9, 'a A C .8\nb C G 1.3\n')):
                with self.assertRaises(ValueError):
                    audit(ma, annot, ld, [a, bad], root/'bad')
            b[1].write_text('Analysis started: today\n')
            with self.assertRaises(ValueError):
                audit(ma, annot, ld, [a, b], root/'bad')
            self.assertFalse((root/'bad').exists())


class Arena(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(8)
        cls.n, blocks = 100_000, 150
        g = [panel(rng) for _ in range(blocks)]
        cls.g = g
        cls.r = np.array([population.exact(*x)[0] for x in g])
        cls.b = np.zeros(cls.r.shape[:2])
        cls.b[np.arange(blocks), rng.integers(80, size=blocks)] = rng.normal(
            scale=np.sqrt(2.5e-4), size=blocks)
        cls.z = np.array([population.scan(r, b, cls.n, rng) for r, b in zip(cls.r, cls.b)])
        cls.data = dict(b=cls.b, kind=(cls.b != 0).astype(int), z=cls.z, n=cls.n, r=cls.r,
                        ref=cls.r, shift=cls.r)
        cls.data['rivals'] = score.rivals(cls.data)
        cls.base = single(cls.z, cls.n)

    def test_cached_truth_products(self):
        rng = np.random.default_rng(71)
        boot = score.resamples(len(self.b), 9)
        data = dict(self.data, shift=2*self.r)
        p, b = rng.random(self.b.shape), rng.normal(size=self.b.shape)
        direct = score.evaluate(p, b, data, boot)
        data['truth_projection'] = {
            key: np.einsum('ijk,ik->ij', mat, data['b'])
            for key, mat in [('', data['r']), ('_shift', data['shift'])]}
        cached = score.evaluate(p, b, data, boot)
        for old, new in zip(direct, cached):
            self.assertEqual(old.keys(), new.keys())
            for key in old:
                np.testing.assert_array_equal(old[key], new[key])

    def test_tag_export(self):
        # The same test exercises the opt-in executable when FM_LDTAGS is set.
        rng = np.random.default_rng(199)
        edge = np.sqrt(.5)
        for width in (1, 4, 83):
            a = rng.uniform(-1., 1., size=(3, width, width))
            if width > 1:
                a[0, 0, 1:4] = np.nextafter(edge, 0.), edge, -np.nextafter(edge, 1.)
                a[1, 0, 1:4] = -.7578125, .7734375, -.9999999
            names = np.array([f'v{i}' for i in range(3*width)])
            with tempfile.TemporaryDirectory() as d:
                path = Path(d)/'tags'
                np.save(Path(d)/'input', a)
                methods.write_tags(path, np.load(Path(d)/'input.npy', mmap_mode='r'), names)
                self.assertEqual(path.read_bytes(), methods.tags(a, names).encode())

    def test_native_tag_errors(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(methods.os.environ,
                                                                  FM_LDTAGS='unused'):
            dest = Path(d)/'tags'
            np.save(Path(d)/'input', np.eye(3)[None])
            r = np.load(Path(d)/'input.npy', mmap_mode='r')
            for names in (['one'], ['a', 'b\nextra', 'c']):
                with self.assertRaises(ValueError):
                    methods.write_tags(dest, r, names)
            with mock.patch.object(methods.subprocess, 'run', side_effect=OSError('failure')):
                with self.assertRaises(OSError):
                    methods.write_tags(dest, r, ['a', 'b', 'c'])

    def test_population_ld(self):
        g, pos = self.g[0]
        r = self.r[0]
        self.assertLess(np.linalg.matrix_rank(np.corrcoef(g.T)), len(r))
        self.assertGreater(np.linalg.eigvalsh(r)[0], 1e-7)
        drawn = population.reference(g, pos, 60000, np.random.default_rng(1))
        self.assertLess(np.abs(drawn-r).max(), 5/np.sqrt(60000))
        small = population.reference(g, pos, 500, np.random.default_rng(1))
        self.assertAlmostEqual(np.sqrt(((small-r)**2).mean())*np.sqrt(500), 1, delta=.35)

    def test_architecture(self):
        rng = np.random.default_rng(3)
        weight = np.where(np.arange(600) < 30, 20., 1.)*600/1170
        for name, count in (('sparse', 1), ('polygenic', 6.3)):
            x, kind = map(np.array, zip(*[population.effects(weight, name, 2e-4, rng)
                                          for _ in range(4000)]))
            self.assertTrue(((x != 0) == (kind > 0)).all())
            self.assertAlmostEqual((x != 0).sum(1).mean()/count, 1, delta=.05)
            self.assertAlmostEqual((x**2).sum(1).mean()/2e-4, 1, delta=.1)
            self.assertAlmostEqual((x[:, :30] != 0).sum()/(x != 0).sum(), 600/1170, delta=.03)
        large = (kind == 1).sum(1).mean()
        self.assertAlmostEqual(large/.3, 1, delta=.1)
        # A block with twice the prior weight holds twice the causal variants.
        rich = np.mean([(population.effects(2*weight, 'sparse', 2e-4, rng)[1] > 0).sum()
                        for _ in range(4000)])
        self.assertAlmostEqual(rich/2, 1, delta=.05)
        self.assertFalse(population.effects(weight, 'empty', 2e-4, rng)[0].any())
        # Clustered marks keep the share and form runs.
        x = population.marks(400000, .05, 10, rng)
        self.assertAlmostEqual(x.mean(), .05, delta=.004)
        self.assertAlmostEqual(x.sum()/(np.diff(x) == 1).sum(), 10, delta=.5)

    def test_scan_moments(self):
        rng, r, b = np.random.default_rng(4), self.r[0], self.b[0]
        z = np.array([population.scan(r, b, self.n, rng) for _ in range(6000)])
        np.testing.assert_allclose(z.mean(0), np.sqrt(self.n)*r @ b, atol=.07)
        np.testing.assert_allclose(np.cov(z.T), r, atol=.09)


    def test_meta(self):
        rng, r = np.random.default_rng(12), self.r[0]
        mean = np.sqrt(self.n)*r @ self.b[0]
        gone = np.repeat([0, 1, -1, 0], 20)
        x = np.array([(z, population.meta(z, r, gone, rng)) for z in
                      (population.scan(r, self.b[0], self.n, rng) for _ in range(6000))])
        full, part = x[:, 0], x[:, 1]
        np.testing.assert_array_equal(part[:, gone == 0], full[:, gone == 0])
        np.testing.assert_allclose(part[:, gone != 0].mean(0), mean[gone != 0]/2**.5, atol=.07)
        np.testing.assert_allclose(part.std(0), 1, atol=.05)
        # Variants held by different cohorts are independent given the truth.
        c = np.corrcoef(part.T)
        np.testing.assert_allclose(c[20:40, 40:60], 0, atol=.07)
        np.testing.assert_allclose(c[20:40, :20], r[20:40, :20]/2**.5, atol=.07)

    def test_average_precision(self):
        rng = np.random.default_rng(5)
        truth, s = rng.random(400) < .1, rng.integers(12, size=400)/12
        want = assess.mapping(truth, s, None, False)['ap']
        grid = [x.reshape(4, 100) for x in (truth, s, np.ones(400, bool))]
        self.assertAlmostEqual(score.ap(*grid, np.ones((1, 4)))[0], want)
        # A bootstrap weight equals repeating the block.
        twice = np.r_[0:100, 0:100, 200:400]
        self.assertAlmostEqual(score.ap(*grid, np.array([[2., 0, 1, 1]]))[0],
                               assess.mapping(truth[twice], s[twice], None, False)['ap'])
        # Dropped variants leave no trace.
        keep = rng.random(400) < .7
        self.assertAlmostEqual(score.ap(*grid[:2], keep.reshape(4, 100), np.ones((1, 4)))[0],
                               assess.mapping(truth[keep], s[keep], None, False)['ap'])

    def test_expected_r2(self):
        rng = np.random.default_rng(6)
        g, pos = self.g[1]
        w, b = rng.normal(size=(2, 80))
        x, _ = population.standardise(population.people(g, pos, 200000, rng))
        got = score.r2(score.quadratic(w[None], b[None], self.r[1:2]), np.ones((1, 1)))[0]
        self.assertAlmostEqual(got, max(0, np.corrcoef(x @ w, x @ b)[0, 1])**2, delta=.01)

    def test_cohort_size(self):
        # Both scores and the phenotype are Gaussian with the stated correlations.
        rho, h2, a, b = .8, .5, np.array([[.45, 1., 1.]]), np.array([[.3, 1., 1.]])
        n = int(score.cohort(a, b, rho, h2))
        c = np.array([[1, rho, .45*h2**.5], [rho, 1, .3*h2**.5], [.45*h2**.5, .3*h2**.5, 1]])
        x = np.random.default_rng(7).normal(size=(4000, n, 3)) @ np.linalg.cholesky(c).T
        x = (x-x.mean(1, keepdims=True))/x.std(1, keepdims=True)
        d = (x[..., 0]*x[..., 2]).mean(1)-(x[..., 1]*x[..., 2]).mean(1)
        self.assertAlmostEqual((d > 1.96*d.std()).mean(), .8, delta=.04)

    def test_decoys(self):
        p, w = self.base
        for i in range(20):
            t = self.b[i] != 0
            q, v = decoys.swap(p[i], w[i], t, self.r[i])
            np.testing.assert_allclose(np.sort(q), np.sort(p[i]))
            j = np.flatnonzero(t)[0]
            tag = np.argmax(np.where(t, -1, self.r[i][j]**2))
            self.assertAlmostEqual(q[j], min(p[i][j], p[i][tag]))
        o, _ = decoys.overconfident(p, w)
        self.assertTrue((np.diff(o.ravel()[np.argsort(p, None)]) >= 0).all())
        self.assertTrue((o >= p).all())

    def test_audit(self):
        """Metrics must reward the right variant and separate certainty from ranking."""
        p, w = self.base
        rng = np.random.default_rng(9)
        n = len(p)
        pairs = dict(
            base=(p, w), oracle=decoys.oracle(self.b), overconfident=decoys.overconfident(p, w),
            swap=map(np.array, zip(*[decoys.swap(p[i], w[i], self.b[i] != 0, self.r[i])
                                     for i in range(n)])),
            swap_quarter=map(np.array, zip(*[decoys.swap(p[i], w[i], self.b[i] != 0, self.r[i],
                                                         .25, rng) for i in range(n)])),
            shuffle=map(np.array, zip(*[decoys.shuffle(p[i], w[i], rng) for i in range(n)])))
        boot = score.resamples(n, 300)
        got = {k: score.evaluate(*v, self.data, boot)[0] for k, v in pairs.items()}
        a = score.audit(got).set_index(['worse', 'metric']).verdict
        self.assertEqual([a['base', 'ap'], a['swap', 'ap'], a['shuffle', 'ap']], ['pass']*3)
        self.assertEqual(a['overconfident', 'ap'], 'blind')
        self.assertEqual([a[k, 'log_loss'] for k in ('base', 'swap', 'shuffle', 'overconfident')],
                         ['pass']*4)
        self.assertEqual(a['swap', 'region_ap'], 'blind')
        self.assertEqual(a['swap', 'beats_tag'], 'pass')
        self.assertLess(got['swap']['beats_tag'][0], .5)
        self.assertLess(got['swap']['ap'][0], got['swap_quarter']['ap'][0])
        self.assertLessEqual(got['swap_quarter']['ap'][0], got['base']['ap'][0])
        self.assertFalse((a == 'WRONG').any())
        self.assertAlmostEqual(got['oracle']['r2_native'][0], 1)
        self.assertEqual(got['oracle']['ap'][0], 1)
        self.assertEqual((got['oracle']['fdp_claimed10'][0], got['oracle']['recall_claimed10'][0]),
                         (0, 1))
        # The reason recall at a claimed FDR is reported but never used to rank.
        self.assertGreater(got['overconfident']['recall_claimed10'][0],
                           got['base']['recall_claimed10'][0])
        self.assertEqual(a['overconfident', 'excess_fdp'], 'pass')

    def test_regional_target_and_oracle(self):
        # Mixed, small plus nulls, entirely null, and no eligible markers.
        kind = np.array([[1, 2, 0], [2, 0, 0], [0, 0, 0], [2, 2, 2]])
        b = np.choose(kind, [0., .03, .001])
        r = np.tile(np.eye(3), (4, 1, 1))
        data = dict(kind=kind, b=b, r=r, ref=r, shift=r, z=b*100, n=run.N)
        data['rivals'] = score.rivals(data)
        boot = np.array([[1., 1., 1., 1.], [2., 1., 0., 1.], [0., 0., 0., 4.]])
        oracle = score.evaluate(*decoys.oracle(b), data, boot)[0]
        np.testing.assert_allclose(oracle['region_ap'], [1., 1., np.nan])
        np.testing.assert_allclose(oracle['region_ap_v1'], [1/3, .5, np.nan])
        # All tied. Only the wholly small block is excluded in v2. The block
        # containing a small effect and two nulls remains a negative example.
        zero = np.zeros_like(b)
        tied = score.evaluate(zero, zero, data, boot)[0]
        np.testing.assert_allclose(tied['region_ap'], [1/3, 2/3, np.nan])
        np.testing.assert_allclose(tied['region_ap_v1'], [.25, .5, np.nan])
        # Changing only small-effect probabilities cannot change regional v2.
        p = np.where(kind == 1, .6, np.where(kind == 2, .99, .1))
        low = score.evaluate(np.where(kind == 2, 0., p), b, data, boot)[0]
        high = score.evaluate(p, b, data, boot)[0]
        np.testing.assert_array_equal(low['region_ap'], high['region_ap'])
        self.assertGreater(low['region_ap_v1'][0], high['region_ap_v1'][0])
        data.update(kind=np.full_like(kind, 2), b=np.full_like(b, .001))
        data['rivals'] = score.rivals(data)
        small = score.evaluate(p, b, data, boot)[0]
        self.assertTrue(np.isnan(small['region_ap']).all())

    def test_ties_go_to_larger_effects(self):
        # An oracle is certain of every causal variant. Its short list must hold the big ones.
        b = np.zeros((2, 80))
        b[0, [5, 40, 70]] = .01, .02, .03
        budget = score.policies((b != 0).astype(float), b, self.z[:2], self.n, self.r[:2],
                                np.random.default_rng(1).random(b.shape))['budget']
        np.testing.assert_array_equal(np.flatnonzero(budget[0]), [40, 70])

    def test_small_effects(self):
        """A small effect cannot cost a method rank, and calling it is not an error."""
        kind = self.data['kind'].copy()
        i = np.arange(len(kind))
        j = (np.argmax(kind, 1)+40) % 80
        kind[i, j] = 2
        d = dict(self.data, b=np.where(kind == 2, 1e-4, self.b), kind=kind)
        p = (kind == 1)*.95
        top = np.where(kind == 2, .99, p)
        one = np.ones((1, len(p)))
        a, b = [score.evaluate(x, p, d, one)[0] for x in (p, top)]
        self.assertEqual((a['ap'][0], b['ap'][0]), (1, 1))
        self.assertEqual((b['true_90'][0], b['false_90'][0]), (2*len(p), 0))

    def test_claimed_fdr(self):
        """A calibrated list keeps its promise and an overconfident one breaks it."""
        rng, one = np.random.default_rng(14), np.ones((1, 150))
        p = rng.beta(.05, .5, self.b.shape)
        kind = (rng.random(p.shape) < p).astype(int)
        d = dict(self.data, kind=kind, b=kind*1e-3)
        good = score.evaluate(p, p, d, one)[0]
        bad = score.evaluate(*decoys.overconfident(p, p), d, one)[0]
        self.assertAlmostEqual(good['fdp_claimed10'][0], .1, delta=.03)
        self.assertGreater(bad['fdp_claimed10'][0], .15)

    def test_shared_odds(self):
        """The shared FB arm uses the same held-out odds as SuSiE."""
        scan = pd.DataFrame(dict(chrom=np.repeat([1, 2, 3], 4), mark=[0, 1, 1, 0]*3))
        plain = np.tile([.2, .8, .7, .01], 3)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            pd.DataFrame(dict(pip=plain)).to_csv(out/'susie.result', index=False)
            expected = methods.learned(lambda s, *_: s.susie_learned, 'susie')(
                scan.assign(_parent_pip=plain), None, out, 1)
            np.testing.assert_allclose(expected, np.tile([1, 3.5/.9, 3.5/.9, 1], 3))
            for value in [0., .9]:
                changed = np.where(scan.chrom == 1, value, plain)
                pd.DataFrame(dict(pip=changed)).to_csv(out/'susie.result', index=False)
                with mock.patch.object(methods, 'fb') as fit:
                    methods.METHODS['fb_shared'][1](scan.assign(_parent_pip=changed), None, out, 1)
                args, kw = fit.call_args
                self.assertTrue(kw['fold_odds'])
                self.assertEqual(args[4:], ('fb_shared', 'fb_shared'))
                np.testing.assert_array_equal(args[0].fb_shared.iloc[:4], expected.iloc[:4])
                self.assertNotIn('fb_shared', scan)
            self.assertEqual(receipts.PARENTS['fb_shared'], 'susie')
            for bad in (scan.assign(mark=0), scan.assign(chrom=1),
                        scan.assign(mark=scan.chrom.eq(1)), scan.assign(mark=2)):
                with self.assertRaises(methods.Refused):
                    methods.METHODS['fb_shared'][1](bad.assign(_parent_pip=plain), None, out, 1)
            moved = np.where(scan.chrom != 1, .2, plain)
            with mock.patch.object(methods, 'fb') as fit:
                methods.METHODS['fb_shared'][1](scan.assign(_parent_pip=moved), None, out, 1)
            np.testing.assert_array_equal(fit.call_args.args[0].fb_shared.iloc[:4], 1.)
            (out/'susie.result').unlink()
            with self.assertRaises(methods.Refused):
                methods.METHODS['fb_shared'][1](scan, None, out, 1)

    def test_learned_prior(self):
        """Odds come from other chromosomes only and point the right way."""
        with tempfile.TemporaryDirectory() as d:
            rng = np.random.default_rng(15)
            scan = pd.DataFrame(dict(chrom=np.repeat(range(1, 11), 1000),
                                     mark=rng.random(10000) < .05)).astype(int)
            pip = np.where(rng.random(10000) < np.where(scan.mark, .1, .005), .9, 0.)
            seen = []
            for shift in (0., .9):
                x = pip.copy()
                x[scan.chrom == 1] = shift
                methods.learned(lambda s, *_: seen.append(s.m_learned.to_numpy()), 'm')(
                    scan.assign(_parent_pip=x), None, Path(d), 1)
            first = scan.chrom == 1
            np.testing.assert_array_equal(seen[0][first], seen[1][first])
            self.assertTrue((seen[0][scan.mark == 0] == 1).all())
            self.assertAlmostEqual(np.log(seen[0][first & (scan.mark == 1)][0]/20), 0, delta=.7)

    def test_submitted_zero_and_abstention(self):
        zero = np.zeros_like(self.b)
        m = score.evaluate(zero, zero, self.data, np.ones((1, len(zero))))[0]
        self.assertEqual((m['true_90'][0], m['miscalibration'][0], m['r2_native'][0]), (0, 0, 0))
        self.assertLess(m['ap'][0], .02)
        self.assertTrue(np.isfinite(m['log_loss'][0]))
        boot = score.resamples(len(zero), 5)
        missing = score.evaluate(zero, zero, self.data, boot, abstained=True)[0]
        for key, values in missing.items():
            if key in ('true_90', 'false_90', 'false_tag_90') or key.startswith('r2_'):
                self.assertTrue((values == 0).all(), key)
            else:
                self.assertTrue(np.isnan(values).all(), key)

    def test_gctb_eigen(self):
        with tempfile.TemporaryDirectory() as d:
            ld = Path(d)/'ld-exact.npy'
            np.save(ld, self.r[:2])
            scan = pd.DataFrame(dict(snp=[f'v{i}' for i in range(160)], chrom=1,
                                     pos=range(160), block=np.repeat([0, 1], 80)))
            raw = (methods.eigen(ld, scan.assign(n=9), .3)/'block2.eigen.bin').read_bytes()
            m, k = np.frombuffer(raw[:8], '<i4')
            w = np.frombuffer(raw[16:16+4*k], '<f4')
            v = np.frombuffer(raw[16+4*k:], '<f4').reshape(k, m)
            self.assertGreaterEqual(w.sum(), .995*80-1e-3)
            np.testing.assert_allclose(v.T*w @ v, self.r[1], atol=.05)
            pairs = pd.read_csv(Path(d)/'ld-exact-gctb/rsq0.5.pwld', sep=' ')
            self.assertEqual(2*len(pairs), sum((x**2 > .5).sum()-80 for x in self.r[:2]))

    def test_failed_arm_is_kept(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(run, 'BLOCK', 80):
            root = Path(d)
            for k in ('exact', 'shift'):
                np.save(root/f'ld-{k}.npy', self.r)
            pd.DataFrame(dict(snp=np.arange(self.b.size), chrom=1, freq=.3, pos=1,
                              block=np.repeat(np.arange(len(self.b)), 80))).to_csv(
                                  root/'sites.csv', index=False)
            run.simulate(root, 'sparse', 1)
            stand_in = 'test', lambda s, *_: (*[x.ravel() for x in single(
                s.z.to_numpy().reshape(self.b.shape), self.n)], {})
            broken = 'test', lambda *_: 1/0
            needy = 'test', methods.learned(None, 'broken')
            seen = {}

            def spy(role):
                def f(s, *_):
                    seen[role] = set(s)
                    return s.z*0, s.z*0, {}
                return role, f
            with mock.patch.dict(methods.METHODS, susie=stand_in, broken=broken, needy=needy,
                                 open=spy('plain'), told=spy('bound')):
                for ld in ('exact', 'meta'):
                    # Left by an earlier success, and must not be read as this run's answer.
                    stale = root/'sparse-1'/ld/'broken.result'
                    stale.parent.mkdir()
                    stale.write_text('pip,beta\n')
                    run.fit(root, 'sparse-1', ld, ['marginal', 'susie', 'broken', 'needy'], 1)
                    self.assertFalse(stale.exists())
                run.fit(root, 'sparse-1', 'exact', ['open', 'told'], 1)
                # A trait with no signal still scores, on false calls alone.
                run.simulate(root, 'empty', 1)
                run.fit(root, 'empty-1', 'exact', ['marginal', 'susie'], 1)
                run.summarise(root, boots=20)
                # An arm that was never run stops the pooling. It is not left out quietly.
                (root/'empty-1/exact/marginal.json').rename(root/'kept')
                run.simulate(root, 'empty', 2)
                run.fit(root, 'empty-2', 'exact', ['marginal', 'susie'], 1)
                with self.assertRaisesRegex(ValueError, 'empty-1/exact: marginal'):
                    run.summarise(root, boots=20)
            self.assertEqual(seen['bound']-seen['plain'], {'weight', 'wrong'})
            full, part = [pd.read_csv(root/f'sparse-1/{x}/scan.csv').z for x in ('exact', 'meta')]
            self.assertAlmostEqual((full != part).mean(), run.MISSING, delta=.02)
            pooled = pd.read_csv(root/'pooled.csv').set_index(['architecture', 'ld', 'method'])
            self.assertTrue(np.isnan(pooled.ap['empty', 'exact', 'susie']))
            self.assertLessEqual(pooled.false_90['empty', 'exact', 'susie'], 2)
            pooled = pooled.loc['sparse']
            self.assertEqual(pooled.refused['exact', 'needy'], 1)
            self.assertEqual(pooled.failed['exact', 'broken'], 1)
            for method in ('needy', 'broken'):
                row = pooled.loc['exact', method]
                self.assertEqual((row.answered, row.availability), (0, 0))
                self.assertTrue(np.isnan(row.ap_gain_high))
                self.assertTrue(np.isnan(row.log_loss))
            t = pd.read_csv(root/'leaderboard.csv')
            t = t[(t.ld == 'exact') & (t.cell == 'sparse-1')].set_index('method')
            self.assertEqual(t.status.to_dict(), dict(
                marginal='ok', susie='ok', broken='failed', needy='refused', open='ok', told='ok'))
            self.assertIn('needs the broken fit', t.reason['needy'])
            self.assertIn('ZeroDivisionError', t.reason['broken'])
            self.assertTrue(np.isnan(t.miscalibration['marginal']))
            self.assertGreater(t.ap['susie'], t.ap['marginal'])
            self.assertEqual(t.true_90['broken'], 0)
            self.assertNotIn('truth', json.dumps(list(pd.read_csv(root/'sparse-1/scan.csv'))))



class TestScoringIntegrity(unittest.TestCase):
    """A tiny panel with an analytic signal and a second, null block."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = root = Path(self.temp.name)
        self.out = out = root/'sparse-1'/'exact'
        out.mkdir(parents=True)
        for name in ('exact', 'shift'):
            np.save(root/f'ld-{name}.npy', np.tile(np.eye(4), (2, 1, 1)))
        sites = pd.DataFrame(dict(snp=list('abcdefgh'), chrom=[1]*4+[2]*4,
                                  pos=np.arange(8), block=[0]*4+[1]*4))
        sites.to_csv(root/'sites.csv', index=False)
        sites.assign(n=run.N, z=np.arange(1., 9.)).to_csv(out/'scan.csv', index=False)
        b = np.zeros((2, 4))
        b[0, 0] = .03
        np.savez(out.parent/'truth.npz', b=b, kind=(b != 0).astype(int))
        self.job = root, out, 'susie', 12
        self.result = out/'marginal.result'
        self.receipt = out/'marginal.json'
        run.fit(root, 'sparse-1', 'exact', ['marginal'], 1)

    def test_refusal_and_failure_never_nominate_markers(self):
        def refuse(*args):
            raise methods.Refused('cannot estimate')
        with mock.patch.dict(methods.METHODS, no=('test', refuse), crash=('test', lambda *_: 1/0)):
            run.fit(self.root, 'sparse-1', 'exact', ['no', 'crash'], 1)
            rows = {r['method']: r for r in run.assess(self.job)[2]}
        self.assertEqual((rows['no']['status'], rows['crash']['status']), ('refused', 'failed'))
        for name in ('no', 'crash'):
            for p in ('native', 'lead', 'budget'):
                for suffix in ('', '_shift'):
                    self.assertEqual(rows[name]['r2_'+p+suffix], 0)
        # Positive z at every marker makes any tie-break assign nonzero weights.
        with mock.patch.object(score, 'policies', side_effect=AssertionError):
            b = np.array([[.1, 0.]])
            x = np.zeros_like(b)
            r = np.eye(2)[None]
            data = dict(kind=np.array([[1, 0]]), b=b, r=r, shift=r, ref=r, z=b+1, n=run.N)
            data['rivals'] = score.rivals(data)
            _, _, scores = score.evaluate(x, x, data, np.ones((1, 1)), abstained=True)
            self.assertTrue(all(not v.any() for v in scores.values()))
            with self.assertRaises(ValueError):
                score.evaluate(x, b, data, np.ones((1, 1)), abstained=True)
        (self.out/'no.result').write_bytes(self.result.read_bytes())
        with self.assertRaisesRegex(ValueError, 'stale'):
            run.assess(self.job)

    def test_partial_answers_and_incomplete_reference(self):
        # Both methods call the planted effect perfectly in the first cell.
        # One then refuses and another fails on an identical second scan.
        def answer(s, *_):
            p = (s.snp == 'a').to_numpy(float)
            return p, .03*p, {}

        def refuse(*args):
            raise methods.Refused('no answer')

        full = ('test', answer)
        other = self.root/'sparse-2'/'exact'
        other.mkdir(parents=True)
        (other/'scan.csv').write_bytes((self.out/'scan.csv').read_bytes())
        (other.parent/'truth.npz').write_bytes((self.out.parent/'truth.npz').read_bytes())
        with mock.patch.dict(methods.METHODS, susie=full, partial=full, crash=full):
            run.fit(self.root, 'sparse-1', 'exact', ['susie', 'partial', 'crash'], 1)
            with mock.patch.dict(methods.METHODS, partial=('test', refuse),
                                 crash=('test', lambda *_: 1/0)):
                run.fit(self.root, 'sparse-2', 'exact', ['marginal', 'susie', 'partial', 'crash'], 1)
            run.summarise(self.root, boots=10)
            pooled = pd.read_csv(self.root/'pooled.csv').set_index('method')
            self.assertEqual((pooled.loc['susie'].answered, pooled.loc['susie'].availability), (2, 1))
            self.assertEqual(pooled.loc['susie'].ap, 1)
            for name in ('partial', 'crash'):
                row = pooled.loc[name]
                self.assertEqual((row.seeds, row.answered, row.availability), (2, 1, .5))
                self.assertEqual((row.true_90, row.false_90), (1, 0))
                self.assertAlmostEqual(row.r2_native, .5)
                quality = ['ap', 'region_ap', 'beats_tag', 'expected_false_90', 'miscalibration',
                           'fdp_claimed10', 'pip_sum', 'log_loss', 'excess_fdp', 'recall_claimed10']
                self.assertTrue(row[quality].isna().all())
                self.assertTrue(row.filter(like='_gain').isna().all())
            # An incomplete comparator also invalidates gains for a complete method.
            run.summarise(self.root, base='partial', boots=10)
            complete = pd.read_csv(self.root/'pooled.csv').set_index('method').loc['susie']
            self.assertEqual((complete.ap, complete.true_90), (1, 2))
            self.assertTrue(complete.filter(like='_gain').isna().all())

    def test_null_draw_has_no_recall_or_prediction_target(self):
        b = np.array([[.1, 0.], [0., 0.]])
        r = np.tile(np.eye(2), (2, 1, 1))
        data = dict(kind=(b != 0).astype(int), b=b, r=r, shift=r, ref=r, z=b+1, n=run.N)
        data['rivals'] = score.rivals(data)
        boot = np.array([[1., 1.], [0., 2.]])
        with warnings.catch_warnings():
            warnings.simplefilter('error', RuntimeWarning)
            for abstained in (True, False):
                x = np.zeros_like(b) if abstained else b
                m = score.evaluate((x != 0).astype(float), x, data, boot, abstained=abstained)[0]
                for key in ('recall_claimed10', 'r2_native', 'r2_lead', 'r2_budget_shift'):
                    self.assertTrue(np.isnan(m[key][1]), key)
                d, lo, hi = score.contrast(m, m, 'ap')
                if abstained:
                    self.assertTrue(np.isnan(m['recall_claimed10'][0]))
                    self.assertTrue(np.isnan(d))
                else:
                    self.assertEqual(m['recall_claimed10'][0], 1)
                    self.assertEqual(d, 0.)
                self.assertTrue(np.isnan(lo) and np.isnan(hi))

    def test_fold_boundary_and_common_scale(self):
        scan = pd.read_csv(self.out/'scan.csv')
        for col in ['chrom', 'n']:
            bad = scan.copy()
            bad.loc[0, col] += 1
            bad.to_csv(self.out/'scan.csv', index=False)
            bad[['snp', 'block', 'chrom', 'pos']].to_csv(self.root/'sites.csv', index=False)
            with self.assertRaises(ValueError):
                receipts.scan_input(self.out, (2, 4, 4))

    def test_scan_identity_and_order(self):
        scan = self.out/'scan.csv'
        original = scan.read_bytes()
        panel = pd.read_csv(scan)
        panel.iloc[::-1].to_csv(scan, index=False)
        with self.assertRaisesRegex(ValueError, 'marker order'):
            run.assess(self.job)
        panel.assign(z=0.).to_csv(scan, index=False)
        with self.assertRaisesRegex(ValueError, 'scan or receipt'):
            run.assess(self.job)
        scan.write_bytes(original)
        rec = json.loads(self.receipt.read_text())
        for field in ('cell', 'method', 'ld', 'status'):
            self.receipt.write_text(json.dumps({**rec, field: 'other'}))
            with self.assertRaisesRegex(ValueError, 'identity or status'):
                run.assess(self.job)

    def test_result_identity_and_values(self):
        d = pd.read_csv(self.result)
        self.result.write_text(self.result.read_text()+'\n')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            run.assess(self.job)
        # The schema must reject malformed files even with a matching checksum.
        rec = json.loads(self.receipt.read_text())
        for altered in (d[::-1], d.iloc[1:], d.assign(pip=2), d.assign(beta=np.inf)):
            altered.to_csv(self.result, index=False)
            rec['result_sha256'] = receipts.digest(self.result.read_bytes())
            self.receipt.write_text(json.dumps(rec))
            with self.assertRaisesRegex(ValueError, 'invalid result'):
                run.assess(self.job, allow_legacy=True)

    def test_ld_identity(self):
        path = self.root/'ld-exact.npy'
        matrix = np.load(path)
        matrix[0, 1, 0] = matrix[0, 0, 1] = .1
        np.save(path, matrix)
        with self.assertRaisesRegex(ValueError, 'LD'):
            run.assess(self.job, allow_legacy=True)

    def test_previous_receipt_requires_explicit_replay(self):
        rec = json.loads(self.receipt.read_text())
        rec['format'] = 'arena-fit/v2'
        rec.pop('ld_sha256')
        self.receipt.write_text(json.dumps(rec))
        with self.assertRaisesRegex(ValueError, 'allow-legacy'):
            run.assess(self.job)
        self.assertEqual(run.assess(self.job, allow_legacy=True)[2][0]['status'], 'ok')

    def test_legacy_is_explicit(self):
        rec = json.loads(self.receipt.read_text())
        for key in ('format', 'scan_sha256', 'result_sha256', 'ld_sha256'):
            rec.pop(key)
        self.receipt.write_text(json.dumps(rec))
        pd.read_csv(self.result)[['pip', 'beta']].to_csv(self.result, index=False)
        with self.assertRaisesRegex(ValueError, 'allow-legacy'):
            run.assess(self.job)
        self.assertEqual(run.assess(self.job, allow_legacy=True)[2][0]['status'], 'ok')

    def test_plain_answer_cannot_change_after_learning(self):
        with mock.patch.dict(methods.METHODS, susie=('plain', methods.marginal),
                             susie_learned=('learned', methods.marginal)):
            run.fit(self.root, 'sparse-1', 'exact', ['susie', 'susie_learned'], 1)
            (self.out/'susie.result').write_bytes(self.result.read_bytes()+b'\n')
            with self.assertRaisesRegex(ValueError, 'checksum'):
                run.assess(self.job)
            run.fit(self.root, 'sparse-1', 'exact', ['susie_learned'], 1)
            rec = json.loads((self.out/'susie_learned.json').read_text())
            self.assertEqual(rec['status'], 'failed')
            self.assertIn('checksum', rec['reason'])
            run.fit(self.root, 'sparse-1', 'exact', ['susie', 'susie_learned'], 1)
            with mock.patch.dict(methods.METHODS, susie=('plain', lambda s, *_: (s.z*0, s.z, {}))):
                run.fit(self.root, 'sparse-1', 'exact', ['susie'], 1)
            with self.assertRaisesRegex(ValueError, 'plain fit changed'):
                run.assess(self.job)

    def test_versioned_tables_preserve_historical_outputs(self):
        old = {self.root/f'{name}.csv': b'region_ap\n0.4\n'
               for name in ('leaderboard', 'pooled', 'audit')}
        for path, content in old.items():
            path.write_bytes(content)
        with self.assertRaisesRegex(FileExistsError, 'score-dir'):
            run.summarise(self.root, base='marginal', boots=10)
        dest = self.root/'diagnostics'/'v2'
        run.summarise(self.root, base='marginal', boots=10, score_dir=dest)
        for path, content in old.items():
            self.assertEqual(path.read_bytes(), content)
        for key in ('pooled', 'leaderboard'):
            d = pd.read_csv(dest/f'{key}.csv')
            # Without small effects the two definitions agree exactly.
            np.testing.assert_array_equal(d.region_ap, d.region_ap_v1)
        controls = pd.read_csv(dest/'audit.csv')
        self.assertEqual(len(controls), 65)
        self.assertEqual((controls.metric == 'region_ap_v1').sum(), 5)
        self.assertEqual((controls.metric == 'region_ap').sum(), 5)

    def test_frozen_grid_catches_missing_cell_before_publish(self):
        path = self.root/'grid.csv'
        path.write_text('cell,ld,method\nsparse-1,exact,marginal\n')
        run.summarise(self.root, base='marginal', boots=10, expected_grid=path)
        old = {p: p.read_bytes() for p in self.root.glob('*.csv') if p != path}
        for row, error in [('sparse-2,exact,marginal', 'missing'), ('sparse-1,exact,marginal',
                                                                  'unique')]:
            path.write_text('cell,ld,method\nsparse-1,exact,marginal\n'+row+'\n')
            with self.assertRaisesRegex(ValueError, error):
                run.summarise(self.root, base='marginal', boots=10, expected_grid=path)
            for p, b in old.items():
                self.assertEqual(p.read_bytes(), b)


class TestCoverage(unittest.TestCase):
    def test_likelihood(self):
        from overlap import transform
        r = np.array([[1., .63, .4], [.63, 1., .7], [.4, .7, 1.]])
        z = np.array([2., 1., -.7])
        design = np.sqrt([250, 1000, 750])[:, None]*r
        # Construct noise explicitly from independent cohort vectors.
        u = np.diag([1., .5, 0.])
        v = np.diag([0., np.sqrt(.75), 1.])
        c = u@r@u + v@r@v
        zz, rr, info = transform(z, r, [[250, 0], [250, 750], [0, 750]])
        for beta in (np.array([.1, 0., -.3]), np.array([0., .1, .2])):
            h = design @ beta
            expected = (z-h/2) @ np.linalg.solve(c, h)
            b = beta*np.sqrt(info)
            self.assertAlmostEqual(expected, zz@b-b@rr@b/2)
        zz, rr, info = transform(z, r, [[250, 750]]*3)
        np.testing.assert_allclose(zz, z)
        np.testing.assert_allclose(rr, r)
        np.testing.assert_allclose(info, 1000)
        for sizes in ([[250, 0], [0, 0], [0, 750]], [[250, 0], [200, 750], [0, 750]]):
            with self.assertRaises(ValueError):
                transform(z, r, sizes)

    def test_same_observations(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(run, 'BLOCK', 60):
            root = Path(d)
            r = np.tile(.3+.7*np.eye(60), (4, 1, 1))
            np.save(root/'ld-exact.npy', r)
            pd.DataFrame(dict(snp=np.arange(240), chrom=1, freq=.3, pos=1,
                              block=np.repeat(np.arange(4), 60))).to_csv(
                                  root/'sites.csv', index=False)
            run.simulate(root, 'sparse', 3)
            with self.assertRaisesRegex(ValueError, 'run cover'):
                run.fit(root, 'sparse-3', 'covered', ['marginal'], 1)
            run.cover(root, 'sparse-3')
            run.fit(root, 'sparse-3', 'covered', ['marginal'], 1)
            out = root/'sparse-3'/'covered'
            a = pd.read_csv(out/'observed.csv')
            np.testing.assert_allclose(a.z, run.view(root, 'sparse-3', 'meta').z)
            self.assertEqual(set(a.n), {run.N//2, run.N})
            self.assertTrue(a.n.eq(a.cohort_a+a.cohort_b).all())
            s = pd.read_csv(out/'scan.csv')
            self.assertTrue({'kind', 'weight', 'b'}.isdisjoint(s.columns))
            d = pd.read_csv(out/'marginal.result')
            np.testing.assert_allclose(d.beta, s.z/np.sqrt(s.information))
            with self.assertRaises(FileExistsError):
                run.cover(root, 'sparse-3')

if __name__ == '__main__':
    unittest.main()
