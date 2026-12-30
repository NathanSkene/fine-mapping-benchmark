"""Powered cross-method arena. Same scans, same LD, every method.

run.py panel ROOT --bfile PREFIX --samples TABLE [--blocks 200]
run.py simulate ROOT --seed S [--architecture sparse|clustered|polygenic|empty]
run.py cover ROOT --cell ARCH-SEED
run.py fit ROOT --cell ARCH-SEED --ld exact|4000|500|meta|covered --methods susie,fb,...
run.py score ROOT [--expected-grid GRID.csv] [--allow-legacy] [--score-dir DIR]
"""
import argparse
from functools import partial
import json
from multiprocessing import Pool
import os
from pathlib import Path
import sys
import time
import warnings

import numpy as np
import pandas as pd

import decoys
import population
import overlap
import score
import receipts

BLOCK, GENOME, H2, N = 600, 2304, .5, 100_000
REFERENCES = (4000, 500)
MARK, ENRICHMENT = .05, 20.
MISSING = .25  # share of variants absent from one cohort in the meta condition


def build(job):
    """Known and sampled LD for one block. Seeded per block, so worker count is irrelevant."""
    root, b, own, other, pos = job
    own, other = [np.where(np.isnan(x), np.nanmean(x, 0), x) for x in (own, other)]
    ld = {k: np.load(root/f'ld-{k}.npy', mmap_mode='r+') for k in ('exact', *REFERENCES, 'shift')}
    ld['exact'][b], sd = population.exact(own, pos)
    r, sd2 = population.exact(other, pos)
    # Covariance of discovery-standardised genotypes in the shifted population.
    ld['shift'][b] = r*np.outer(sd2/sd, sd2/sd)
    for k in REFERENCES:
        ld[k][b] = population.reference(own, pos, k, np.random.default_rng([20261228, k, b]))


def panel(root, bfile, samples, blocks, workers, discovery='EUR', shift='EAS'):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'genome'))
    from prepare import read_bed, unpack
    root.mkdir(parents=True)
    fam = pd.read_csv(f'{bfile}.fam', sep=r'\s+', header=None, dtype=str)
    who = pd.read_csv(samples, sep='\t', dtype=str).set_index('sample.ID')['Super Population']
    group = who.reindex(fam[1]).to_numpy()
    bim = pd.read_csv(f'{bfile}.bim', sep=r'\s+', header=None)
    raw = read_bed(Path(f'{bfile}.bed'), len(fam), len(bim))
    # Equal spacing over the autosomes, skipping HLA and leaving room at chromosome ends.
    window = 4*BLOCK
    left = bim.groupby(0).cumcount(ascending=False).to_numpy()
    ok = np.flatnonzero((bim[0] <= 22) & (left >= window) &
                        ~((bim[0] == 6) & bim[3].between(22e6, 34e6)))
    starts = ok[np.linspace(0, len(ok)-1, blocks).astype(int)]
    for k in ('exact', *REFERENCES, 'shift'):
        np.lib.format.open_memmap(root/f'ld-{k}.npy', 'w+', float, (blocks, BLOCK, BLOCK))
    sites = []

    def jobs():
        for b, first in enumerate(starts):
            g = unpack(np.asarray(raw[first:first+window]), np.arange(len(fam))).astype(float)
            g[g < 0] = np.nan
            own, other = g[group == discovery], g[group == shift]
            f = np.nanmean(own, 0)/2
            use = np.flatnonzero(np.minimum(f, 1-f) >= .01)[:BLOCK]
            if len(use) != BLOCK:
                raise ValueError(f'too few common variants in block {b}')
            pos = bim[3].iloc[first+use].to_numpy(float)
            sites.append(pd.DataFrame(dict(snp=[f'b{b}v{j}' for j in range(BLOCK)], block=b,
                                           chrom=bim[0].iloc[first], pos=pos.astype(int),
                                           freq=f[use])))
            yield root, b, own[:, use], other[:, use], pos
    with Pool(workers) as pool:
        for _ in pool.imap_unordered(build, jobs()):
            pass
    pd.concat(sites).to_csv(root/'sites.csv', index=False)
    (root/'panel.json').write_text(json.dumps(dict(discovery=discovery, shift=shift,
        people=int((group == discovery).sum()), blocks=blocks, scale=population.SCALE)))


def simulate(root, architecture, seed):
    cell = root/f'{architecture}-{seed}'
    cell.mkdir()
    d, r = pd.read_csv(root/'sites.csv'), np.load(root/'ld-exact.npy', mmap_mode='r')
    rng = np.random.default_rng([seed, list(population.PARTS).index(architecture)])
    (b, z), kind = np.zeros((2, len(r), BLOCK)), np.zeros((len(r), BLOCK), int)
    d['mark'] = population.marks(len(d), MARK, 10 if architecture == 'clustered' else 1, rng)
    d['weight'] = np.where(d.mark, ENRICHMENT, 1.)
    d['weight'] /= d.weight.mean()
    d['wrong'] = d.groupby('block').weight.transform(lambda x: rng.permutation(x))
    for i in range(len(r)):
        w = d.weight.to_numpy()[i*BLOCK:(i+1)*BLOCK]
        b[i], kind[i] = population.effects(w, architecture, H2/GENOME, rng)
        z[i] = population.scan(r[i], b[i], N, rng)
    np.savez(cell/'truth.npz', b=b, kind=kind)
    count = sum(c for c, _ in population.PARTS[architecture])
    (cell/'architecture.json').write_text(json.dumps(dict(
        fraction=count/BLOCK, budget=len(r)*H2/GENOME)))
    # Methods read scan.csv. Only bound arms are handed settings.csv.
    d[['weight', 'wrong']].to_csv(cell/'settings.csv', index=False)
    d.drop(columns=['weight', 'wrong']).assign(z=z.ravel(), n=N).to_csv(
        cell/'scan.csv', index=False)


def matrices(root, ld, cell=None):
    if ld == 'covered':
        return root/cell/ld/'ld-covered.npy'
    return root/f"ld-{'exact' if ld == 'meta' else ld}.npy"


def view(root, cell, ld):
    """The scan a method sees in one condition."""
    d = pd.read_csv(root/cell/'scan.csv')
    if ld in ('meta', 'covered'):
        architecture, seed = cell.split('-')
        rng = np.random.default_rng([int(seed), list(population.PARTS).index(architecture), 1])
        gone = np.where(rng.random(len(d)) < MISSING, rng.choice([-1, 1], len(d)), 0)
        z, r = d.z.to_numpy().reshape(-1, BLOCK), np.load(matrices(root, 'exact'), mmap_mode='r')
        d['z'] = np.concatenate([population.meta(z[i], r[i], g, rng)
                                 for i, g in enumerate(gone.reshape(z.shape))])
        if ld == 'covered':
            d['cohort_a'] = (gone != -1)*(N//2)
            d['cohort_b'] = (gone != 1)*(N//2)
            d['n'] = d.cohort_a+d.cohort_b
    return d


def cover(root, cell):
    """Prepare one new cell before running any adapters. Never read truth."""
    out = root/cell/'covered'
    out.mkdir()
    d = view(root, cell, 'covered')
    d.to_csv(out/'observed.csv', index=False)
    source = np.load(matrices(root, 'exact'), mmap_mode='r')
    target = np.lib.format.open_memmap(matrices(root, 'covered', cell), mode='w+',
                                       dtype=float, shape=source.shape)
    if (len(d) != len(source)*source.shape[1]
            or not np.array_equal(d.block, np.repeat(np.arange(len(source)), source.shape[1]))
            or not d.snp.is_unique):
        raise ValueError('invalid block or marker alignment')
    d['information'] = np.nan
    d['z'] = d.z.astype(float)
    for b, block in d.groupby('block'):
        zz, rr, info = overlap.transform(block.z, source[b], block[['cohort_a', 'cohort_b']])
        target[b] = rr
        d.loc[block.index, 'z'] = zz
        d.loc[block.index, 'information'] = info
    target.flush()
    # A common reference scale for methods with a scalar sample size.
    # beta_reference = sqrt(information / N) * beta_original.
    d['observed_n'] = d.n
    d['n'] = N
    d.to_csv(out/'scan.tmp', index=False)
    (out/'scan.tmp').replace(out/'scan.csv')


def fit(root, cell, ld, names, threads):
    from methods import METHODS, Refused
    if ld == 'covered' and not (root/cell/ld/'scan.csv').exists():
        raise ValueError('run cover before fitting covered scans')
    out = root/cell/ld
    out.mkdir(exist_ok=True)
    if not (out/'scan.csv').exists():
        # Parallel fits share this file, so it must appear complete or not at all.
        part = out/f'scan.{os.getpid()}'
        view(root, cell, ld).to_csv(part, index=False)
        part.replace(out/'scan.csv')
    shape = np.load(matrices(root, ld, cell), mmap_mode='r').shape
    scan, scan_hash = receipts.scan_input(out, shape)
    ld_path = matrices(root, ld, cell)
    ld_hash = receipts.ld_digest(ld_path)
    panel = ld_path.stat()
    if len(set(names)) != len(names) or any(name not in METHODS for name in names):
        raise ValueError('expected distinct registered methods')
    for name in names:
        start = time.time()
        record = dict(cell=cell, ld=ld, method=name, status='ok', reason='',
                      format=receipts.VERSION, scan_sha256=scan_hash, ld_sha256=ld_hash)
        for old in ('json', 'result', 'snpRes'):  # A failed rerun must not leave the last answer behind.
            (out/f'{name}.{old}').unlink(missing_ok=True)
        try:
            role, method = METHODS[name]
            given = scan.copy()
            if name in receipts.PARENTS:
                parent = receipts.PARENTS[name]
                if not (out/f'{parent}.result').exists():
                    raise Refused(f'needs the {parent} fit, which gave no answer')
                rec, parent_fit = receipts.read_fit(out, parent, scan, scan_hash, ld_hash)
                given['_parent_pip'] = parent_fit.pip
                record['parent_sha256'] = rec['result_sha256']
            if role == 'bound':
                given = pd.concat([scan, pd.read_csv(root/cell/'settings.csv')], axis=1)
            pip, beta, notes = method(given, ld_path, out, threads)
            current = ld_path.stat()
            if (current.st_dev != panel.st_dev or current.st_ino != panel.st_ino
                    or current.st_mtime_ns != panel.st_mtime_ns
                    or current.st_ctime_ns != panel.st_ctime_ns):
                raise ValueError('LD changed during fitting')
            if any(np.shape(x) != (len(scan),) for x in (pip, beta)):
                raise ValueError('expected one probability and effect per marker')
            if ld == 'covered':
                # Only FB consumes the actual information diagonal natively.
                if not name.startswith('fb'):
                    beta = np.asarray(beta)*np.sqrt(scan.n/scan.information)
                notes['coverage_adjusted'] = True
            d = pd.DataFrame(dict(pip=np.asarray(pip), beta=np.asarray(beta)))
            if len(d) != len(scan) or not np.isfinite(d).all().all() or not d.pip.between(
                    0, 1+1e-9).all():
                raise ValueError('incomplete or invalid output')
            record['notes'] = json.dumps(notes)
            part = out/f'{name}.{os.getpid()}.tmp'
            d.insert(0, 'snp', scan.snp)
            d.assign(pip=d.pip.clip(0, 1)).to_csv(part, index=False)
            fingerprint = receipts.digest(part.read_bytes())
            part.replace(out/f'{name}.result')
            record['result_sha256'] = fingerprint
        except Exception as e:
            record.update(status='refused' if isinstance(e, Refused) else 'failed',
                          reason=f'{type(e).__name__}: {e}'[:300])
        record['seconds'] = round(time.time()-start, 1)
        part = out/f'{name}.{os.getpid()}.tmp'
        part.write_text(json.dumps(record))
        part.replace(out/f'{name}.json')
        print(record, flush=True)


def planted(root, pip, beta, data, boot):
    """Decoys built from one real method, and the size of cohort that separates them."""
    rng, causal, n = np.random.default_rng(5), data['kind'] > 0, len(pip)

    def each(f):
        return map(np.array, zip(*[f(i) for i in range(n)]))
    arms = dict(
        base=(pip, beta), oracle=decoys.oracle(data['b']),
        swap=each(lambda i: decoys.swap(pip[i], beta[i], causal[i], data['r'][i])),
        swap_quarter=each(
            lambda i: decoys.swap(pip[i], beta[i], causal[i], data['r'][i], .25, rng)),
        shuffle=each(lambda i: decoys.shuffle(pip[i], beta[i], rng)),
        overconfident=decoys.overconfident(pip, beta))
    arms = {k: score.evaluate(*v, data, boot) for k, v in arms.items()}
    a, need = score.audit({k: v[0] for k, v in arms.items()}), {}
    for x, y in {*zip(a.better, a.worse)}:
        for suffix, mat in (('', data['r']), ('_shift', data['shift'])):
            for name in ('native', 'budget', 'lead'):
                wx, wy = arms[x][2][name], arms[y][2][name]
                cross = sum(p @ m @ q for p, m, q in zip(wx, mat, wy))
                need[x, y, f'r2_{name}{suffix}'] = score.cohort(
                    arms[x][1][name+suffix], arms[y][1][name+suffix], cross, H2)
    return a.assign(people_needed=[need.get(k) for k in zip(a.better, a.worse, a.metric)])


def assess(job, *, allow_legacy=False):
    """Score one condition of one scan."""
    root, folder, base, boots = job
    from methods import METHODS
    exact, shift, ref = [np.load(p, mmap_mode='r') for p in (
        root/'ld-exact.npy', root/'ld-shift.npy', matrices(root, folder.name, folder.parent.name))]
    scan, scan_hash = receipts.scan_input(folder, ref.shape)
    ld_hash = receipts.ld_digest(matrices(root, folder.name, folder.parent.name))
    with np.load(folder.parent/'truth.npz') as truth:
        b, kind = truth['b'], truth['kind']
    if (exact.shape != ref.shape or shift.shape != ref.shape or b.shape != ref.shape[:2]
            or kind.shape != b.shape or not np.isfinite(b).all()
            or not np.isin(kind, [0, 1, 2]).all() or not np.array_equal(kind > 0, b != 0)):
        raise ValueError(f'{folder}: inconsistent truth or LD dimensions')
    data = dict(b=b, kind=kind, z=scan.z.to_numpy().reshape(b.shape), n=N, r=exact,
                shift=shift, ref=ref)
    if 'information' in scan:
        data['effect_scale'] = np.sqrt(N/scan.information.to_numpy()).reshape(b.shape)
    # Only the prediction changes across methods, policies and decoys.
    # Scope both LD products to this assessment, never to a shared panel.
    data['truth_projection'] = {
        suffix: np.einsum('ijk,ik->ij', mat, b)
        for suffix, mat in (('', exact), ('_shift', shift))
    }
    data['rivals'] = score.rivals(data)
    boot, rows, draws, audit = score.resamples(len(b), boots), [], {}, None
    native = {}
    for file in sorted(folder.glob('*.json')):
        name = file.stem
        rec, d = receipts.read_fit(folder, name, scan, scan_hash, ld_hash, allow_legacy=allow_legacy)
        # Without an answer a method made no calls. It scores as an abstention and keeps its row.
        pip, beta = np.zeros((2, *b.shape))
        if d is not None:
            pip, beta = [d[c].to_numpy().reshape(b.shape) for c in ('pip', 'beta')]
        m, parts, scores = score.evaluate(pip, beta, data, boot, abstained=d is None)
        native[name] = parts, scores['native']
        if name == 'marginal':
            m.update({q: np.full(boots+1, np.nan) for q in score.POSTERIOR})
        if name == base and rec['status'] == 'ok' and b.any():
            audit = planted(root, pip, beta, data, boot).assign(cell=folder.parent.name, ld=folder.name)
        rows.append(rec | dict(role=METHODS.get(name, ('test',))[0]) |
                    {q: v[0] for q, v in m.items()})
        draws[name] = m
    # Held-out people needed to tell each method from the base by prediction.
    for rec in rows if base in native and b.any() else ():
        for suffix, mat in (('', exact), ('_shift', shift)):
            (p, w), (q, v) = native[rec['method']], native[base]
            rec['people_to_separate'+suffix] = score.cohort(
                p['native'+suffix], q['native'+suffix],
                sum(x @ y @ z for x, y, z in zip(w, mat, v)), H2)
    return folder.parent.name, folder.name, rows, draws, audit


def summarise(root, base='susie', boots=500, workers=1, *, expected_grid=None,
              allow_legacy=False, score_dir=None):
    dest = root if score_dir is None else Path(score_dir)
    # Historical files used region_ap for the old definition. Never silently
    # replace them with tables where that same column has a different meaning.
    previous = [dest/f'{name}.csv' for name in ('leaderboard', 'pooled', 'audit')]
    if any(p.exists() for p in previous):
        if (not all(p.is_file() for p in previous)
                or any('region_ap_v1' not in pd.read_csv(p, nrows=0) for p in previous[:2])):
            raise FileExistsError('older or incomplete tables, choose a fresh --score-dir')
    jobs = [(root, f, base, boots) for f in sorted(root.glob('*-*/*')) if f.is_dir()
            and (f.parent/'truth.npz').exists()]
    receipts.check_grid([job[1] for job in jobs], expected_grid)
    if allow_legacy:
        warnings.warn('Legacy results lack LD checksums. Positional files also lack scan and row checks.')
    task = partial(assess, allow_legacy=allow_legacy)
    with Pool(workers) as pool:
        done = pool.map(task, jobs, chunksize=1) if workers > 1 else [task(j) for j in jobs]
    # Seeds share LD blocks, so one block resample is applied to every seed before averaging.
    pooled = []
    for key in sorted({(d[0].split('-')[0], d[1]) for d in done}):
        runs = [d for d in done if (d[0].split('-')[0], d[1]) == key]
        gaps = [f'{d[0]}/{d[1]}: {name}' for d in runs for name in
                {base}.union(*[x[3] for x in runs])-set(d[3])]
        if gaps:  # Never average a method over fewer scans than its rivals.
            raise ValueError(f'arms not run: {sorted(gaps)}')
        for name in runs[0][3]:
            row = dict(architecture=key[0], ld=key[1], method=name, seeds=len(runs), **{
                s: sum(x['status'] == s for d in runs for x in d[2] if x['method'] == name)
                for s in ('refused', 'failed')})
            row['answered'] = row['seeds'] - row['refused'] - row['failed']
            row['availability'] = row['answered']/row['seeds']
            row['role'] = next(x['role'] for x in runs[0][2] if x['method'] == name)
            for q in runs[0][3][name]:
                # Ordinary reductions propagate missing quality metrics from either
                # arm. Never switch to an answered-only denominator for a gain.
                f = np.sum if q.endswith('_90') else np.mean
                mine, theirs = [f([d[3][k][q] for d in runs], 0) for k in (name, base)]
                row[q] = mine[0]
                if q in (score.PRIMARY, 'beats_tag') and name != base:
                    row[q+'_gain'], row[q+'_gain_low'], row[q+'_gain_high'] = score.contrast(
                        {q: mine}, {q: theirs}, q)
            pooled.append(row)
    # A failed grid or receipt check must leave all previous tables untouched.
    audits = [d[4] for d in done if d[4] is not None]
    tables = dict(leaderboard=pd.DataFrame([x for d in done for x in d[2]]),
                  audit=pd.concat(audits) if audits else pd.DataFrame(columns=['cell', 'ld']),
                  pooled=pd.DataFrame(pooled))
    dest.mkdir(exist_ok=True, parents=True)
    for name, table in tables.items():
        part = dest/f'{name}.{os.getpid()}.tmp'
        table.to_csv(part, index=False)
        part.replace(dest/f'{name}.csv')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument('step', choices=['panel', 'simulate', 'cover', 'fit', 'score'])
    cli.add_argument('root', type=Path)
    cli.add_argument('--bfile')
    cli.add_argument('--samples')
    cli.add_argument('--blocks', type=int, default=200)
    cli.add_argument('--seed', type=int)
    cli.add_argument('--architecture', default='sparse', choices=list(population.PARTS))
    cli.add_argument('--cell')
    cli.add_argument('--ld', default='exact')
    cli.add_argument('--methods', default='marginal,susie')
    cli.add_argument('--threads', type=int, default=3)
    cli.add_argument('--expected-grid', type=Path, help='registered cell,ld,method CSV for score')
    cli.add_argument('--allow-legacy', action='store_true', help='score old positional results')
    cli.add_argument('--score-dir', type=Path, help='destination for the three scoring tables')
    a = cli.parse_args()
    if a.step == 'panel':
        panel(a.root, a.bfile, a.samples, a.blocks, a.threads)
    elif a.step == 'simulate':
        simulate(a.root, a.architecture, a.seed)
    elif a.step == 'cover':
        cover(a.root, a.cell)
    elif a.step == 'fit':
        fit(a.root, a.cell, a.ld, a.methods.split(','), a.threads)
    else:
        summarise(a.root, workers=a.threads, expected_grid=a.expected_grid,
                  allow_legacy=a.allow_legacy, score_dir=a.score_dir)
