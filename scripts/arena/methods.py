"""One adapter per method. Every adapter sees only z, N, LD and annotations.

Executables come from the environment so the repository pins nothing private:
RSCRIPT, GCTB, FM_SPARSE (Functional BEATRICE checkout), FM_INF (author source).
"""
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1', OMP_NUM_THREADS='1')


class Refused(RuntimeError):
    """The method looked at the scan and declined to answer. Anything else is a crash."""


def call(args, log, **kw):
    with open(log, 'w') as f:
        code = subprocess.run([str(a) for a in args], stdout=f, stderr=subprocess.STDOUT,
                              env=ENV, **kw).returncode
    if code:
        lines = Path(log).read_text().strip().splitlines() or ['no output']
        raise RuntimeError(f'exit {code}: {lines[-1]}')


def marginal(scan, ld, out, threads):
    """Reference ranking. A rank is not a posterior, so its PIP metrics are blanked."""
    return abs(scan.z).rank()/(len(scan)+1), scan.z/np.sqrt(scan.n), {}


def susie(scan, ld, out, threads, weights=None, name=None):
    dest = out/(name or weights or 'susie')
    source = out/'scan.csv'
    if weights:
        source = Path(f'{dest}-scan.csv')
        scan.to_csv(source, index=False)
    call([os.environ.get('RSCRIPT', 'Rscript'), HERE/'susie.R', ld, source,
          f'{dest}.csv', threads]+([weights] if weights else []), f'{dest}.log')
    d = pd.read_csv(f'{dest}.csv').sort_values('i')
    assert np.array_equal(d.i, np.arange(1, len(scan)+1))
    return d.pip, d.beta, dict(unconverged=int((~d.ok).sum()*scan.block.nunique()/len(d)))


def susieinf(scan, ld, out, threads):
    sys.path.insert(0, os.environ['FM_INF'])
    from susieinf.susieinf import susie as fit
    stuck = 0
    r, m = np.load(ld, mmap_mode='r'), int((scan.block == 0).sum())
    z, n = scan.z.to_numpy().reshape(-1, m), int(scan.n.iloc[0])
    pip, beta = np.zeros_like(z), np.zeros_like(z)
    for i in range(len(z)):
        s = fit(z[i], 1, n, 10, LD=np.array(r[i]), method='moments', verbose=False)
        if not s['converged']:  # As the author's wrapper does.
            stuck += 1
            s = fit(z[i], 1, n, 10, LD=np.array(r[i]), method='moments', est_tausq=False,
                    verbose=False)
        pip[i] = 1-np.prod(1-s['PIP'], axis=1)
        beta[i] = (s['mu']*s['PIP']).sum(1)+s['alpha']
    return pip.ravel(), beta.ravel(), dict(unconverged=stuck)


def tags(r, names):
    """Pairs above r2 0.5, which GWFM's tempered sampler needs."""
    lines = ['SNP1 SNP2 LDcorrelation\n']
    for i in range(len(r)):
        x, ids = np.triu(np.array(r[i]), 1), names[i*r.shape[1]:(i+1)*r.shape[1]]
        lines += [f'{ids[b]} {ids[a]} {x[a, b]:.6f}\n' for a, b in np.argwhere(x**2 > .5)]
    return ''.join(lines)


def write_tags(path, r, names):
    """Opt-in native pair export for a C-order .npy stack opened by eigen()."""
    exe = os.environ.get('FM_LDTAGS')
    if not exe:
        path.write_text(tags(r, names))
        return
    if (not isinstance(r, np.memmap) or r.dtype != '<f8' or not r.flags.c_contiguous
            or r.ndim != 3 or r.shape[1] != r.shape[2] or len(names) != np.prod(r.shape[:2])):
        raise ValueError('native LD tags need complete little-endian float64 blocks')
    labels = '\n'.join(map(str, names))+'\n'
    if labels.count('\n') != len(names) or '\r' in labels:
        raise ValueError('unexpected newline in marker ID')
    req = struct.pack('<QQ', r.offset, r.shape[1])+labels.encode()
    # eigen() publishes ldm.info only after all component files have succeeded.
    with path.open('wb') as out:
        subprocess.run([exe, r.filename], input=req, stdout=out, check=True)


def eigen(ld, scan, freq):
    """Write GCTB's eigen LD from the matrices the other methods read."""
    dest = Path(str(ld)[:-4]+'-gctb')
    size = Path(ld).stem.split('-')[1]
    panel_n = int(size) if size.isdigit() else int(scan.n.iloc[0])
    if (dest/'ldm.info').exists():
        return dest
    dest.mkdir(exist_ok=True)
    r, m = np.load(ld, mmap_mode='r'), int((scan.block == 0).sum())
    for i in range(len(r)):
        w, v = np.linalg.eigh(np.array(r[i]))
        w, v = w[::-1], v[:, ::-1]
        total = w[w > 0].sum()
        k = min(int(np.searchsorted(np.cumsum(np.maximum(w, 0))/total, .995))+1, (w > 1e-8).sum())
        with (dest/f'block{i+1}.eigen.bin').open('wb') as f:
            f.write(struct.pack('<iiff', m, k, total, .995))
            f.write(w[:k].astype('<f4').tobytes()+v[:, :k].T.astype('<f4').tobytes())
    write_tags(dest/'rsq0.5.pwld', r, scan.snp.to_numpy())
    ix = np.arange(len(scan))
    pd.DataFrame(dict(Chrom=scan.chrom, ID=scan.snp, Index=ix % m, GenPos=0, PhysPos=scan.pos,
                      A1='A', A2='C', A1Freq=freq, N=panel_n, Block=scan.block+1)
                 ).to_csv(dest/'snp.info', sep='\t', index=False)
    first = scan[ix % m == 0]
    pd.DataFrame(dict(Block=first.block+1, Chrom=first.chrom, StartSnpIdx=ix[ix % m == 0],
                      StartSnpID=first.snp, EndSnpIdx=ix[ix % m == m-1],
                      EndSnpID=scan.snp[ix % m == m-1].values, NumSnps=m)
                 ).to_csv(dest/'ldm.info', sep='\t', index=False)
    return dest


def gctb(scan, ld, out, threads, mode, name, annotated=True):
    f, n = scan.freq, scan.n
    se = 1/np.sqrt(2*f*(1-f)*(n+scan.z**2))
    ma = dict(SNP=scan.snp, A1='A', A2='C', freq=f, b=scan.z*se, se=se,
              p=2*norm.sf(abs(scan.z)), N=n)
    pd.DataFrame(ma).to_csv(out/f'{name}.ma', sep='\t', index=False)
    args = [os.environ['GCTB'], *mode, '--ldm-eigen', eigen(ld, scan, f),
            '--gwas-summary', out/f'{name}.ma', '--seed', 47, '--thread', threads,
            '--out', out/name]
    if annotated:
        pd.DataFrame(dict(SNP=scan.snp, Intercept=1, mark=scan.mark)).to_csv(
            out/f'{name}.annot', sep='\t', index=False)
        args += ['--annot', out/f'{name}.annot']
    call(args, out/f'{name}.log')
    if not (out/f'{name}.snpRes').exists():  # GCTB exits 0 on some errors.
        text = (out/f'{name}.log').read_text().splitlines()
        raise RuntimeError(next((x for x in text if x.startswith('Error')), 'no result'))
    d = pd.read_csv(out/f'{name}.snpRes', sep=r'\s+').set_index('Name').reindex(scan.snp)
    # Variants GCTB drops as inconsistent with the LD receive no call.
    sign = np.where(d.A1 == 'C', -1, 1)
    per_sd = np.sqrt(2*f*(1-f)).to_numpy()
    return (d.PIP.fillna(0).to_numpy(), (d.A1Effect.fillna(0)*sign).to_numpy()*per_sd,
            dict(dropped=int(d.PIP.isna().sum())))


def fb(scan, ld, out, threads, name='fb', odds=None, given=False, external=False,
       fold_odds=False):
    """Diffuse Functional BEATRICE, with its own cross-fitted scale or the simulated one."""
    root = out/name
    root.mkdir()
    r, rows, n = np.load(ld, mmap_mode='r'), [], int(scan.n.iloc[0])
    for b, d in scan.groupby('block'):
        base = root/str(b)
        np.save(f'{base}.npy', r[b])
        d[['snp', 'z']].to_csv(f'{base}.z', sep=' ', header=False, index=False)
        d[['snp', 'mark']].to_csv(f'{base}.annot', sep=' ', header=False, index=False)
        row = [f'{base}.z', f'{base}.npy', f'{base}.annot', root/f'out{b}', n, d.chrom.iloc[0], n-2]
        if 'information' in d:
            pd.DataFrame(dict(variant_names=d.snp, information=d.information)).to_csv(
                f'{base}.info', sep='\t', index=False)
            row.append(f'{base}.info')
        if odds:
            pd.DataFrame(dict(variant_names=d.snp, odds=d[odds])).to_csv(
                f'{base}.odds', sep='\t', index=False)
            row.append(f'{base}.odds')
        rows.append(row)
    cols = 'z LD annot target N chrom df'.split()
    if 'information' in scan:
        cols.append('information')
    if odds:
        cols.append('odds')
    pd.DataFrame(rows, columns=cols).to_csv(root/'manifest', sep='\t', index=False)
    scale = ['--estimate', root/'scale.csv']
    if fold_odds:
        scale.append('--fold-odds')
    if external:
        # Locked sensitivity from the previous dense-panel experiment.
        scale = ['--fraction', '.001', '--budget', str(.30*len(scan)/1376177)]
    if given:
        true = json.loads((out.parent/'architecture.json').read_text())
        scale = ['--fraction', true['fraction'], '--budget', true['budget']]
    try:
        call([sys.executable, '-m', 'scripts.diffuse', '--manifest', root/'manifest', *scale,
              '--seed', 47], f'{root}.log', cwd=os.environ['FM_SPARSE'])
    except RuntimeError as e:
        if 'unresolved architecture' in str(e):
            raise Refused('its scale estimate is below 3 SE on some chromosome') from e
        raise
    d = pd.concat([pd.read_csv(root/f'out{b}'/'diffuse.csv', dtype={'variant_names': str},
                                keep_default_na=False) for b in scan.block.unique()])
    if not np.array_equal(d.variant_names, scan.snp):
        raise ValueError('FB output marker order mismatch')
    for f in [*root.glob('*.npy')]:
        f.unlink()
    notes = dict(max_chain_range=round(float(d.chain_range.max()), 3))
    if fold_odds:
        notes.update(odds_source='susie', odds_scope='chromosome')
    return d.pip, d.beta_std, notes


def arm(f, *args, **kw):
    return lambda scan, ld, out, threads: f(scan, ld, out, threads, *args, **kw)


def learned(f, plain, target=None):
    """Estimate a binary enrichment from the supplied plain fit outside each target."""
    def run(scan, ld, out, threads):
        if '_parent_pip' not in scan:
            raise Refused(f'needs the {plain} fit, which gave no answer')
        # Use the exact rows whose checksum and identifiers the runner checked.
        pip = scan['_parent_pip'].to_numpy()
        scan = scan.drop(columns='_parent_pip')
        if (not scan.mark.isin([0, 1]).all() or scan.chrom.isna().any()
                or scan.chrom.nunique() < 2):
            raise Refused('need two or more chromosomes and complete binary marks')
        pip, mark, odds = np.where(pip >= .1, pip, 0), scan.mark == 1, np.ones(len(scan))
        for c in scan.chrom.unique():
            rest = scan.chrom != c
            if not (rest & mark).any() or not (rest & ~mark).any():
                raise Refused('both annotation classes required outside each target')
            # Half a causal variant in each class keeps the ratio finite.
            on, off = [(pip[rest & q].sum()+.5)/(rest & q).sum() for q in (mark, ~mark)]
            odds[(scan.chrom == c) & mark] = on/off
        name = target or plain+'_learned'
        return f(scan.assign(**{name: odds}), ld, out, threads, name)
    return run


# plain arms see no annotation. learned arms estimate its effect from the scan. bound arms
# receive simulation settings: weight is the true relative prior, wrong is that vector
# shuffled within block, given is the simulated causal fraction and variance.
METHODS = dict(
    marginal=('plain', marginal), susie=('plain', susie), susieinf=('plain', susieinf),
    fb=('plain', fb),
    fb_external=('sensitivity', arm(fb, 'fb_external', external=True)),
    sbayesr=('plain', arm(gctb, ['--sbayes', 'R'], 'sbayesr', annotated=False)),
    susie_learned=('learned', learned(susie, 'susie')),
    fb_learned=('learned', learned(lambda s, l, o, t, w: fb(s, l, o, t, w, w), 'fb')),
    fb_shared=('learned', learned(
        lambda s, l, o, t, w: fb(s, l, o, t, w, w, fold_odds=True), 'susie', 'fb_shared')),
    sbayesrc=('learned', arm(gctb, ['--sbayes', 'RC'], 'sbayesrc')),
    gwfm=('learned', arm(gctb, ['--gwfm', 'RC'], 'gwfm')),
    susie_true=('bound', arm(susie, 'weight', 'susie_true')),
    susie_wrong=('bound', arm(susie, 'wrong', 'susie_wrong')),
    fb_given=('bound', arm(fb, 'fb_given', given=True)),
    fb_true=('bound', arm(fb, 'fb_true', 'weight', given=True)))
