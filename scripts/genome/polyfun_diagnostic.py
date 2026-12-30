"""Opt-in replay of the final PolyFun NNLS step. Never an official prediction."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd

from prepare import SITE, digest, require

LABEL = 'polyfun-loco-diagnostic-v1'
REVISION = '8b17b4ec87fde11f8d216c049c08d1420cd25de6'
PINS = {
    'polyfun.py': 'c098908cd8966970ba64fd07b9797bcdaccfbdbc2556d006e955b2e0ee1161be',
    'ldsc_polyfun/regressions.py': 'a6405bd0509e50fee6398da6c5c5b19f612bd373ace7f51ea984867766b7406f',
    'ldsc_polyfun/jackknife.py': '4365a8b426d1bbe1544b465f96cc9faefeb4473a054c9e23ff7f98899fe65db5',
}
BINS = [f'snpvar_bin{i}' for i in range(1, 6)]
CHROMS = range(1, 23)


def check_source(root):
    def git(*args):
        return subprocess.check_output(['git', '-C', str(root), *args], text=True).strip()
    require(git('rev-parse', 'HEAD') == REVISION and
            not git('status', '--porcelain', '--untracked-files=no'), 'PolyFun revision or edits')
    for name, expected in PINS.items():
        require(digest(root/name) == expected, name+' pin mismatch')


def primary_case(code, log):
    if code == '0':
        return 'control'
    require(code == '1' and 'in compute_h2_bins' in log and 'in _prop' in log and
            'FloatingPointError: invalid value encountered in divide' in log,
            'not a supported primary NNLS failure')
    if 'in delete_values_to_pseudovalues' in log:
        return 'zero_delete'
    require('cat / tot, numer_delete_vals, denom_delete_vals' in log, 'unknown failure')
    return 'zero_total'


def fit_env(mode):
    env = dict(os.environ, BLOCK_LD=mode)
    for key in ('SUSIE_LD_CACHE', 'SUSIE_LD_SHA256'):
        env.pop(key, None)
    return env


def check_bins(sites, bins, ld, counts, weight):
    for table in (bins, ld):
        require(list(table) == SITE + BINS and table[SITE].equals(sites[SITE]),
                'bin or LD marker order, allele or column mismatch')
    require(weight[SITE].equals(sites[SITE]), 'weight marker mismatch')
    mask = bins[BINS].to_numpy()
    require(np.isin(mask, [0, 1]).all() and (mask.sum(axis=1) == 1).all() and
            np.array_equal(mask.sum(axis=0), counts), 'invalid bin membership or counts')
    scores = ld[BINS].to_numpy()
    require(np.isfinite(scores).all() and
            np.allclose(scores.sum(axis=1), weight.base, rtol=1e-8, atol=1e-8),
            'bin LD scores do not sum to base')


def summary_case(cat, total, deleted, loco):
    """Distinguish undefined reporting ratios from an unidentifiable prior."""
    require(cat.shape == (1, 5) and deleted.shape == (2, 5) and loco.shape == (22, 5),
            'unexpected NNLS dimensions')
    for arr in (cat, deleted, loco):
        require(np.isfinite(arr).all() and (arr >= 0).all(), 'invalid NNLS estimates')
    require(np.isfinite(total) and total == cat.sum(), 'category total mismatch')
    require((loco > 0).any(), 'no positive LOCO support')
    if total == 0:
        return 'zero_total'
    return 'zero_delete' if (deleted == 0).all(axis=1).any() else 'control'


def diagnostic_hsq(rg, expected, record):
    """Keep PolyFun's estimator. Omit only ratios with proven zero denominators."""
    class DiagnosticHsq(rg.Hsq):
        def _prop(self, jknife, M, Nbar, cat, tot):
            require(isinstance(jknife, rg.jk.LstsqJackknifeSlow) and
                    np.array_equal(jknife.chr_list, list(CHROMS)) and self.n_annot == 5,
                    'unexpected estimator or chromosome labels')
            require(np.isfinite(M).all() and (M > 0).all() and np.isfinite(Nbar) and Nbar > 0,
                    'invalid annotation counts or sample size')
            deleted = M * jknife.delete_values[:, :5] / Nbar
            weights = jknife.est_loco[:, :5]
            case = summary_case(cat, tot, deleted, weights)
            require(case == expected, 'replay does not reproduce primary status')
            record.update(full_h2=float(tot), delete_h2=deleted.sum(axis=1).tolist(),
                          missing_fraction_uncertainty=case != 'control',
                          missing_fractions_and_enrichment=case == 'zero_total',
                          zero_loco_chr=jknife.chr_list[(weights == 0).all(axis=1)].tolist(),
                          loco_sha256=hashlib.sha256(weights.tobytes()).hexdigest())
            if case == 'control':
                return super()._prop(jknife, M, Nbar, cat, tot)
            prop = cat / tot if case == 'zero_delete' else np.full(cat.shape, np.nan)
            return prop, np.full((5, 5), np.nan), np.full((1, 5), np.nan)

        def _enrichment(self, M, M_tot, cat, tot):
            if expected == 'zero_total':
                require(tot == 0 and np.isfinite(M_tot) and M_tot > 0, 'invalid enrichment')
                return np.full(cat.shape, np.nan), M / M_tot
            return super()._enrichment(M, M_tot, cat, tot)

    return DiagnosticHsq


def replay(root, stage, expected, record):
    sys.path.insert(0, str(root))
    try:
        from ldsc_polyfun import regressions as rg
        for module in (rg, rg.jk):
            require(Path(module.__file__).resolve() == root/'ldsc_polyfun'/Path(module.__file__).name,
                    'unexpected PolyFun module path')
        argv = [str(root/'polyfun.py'), '--compute-h2-bins', '--sumstats', str(stage/'scan.tsv'),
                '--output-prefix', str(stage/'pf'), '--w-ld-chr', 'discovery/weight.',
                '--skip-Ckmedian', '--num-bins', '5', '--nnls-exact']
        np.random.seed(47)
        with patch.object(rg, 'Hsq', diagnostic_hsq(rg, expected, record)), patch.object(sys, 'argv', argv):
            runpy.run_path(argv[0], run_name='__main__')
        require('loco_sha256' in record, 'missing NNLS diagnostics')
    finally:
        sys.path.pop(0)


def stage_inputs(primary, stage, registration, fit):
    reg = json.loads(registration.read_text())
    run = primary.name
    require(run == f"{reg['trait']}-{reg['seed']}" and 'polyfun' in reg['methods'],
            'registration mismatch')
    paths = {}

    def track(path, key=None):
        value = digest(path)
        if key:
            require(reg['inputs'].get(key) == value, key+' registration mismatch')
        paths[path] = value
        return path

    for name in ['scan.tsv', 'block_ld.txt']:
        source = track(primary/name, run+'/'+name)
        (stage/name).symlink_to(source.resolve())
    mode = (stage/'block_ld.txt').read_text().strip()
    require(mode in ('raw', 'projected') and mode == reg['settings']['block_ld'], 'LD mode mismatch')
    if fit and mode == 'projected':
        track(Path('discovery/q.tsv'), 'discovery/q.tsv')
    scan = pd.read_table(stage/'scan.tsv')
    require(scan.SNP.is_unique and not scan[SITE].isna().any().any() and
            set(scan.CHR) == set(CHROMS) and np.isfinite(scan.Z).all() and
            scan.N.nunique() == 1 and (scan.N > 0).all(), 'invalid scan')
    blocks = []
    for c in CHROMS:
        ref = Path(f'discovery/ref.{c}.tsv')
        sites = pd.read_table(track(ref, str(ref)), usecols=SITE+['N', 'block'])
        keys = SITE+['N']
        require(len(sites) > 0 and scan.loc[scan.CHR == c, keys].reset_index(drop=True).equals(sites[keys]),
                'reference mismatch')
        blocks.append(sites[['SNP', 'block']])
        if fit:
            bed = ref.with_suffix('.bed')
            track(bed, str(bed))
        for suffix in ['bins.parquet', 'l2.ldscore.parquet', 'l2.M']:
            src = track(primary/f'pf.{c}.{suffix}')
            (stage/src.name).symlink_to(src.resolve())
        weight = pd.read_parquet(track(Path(f'discovery/weight.{c}.l2.ldscore.parquet')))
        check_bins(sites, pd.read_parquet(stage/f'pf.{c}.bins.parquet'),
                   pd.read_parquet(stage/f'pf.{c}.l2.ldscore.parquet'),
                   np.loadtxt(stage/f'pf.{c}.l2.M'), weight)
    scan['block'] = pd.concat(blocks).set_index('SNP').block.reindex(scan.SNP).to_numpy()
    require(scan.block.notna().all(), 'missing blocks')
    return scan, paths, mode


def verify_floor(raw, fitted):
    require(raw.ndim == 1 and raw.shape == fitted.shape and np.isfinite(raw).all() and
            (raw >= 0).all() and raw.sum() > 0, 'no positive SNP support')
    floor = np.maximum(raw, raw.max()/100)
    floor *= raw.sum()/floor.sum()
    # Pinned writer uses %.4e. LOCO coefficients are saved from float32.
    require(np.isfinite(fitted).all() and (fitted > 0).all() and
            np.allclose(fitted, floor, rtol=5.1e-5, atol=0), 'constrained priors mismatch')


def validate_priors(primary, stage, scan, record):
    raw, fitted, zero, uniform = [], [], [], []
    hashes = {}
    for c in CHROMS:
        bins = pd.read_parquet(stage/f'pf.{c}.bins.parquet')
        tau = pd.read_table(stage/f'pf.annot_coeff_nn.{c}.txt', index_col=0)
        require(list(tau.index) == BINS and list(tau) == ['ANNOTATION_COEFFICIENT'],
                'coefficient labels')
        coef = tau.iloc[:, 0].to_numpy()
        require(np.isfinite(coef).all() and (coef >= 0).all(), 'invalid coefficients')
        raw.append(bins[BINS].to_numpy() @ coef)
        if (coef == 0).all():
            zero.append(c)
        path = stage/f'pf.{c}.snpvar_constrained.gz'
        priors = pd.read_table(path)
        keys = SITE+['N']
        require(priors[keys].equals(scan.loc[scan.CHR == c, keys].reset_index(drop=True)),
                'prior marker or allele mismatch')
        if record['case'] == 'control':
            with gzip.open(primary/path.name) as old, gzip.open(path) as new:
                require(old.read() == new.read(), 'control priors changed')
        fitted.append(priors.SNPVAR.to_numpy())
        if priors.SNPVAR.nunique() == 1:
            uniform.append(c)
        hashes[path.name] = digest(path)
    require(zero == record['zero_loco_chr'], 'LOCO support changed')
    verify_floor(np.concatenate(raw), np.concatenate(fitted))
    groups = scan.sort_values('CHR', kind='stable')[['CHR', 'block']].copy()
    groups['weight'] = np.concatenate(fitted)
    unique = groups.groupby(['CHR', 'block']).weight.nunique()
    record.update(prior_sha256=hashes, uniform_chr=uniform, blocks=len(unique),
                  uniform_blocks=int((unique == 1).sum()))


def fit_secondary(out, stage, mode, scan, record):
    from assess import align
    script = Path(__file__).with_name('susie.R')
    record['susie_sha256'] = digest(script)
    log = out/'fit.log'
    with log.open('w') as f:
        subprocess.run(['Rscript', '--vanilla', str(script), str(stage), 'polyfun'],
                       env=fit_env(mode), stdout=f, stderr=subprocess.STDOUT, check=True)
    finished = [line for line in log.read_text().splitlines() if line.startswith('Finished chromosome ')]
    require(finished == [f'Finished chromosome {c}' for c in CHROMS], 'incomplete SuSiE fit')
    result = stage/'polyfun.tsv'
    align(pd.read_table(result), scan)
    record.update(prediction_sha256=digest(result), fit_log_sha256=digest(log),
                  chromosomes=len(finished), converged_blocks=record['blocks'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('polyfun', 'primary', 'logs', 'registration', 'out'):
        parser.add_argument('--'+key, required=True, type=Path)
    parser.add_argument('--fit', action='store_true', help='also run unchanged SuSiE')
    args = parser.parse_args()
    root, primary, out = args.polyfun.resolve(), args.primary.absolute(), args.out.resolve()
    require(not args.out.is_symlink(), 'output must be a fresh directory')
    for protected in [primary.resolve(), args.logs.resolve(), root, Path('discovery').resolve(),
                      args.registration.resolve().parent]:
        require(not out.is_relative_to(protected), 'output inside a protected input tree')
    out.mkdir(mode=0o700)
    stage = out/'diagnostic'
    stage.mkdir()
    record = dict(label=LABEL, primary=primary.name, eligible_for_primary=False, status='failed',
                  revision=REVISION, software_sha256=digest(Path(__file__)))
    try:
        check_source(root)
        code, log = args.logs/'prior.exit', args.logs/'prior.log'
        settings = args.logs/'settings'
        if settings.is_file():
            trait, seed, control = settings.read_text().splitlines()[:3]
            require(f'{trait}-{seed}' == primary.name and
                    json.loads(args.registration.read_text())['control'] == control,
                    'primary log registration mismatch')
        else:
            require(args.logs.name == primary.name, 'expected per-case logs or logs/settings')
        record.update(primary_exit=code.read_text().strip(), primary_log_sha256=digest(log),
                      registration_sha256=digest(args.registration))
        record['case'] = primary_case(record['primary_exit'], log.read_text())
        scan, paths, mode = stage_inputs(primary, stage, args.registration, args.fit)
        paths.update({args.registration: record['registration_sha256'], log: record['primary_log_sha256'],
                      code: digest(code)})
        record.update(markers=len(scan), sample_size=int(scan.N.iloc[0]), block_ld=mode,
                      inputs={str(k): v for k, v in paths.items()})
        replay(root, stage, record['case'], record)
        validate_priors(primary, stage, scan, record)
        if args.fit:
            fit_secondary(out, stage, mode, scan, record)
        require(all(digest(k) == v for k, v in paths.items()), 'inputs changed during replay')
        if args.fit:
            (stage/'polyfun.tsv').rename(out/(LABEL+'.tsv'))
        record['status'] = 'verified_fit' if args.fit else 'verified_priors'
    finally:
        if (stage/'polyfun.tsv').exists():
            (stage/'polyfun.tsv').rename(out/(LABEL+'.incomplete'))
        (out/'receipt.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
