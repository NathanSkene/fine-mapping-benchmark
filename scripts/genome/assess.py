"""Single assessor. Only complete predictions can earn a score."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from freeze import METHODS, load_chr, train
from prepare import digest, require

BUDGETS = (100, 1000)


def align(df, scan, signed=True):
    require(df.SNP.is_unique and len(df) == len(scan), 'duplicate or incomplete output')
    d = df.set_index('SNP').reindex(scan.SNP)
    pip = d.PIP.to_numpy()
    require(np.isfinite(pip).all() and np.all((pip >= 0) & (pip <= 1)), 'PIP or ID mismatch')
    if not signed:
        return pip, None
    same = (d.A1.to_numpy() == scan.A1.to_numpy()) & (d.A2.to_numpy() == scan.A2.to_numpy())
    flip = (d.A1.to_numpy() == scan.A2.to_numpy()) & (d.A2.to_numpy() == scan.A1.to_numpy())
    beta = d.A1Effect.to_numpy()
    require(np.all(same | flip) and np.isfinite(beta).all(), 'allele or effect mismatch')
    return pip, np.where(same, beta, -beta)


def import_method(run, name, scan):
    if name != 'marginal' and Path('logs/settings').exists():
        exit_file = Path('logs')/(name+'.exit')
        require(exit_file.is_file() and exit_file.read_text().strip() == '0',
                name+' process did not complete')
    if name == 'fb':
        reg = json.loads((Path('assessor')/run/'registration.json').read_text())
        if 'settings' in reg:
            require(json.loads((run/'fb-settings.json').read_text()) == reg['settings'],
                    'FB settings mismatch')
    if name == 'marginal':
        return abs(scan.Z.to_numpy()), None, {}
    diagnostic = {}
    if name in ['gwfm', 'sbayesrc']:
        df = pd.read_csv(run/(name+'.snpRes'), sep=r'\s+').rename(columns={'Name':'SNP'})
        require(np.isfinite(df.SE).all() and (df.SE >= 0).all(), 'invalid uncertainty')
        if name == 'gwfm':
            r = pd.read_csv(run/'gwfm.parRes', sep=r'\s+').GelmanRubin_R
            diagnostic.update(max_parameter_rhat=float(r.max()),
                              variant_rhat_gt_1_1=int((df.GelmanRubin_R > 1.1).sum()))
            diagnostic['convergence_flag'] = bool(not np.isfinite(r).all() or r.max() > 1.1 or
                                                  diagnostic['variant_rhat_gt_1_1'])
        else:
            diagnostic['convergence_flag'] = 'single chain, R-hat unavailable'
    else:
        df = pd.read_csv(run/(name+'.tsv'), sep='\t')
    pip, beta = align(df, scan, name != 'fb')
    return pip, beta, diagnostic


def ridge(x, y, q, penalty=0.1):
    # Give every selection the same access to discovery participants and no test outcomes.
    xc = x - q @ (q.T @ x)
    scales = xc.std(axis=0, ddof=1)
    require((scales > 0).all(), 'zero residual variance')
    xc /= scales
    return (xc.T @ np.linalg.solve(xc @ xc.T + np.eye(len(x))*(len(x)-1)*penalty, y))/scales


def metrics(y, score):
    require(np.isfinite(score).all() and np.isfinite(y).all() and (y@y)>0, 'invalid prediction')
    err = score-y
    stats = dict(n=len(y), mse=np.mean(err**2), bias=err.mean(), skill=1-(err@err)/(y@y),
                 signed_r=np.nan, r2=np.nan, slope=np.nan)
    if score.std() > 0 and y.std() > 0:
        r = np.corrcoef(y, score)[0, 1]
        stats.update(signed_r=r, r2=r*r, slope=r*y.std()/score.std())
    return stats


def mapping(truth, scores, blocks, probability):
    # Integrate ties using the precision at each distinct threshold.
    order = np.argsort(-scores, kind='stable')
    end = np.r_[scores[order][1:] != scores[order][:-1], True]
    hits = truth[order].cumsum()[end]
    precision = hits / np.arange(1, len(truth)+1)[end]
    ap = precision @ np.diff(np.r_[0, hits])/hits[-1] if hits[-1] else np.nan
    stats = dict(causal=truth.sum(), ap=ap)
    if probability:
        stats.update(brier=np.mean((scores-truth)**2), mass=scores.sum(),
                     false_high=int(((scores >= .9) & ~truth).sum()))
    if blocks is not None:
        by = pd.DataFrame(dict(block=blocks, score=scores, truth=truth))
        locus = [mapping(d.truth.to_numpy(), d.score.to_numpy(), None, probability)
                 for _, d in by.groupby('block')]
        stats['macro_ap'] = pd.DataFrame(locus).ap.mean()
        stats['positive_blocks'] = sum(d['causal'] > 0 for d in locus)
    return stats


def verify(run, private):
    reg = json.loads((private/'registration.json').read_text())
    require(reg['methods'] == METHODS and str(run) == f"{reg['trait']}-{reg['seed']}", 'registration')
    if 'settings' in reg:
        config = json.loads((run/'settings.json').read_text())
        require(config == reg['settings'] and
                (run/'block_ld.txt').read_text().strip() == config['block_ld'],
                'method registration drift')
    for part in ['inputs','assessor']:
        for path, value in reg[part].items():
            require(digest(path) == value, 'drift: '+path)


def calibration(truth, scores):
    """Separate abstention, errors, recovery and claimed errors at fixed thresholds."""
    out = {}
    for threshold in (.90, .95):
        suffix = str(round(100*threshold))
        keep = scores >= threshold
        calls = int(keep.sum())
        n_true = int(truth[keep].sum())
        out['calls_'+suffix] = calls
        out['true_'+suffix] = n_true
        out['false_'+suffix] = calls - n_true
        out['expected_false_'+suffix] = float((1-scores[keep]).sum())
        out['fdp_'+suffix] = (calls-n_true)/calls if calls else np.nan
        out['recall_'+suffix] = n_true/truth.sum() if truth.any() else np.nan
    return out


def credible_sets(truth, scan, run, name):
    """Validate and summarize exported credible sets (SuSiE/PolyFun .cs.tsv or GWFM .lcs)."""
    scan_snps = set(scan.SNP.astype(str))
    truth_snps = set(scan.SNP[truth.astype(bool)].astype(str))
    total_causal = int(truth.sum())
    if name in ('susie', 'polyfun'):
        path = run / f'{name}.cs.tsv'
        if not path.is_file():
            return None
        df = pd.read_csv(path, sep='\t', keep_default_na=False)
        expected = ['block', 'cs_id', 'size', 'coverage', 'min_abs_corr', 'median_abs_corr', 'snps']
        require(list(df.columns) == expected, f'{name}.cs.tsv schema mismatch')
        source = 'susie_cs'
        sizes, covs, purities = [], [], []
        true_cs = 0
        covered = set()
        for row in df.itertuples(index=False):
            size = int(row.size)
            cov = float(row.coverage)
            min_r = float(row.min_abs_corr)
            med_r = float(row.median_abs_corr)
            members = [s.strip() for s in str(row.snps).split(',') if s.strip()]
            require(size >= 1 and len(members) == size and len(set(members)) == size,
                    f'{name}.cs.tsv invalid CS size or duplicate SNP')
            require(all(s in scan_snps for s in members), f'{name}.cs.tsv unknown SNP')
            require(np.isfinite(cov) and 0.0 <= cov <= 1.0, f'{name}.cs.tsv invalid coverage')
            require(np.isfinite(min_r) and 0.0 <= min_r <= 1.0 and
                    np.isfinite(med_r) and 0.0 <= med_r <= 1.0,
                    f'{name}.cs.tsv invalid purity')
            hits = truth_snps.intersection(members)
            if hits:
                true_cs += 1
                covered.update(hits)
            sizes.append(size)
            covs.append(cov)
            purities.append(min_r)
        unconverged = 0
    elif name == 'gwfm':
        path = run / 'gwfm.lcs'
        if not path.is_file():
            return None
        text = path.read_text().strip()
        if not text:
            df = pd.DataFrame(columns=['CS', 'Size', 'PIP', 'PEP', 'SNP'])
        else:
            df = pd.read_csv(path, sep=r'\s+')
            require({'CS', 'Size', 'PIP', 'PEP', 'SNP'}.issubset(df.columns),
                    'gwfm.lcs schema mismatch')
        source = 'gwfm_lcs'
        sizes, covs, purities = [], [], []
        true_cs = 0
        covered = set()
        unconverged = 0
        has_unconv = 'NumUnconvgSNPs' in df.columns
        for row in df.itertuples(index=False):
            size = int(row.Size)
            pep = float(row.PEP)
            unconv = int(row.NumUnconvgSNPs) if has_unconv else 0
            members = [s.strip() for s in str(row.SNP).split(',') if s.strip()]
            require(size >= 1 and len(members) == size and len(set(members)) == size,
                    'gwfm.lcs invalid CS size or duplicate SNP')
            require(all(s in scan_snps for s in members), 'gwfm.lcs unknown SNP')
            require(np.isfinite(pep) and 0.0 <= pep <= 1.0 and unconv >= 0,
                    'gwfm.lcs invalid PEP or NumUnconvgSNPs')
            hits = truth_snps.intersection(members)
            if hits:
                true_cs += 1
                covered.update(hits)
            if unconv > 0:
                unconverged += 1
            sizes.append(size)
            covs.append(pep)
    else:
        return None
    n_cs = len(sizes)
    return dict(
        method=name,
        source=source,
        n_cs=n_cs,
        true_cs=true_cs,
        false_cs=n_cs - true_cs,
        empirical_coverage=true_cs / n_cs if n_cs else np.nan,
        causal_covered=len(covered),
        recall_cs=len(covered) / total_causal if total_causal else np.nan,
        mean_size=float(np.mean(sizes)) if n_cs else np.nan,
        median_size=float(np.median(sizes)) if n_cs else np.nan,
        claimed_coverage=float(np.mean(covs)) if n_cs else np.nan,
        mean_min_abs_corr=float(np.mean(purities)) if purities else np.nan,
        unconverged_cs=unconverged,
    )


def assess(run, destination, candidate=None):
    private = Path('assessor')/run
    verify(run, private)
    destination.mkdir()
    scan = pd.read_csv(run/'scan.tsv', sep='\t')
    sample = pd.read_csv('assessor/participants.tsv', sep='\t', index_col=0)
    n = int(scan.N.iloc[0])
    require(sample.index.is_unique and (sample.role.iloc[:n] == 'discovery').all() and
            set(sample.role.iloc[n:]) == {'within','shift'}, 'participant leakage')
    y = np.load(private/'y.npy')
    yt = np.load(private/'train.npy') if (private/'train.npy').exists() else sample.residual.to_numpy()[:n]
    if not run.name.startswith('ERAP2-'):
        require((private/'train.npy').exists() and (private/'truth.npy').exists(), 'simulation labels')
    q = np.load('assessor/design.npz')['q']
    require(len(y) == len(sample)-n and np.max(abs(q.T @ yt)) < 1e-6, 'training baseline')
    stats, selections, native, status, fm, cs_summary = [], {}, {}, [], [], []
    ties = np.random.default_rng(872).random(len(scan))
    truth = np.load(private/'truth.npy') if (private/'truth.npy').exists() else None
    blocks = np.concatenate([load_chr(c).block for c in range(1, 23)])
    extras = ()
    if candidate is not None:
        from sparse_genome import ARMS, load_scores
        extras = ARMS
        predictions = load_scores(run, candidate, scan)
    for name in [*METHODS, *extras]:
        try:
            if name in extras:
                p, w, diagnostics = predictions[name].to_numpy(), None, {}
            else:
                p, w, diagnostics = import_method(run, name, scan)
        except (OSError, ValueError, AttributeError, KeyError, TypeError) as ex:
            status.append(dict(method=name, status='unscored', reason=str(ex)))
            continue
        status.append(dict(method=name, status='complete', **diagnostics))
        order = np.lexsort((ties, -p))
        if truth is not None:
            probability = name != 'marginal'
            row = dict(method=name, **mapping(truth, p, blocks, probability))
            if probability:
                row.update(calibration(truth, p))
            for k in BUDGETS:
                row['hits_at_'+str(k)] = int(truth[order[:k]].sum())
            fm.append(row)
            cs_row = credible_sets(truth, scan, run, name)
            if cs_row is not None:
                cs_summary.append(cs_row)
        for k in BUDGETS:
            selections[name, 'ridge'+str(k)] = np.sort(order[:k])
        if w is not None:
            native[name, 'native'] = w
    receipts = {p.name: digest(p) for p in run.iterdir() if p.is_file() and
                p.suffix in ['.tsv','.snpRes','.parRes','.lcs','.json']}
    if candidate is not None:
        receipts['candidate_receipt'] = digest(candidate/'receipt.json')
    (destination/'receipts.json').write_text(json.dumps(receipts, indent=2))
    pd.DataFrame(status).to_csv(destination/'status.csv', index=False)
    if fm:
        pd.DataFrame(fm).to_csv(destination/'mapping.csv', index=False)
    if cs_summary:
        pd.DataFrame(cs_summary).to_csv(destination/'credible_sets.csv', index=False)
    selected = np.unique(np.concatenate(list(selections.values())))
    scores = {key:np.zeros(len(y)) for key in native}
    a, b = [], []
    for c, d in scan.groupby('CHR'):
        s = load_chr(c)
        require(np.array_equal(d.SNP, s.SNP), 'chromosome order')
        xt = np.load(f'assessor/target.{c}.npy')
        x = np.where(xt < 0, 0., xt - 2*s.freq.to_numpy())
        for key, w in native.items():
            scores[key] += x @ w[d.index]
        keep = d.index.isin(selected)
        a.append(train(c, s, keep))
        b.append(x[:, keep])
    x, xt = np.column_stack(a).astype(float), np.column_stack(b)
    for key, subset in selections.items():
        i = np.searchsorted(selected, subset)
        weights = ridge(x[:, i], yt, q)
        scores[key] = xt[:, i] @ weights
    contrasts = []
    for role in ['within', 'shift']:
        use = (sample.role.iloc[n:] == role).to_numpy()
        target = y[use]
        draws = np.random.default_rng(3901).integers(len(target), size=(2000, len(target)))
        for (method, policy), score in scores.items():
            pred = score[use]
            values = metrics(target, pred)
            stats.append(dict(group=role, method=method, policy=policy, **values))
            reference = ('susie', policy)
            if reference in scores and method != 'susie':
                delta = (scores[reference][use]-target)**2-(pred-target)**2
                diff = delta[draws].sum(axis=1)/(target[draws]**2).sum(axis=1)
                lo, hi = np.quantile(diff, [.025,.975])
                contrasts.append(dict(group=role, method=method, policy=policy, reference='susie',
                                      skill_difference=delta.sum()/(target@target), lower=lo, upper=hi))
    pd.DataFrame(stats).to_csv(destination/'prediction.csv', index=False)
    pd.DataFrame(contrasts).to_csv(destination/'paired.csv', index=False)
    print(pd.DataFrame(status).to_string(index=False))
    return all(row['status'] == 'complete' for row in status)


if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit('usage: assess.py RUN OUTPUT [CANDIDATE]')
    sys.exit(0 if assess(*map(Path, sys.argv[1:])) else 2)
