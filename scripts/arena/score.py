"""Metrics with paired block bootstraps, and an audit of the metrics themselves."""
import numpy as np
import pandas as pd

PRIMARY = 'ap'
TAGS = ((.5, .8), (.8, .95), (.95, .99), (.99, 1.01))  # r2 of the best tag
HIGH = ('ap', 'beats_tag', 'region_ap', 'region_ap_v1', 'r2_native', 'r2_native_shift',
        'r2_budget', 'r2_budget_shift', 'r2_lead', 'r2_lead_shift')
LOW = ('log_loss', 'miscalibration', 'excess_fdp')
POSTERIOR = ('true_90', 'false_90', 'expected_false_90', 'false_tag_90', 'recall_claimed10',
             'fdp_claimed10', 'pip_sum', *LOW)
FLOOR = 1e-4  # PIP resolution of a few thousand MCMC draws
STRONG = 30   # N times squared effect above which a causal variant is worth resolving


def ap(truth, score, use, boot):
    """Average precision with whole-tie steps, one value per row of block weights.

    Arrays are blocks by variants. use drops variants from the ranking. Only thresholds
    where a true variant enters add area, so it is enough to count calls there.
    """
    cut = np.unique(score[truth & use])[::-1]
    if not len(cut):
        return np.full(len(boot), np.nan)

    def reached(keep):  # variants per block at or above each threshold
        return np.array([k.sum()-np.searchsorted(np.sort(x[k]), cut) for x, k in zip(score, keep)])
    hits, calls = boot @ reached(truth & use), boot @ reached(use)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.nansum(np.diff(hits, axis=1, prepend=0)*hits/calls, 1)/hits[:, -1]


def quadratic(w, b, m, mb=None):
    """Per-block pieces of the squared correlation between two genetic scores."""
    if mb is None:
        mb = np.einsum('ijk,ik->ij', m, b)
    mw = np.einsum('ijk,ik->ij', m, w)
    return np.c_[(w*mb).sum(1), (w*mw).sum(1), (b*mb).sum(1)]


def r2(parts, boot):
    x = boot @ parts
    with np.errstate(invalid='ignore', divide='ignore'):
        # A scan with no genetic variance has no prediction target, even for
        # an abstention. A zero predictor on a nonempty scan gets zero.
        value = np.where(x[:, 1] > 0, np.maximum(x[:, 0], 0)**2/(x[:, 1]*x[:, 2]), 0.)
        return np.where(x[:, 2] > 0, value, np.nan)


def policies(pip, beta, z, n, r, ties):
    """Three ways to turn a fine-mapping result into a predictor.

    native: the method's own posterior mean effects.
    budget: one variant per block on average, spent anywhere, joint ridge weights.
    lead:   the top variant of each block, marginal weight. No room for extra tags.
    """
    blocks, m = pip.shape
    size = -abs(beta)  # An equal PIP goes to the larger effect, then to chance.
    order = np.lexsort((ties.ravel(), size.ravel(), -pip.ravel()))[:blocks]
    chosen = np.zeros(blocks*m, bool)
    chosen[order] = True
    budget = np.zeros_like(pip)
    for i, keep in enumerate(chosen.reshape(blocks, m)):
        s = np.flatnonzero(keep)
        if len(s):
            budget[i, s] = np.linalg.solve(r[i][np.ix_(s, s)]+.1*np.eye(len(s)),
                                           z[i, s]/np.sqrt(n))
    lead = np.zeros_like(pip)
    top = np.lexsort((ties, size, -pip), axis=1)[:, 0]
    rows = np.arange(blocks)
    lead[rows, top] = z[rows, top]/np.sqrt(n)
    return dict(native=beta, budget=budget, lead=lead)


def cohort(parts1, parts2, cross, h2):
    """People needed to separate two scores in a held-out phenotype (80% power, 5% size)."""
    a, b = parts1.sum(0), parts2.sum(0)
    if min(a[1], b[1]) <= 0:
        return np.nan
    r1, r2_ = [np.sqrt(h2)*x[0]/np.sqrt(x[1]*x[2]) for x in (a, b)]
    rho = cross/np.sqrt(a[1]*b[1])
    cov = rho*(1-r1**2-r2_**2)-.5*r1*r2_*(1-r1**2-r2_**2-rho**2)
    v = (1-r1**2)**2+(1-r2_**2)**2-2*cov
    return np.inf if r1 == r2_ else 2.8**2*max(v, 0)/(r1-r2_)**2


def rivals(data):
    """Each strong causal variant with its best non-causal tag."""
    rows = []
    for i, (r, b, kind) in enumerate(zip(data['r'], data['b'], data['kind'])):
        free = kind == 0
        for j in np.flatnonzero((kind == 1) & (data['n']*b**2 >= STRONG)):
            k = np.argmax(np.where(free, r[j]**2, -1))
            rows.append((i, j, k, r[j, k]**2))
    return np.array(rows, float).reshape(-1, 4)


def evaluate(pip, beta, data, boot, *, abstained=False):
    """All metrics for one result, for the point estimate (row 0) and each bootstrap.

    data holds b, kind, z, n, true LD r, the method's LD ref, shift and rivals(data).
    Large effects are the target. Small ones count as true calls but are left out of
    the rankings, because no method could find them and none should lose by them.
    """
    causal, large, z, n = data['kind'] > 0, data['kind'] == 1, data['z'], data['n']
    ties = np.random.default_rng(872).random(pip.shape)
    eligible = data['kind'] != 2
    target = large.any(1, keepdims=True)
    # v2 localises blocks with a large effect, excluding small effects just as
    # in variant AP. If a block contains only small effects it has no eligible
    # score. Keep v1 for exact historical comparisons and the decoy audit.
    best = np.max(pip, axis=1, where=eligible, initial=0., keepdims=True)
    out = dict(ap=ap(large, pip, eligible, boot),
               region_ap=ap(target, best, eligible.any(1, keepdims=True), boot),
               region_ap_v1=ap(target, pip.max(1, keepdims=True), np.ones_like(target), boot))

    # Does the causal variant beat its best tag? Ties count half.
    block, j, k, tag = data['rivals'].T
    block, j, k = [x.astype(int) for x in (block, j, k)]
    win = np.where(pip[block, j] == pip[block, k], .5, pip[block, j] > pip[block, k])
    use = boot[:, block]
    with np.errstate(invalid='ignore', divide='ignore'):
        out['beats_tag'] = use @ win/use.sum(1)
        for lo, hi in TAGS:
            q = (tag >= lo) & (tag < hi)
            out[f'beats_tag_{lo}'] = use[:, q] @ win[q]/use[:, q].sum(1)

    def calls(sel):
        x = boot @ np.c_[(sel & causal).sum(1), (sel & ~causal).sum(1), (sel*(1-pip)).sum(1),
                         (sel & large).sum(1)]
        return x.T
    sel = pip >= .9
    out['true_90'], out['false_90'], out['expected_false_90'], _ = calls(sel)
    out['false_tag_90'] = boot @ np.array([
        (r[np.ix_(s & ~q, q)]**2 >= .5).any(1).sum() if q.any() else 0
        for r, s, q in zip(data['r'], sel, causal)])
    # Excess false calls per call, defined only for submitted posteriors.
    out['miscalibration'] = np.maximum(out['false_90']-out['expected_false_90'], 0)/np.maximum(
        out['true_90']+out['false_90'], 1)
    # The longest list whose own claimed FDR is at most 10%, with ties kept together. Its
    # recall rewards overconfidence, so read it only beside the FDP that was delivered.
    order = np.sort(pip, None)[::-1]
    size = np.flatnonzero((np.cumsum(1-order)/np.arange(1, len(order)+1) <= .1)
                          & np.r_[order[1:] != order[:-1], True])
    sel = pip >= order[size[-1]] if len(size) else np.zeros_like(sel)
    true, false, _, big = calls(sel)
    possible = boot @ large.sum(1)
    out['recall_claimed10'] = np.divide(big, possible, out=np.full(len(big), np.nan),
                                        where=possible > 0)
    out['fdp_claimed10'] = false/np.maximum(true+false, 1)
    out['excess_fdp'] = np.maximum(out['fdp_claimed10']-.1, 0)
    # A proper score over every PIP. Background mass and exact zeros move it, so it audits
    # certainty and does not rank methods.
    q = np.clip(pip, FLOOR, 1-FLOOR)
    out['log_loss'] = boot @ -np.where(causal, np.log(q), np.log1p(-q)).sum(1)/boot.sum(1)
    out['pip_sum'] = boot @ pip.sum(1)/boot.sum(1)
    # An abstention supplies no ranking. Breaking its all-zero ties would nominate
    # random variants and fit discovery effects that the method never submitted.
    parts = {}
    if abstained:
        if pip.any() or beta.any():
            raise ValueError('an abstention cannot contain predictions')
        # A placeholder differs from a submitted all-zero posterior. Keep realised call counts
        # and deployment predictions only. Mark the rest missing on every draw
        # so neither pooling nor a paired contrast can use a partial set of seeds.
        for key in out:
            if key not in ('true_90', 'false_90', 'false_tag_90'):
                out[key] = np.full(len(boot), np.nan)
        scores = {k: np.zeros_like(beta) for k in ('native', 'budget', 'lead')}
    else:
        scores = policies(pip, beta, z, n, data['ref'], ties)
    if 'effect_scale' in data:
        for policy in ('lead', 'budget'):
            scores[policy] *= data['effect_scale']
    for name, w in scores.items():
        for suffix, mat in (('', data['r']), ('_shift', data['shift'])):
            mb = data.get('truth_projection', {}).get(suffix)
            parts[name+suffix] = quadratic(w, data['b'], mat, mb)
            out['r2_'+name+suffix] = r2(parts[name+suffix], boot)
    return out, parts, scores


def resamples(blocks, n, seed=1):
    rng = np.random.default_rng(seed)
    return np.vstack([np.ones(blocks), rng.multinomial(blocks, np.ones(blocks)/blocks, size=n)])


def contrast(a, b, metric):
    """Paired difference with a 95% block-bootstrap interval, positive when a is better."""
    d = (a[metric]-b[metric])*(-1 if metric in LOW else 1)
    if np.isnan(d[1:]).all():  # No target in any draw, for example on a null scan.
        return d[0], np.nan, np.nan
    lo, hi = np.nanquantile(d[1:], [.025, .975])
    return d[0], lo, hi


def audit(results):
    """Does each metric order arms whose order is known? results maps arm to evaluate()[0]."""
    pairs = [('oracle', 'base'), ('base', 'swap'), ('base', 'swap_quarter'),
             ('base', 'shuffle'), ('base', 'overconfident')]
    rows = []
    for better, worse in pairs:
        for metric in HIGH+LOW:
            d, lo, hi = contrast(results[better], results[worse], metric)
            verdict = ('blind' if max(abs(lo), abs(hi)) < 1e-9 else 'pass' if lo > 0 else
                       'WRONG' if hi < 0 else 'unresolved')
            rows.append(dict(better=better, worse=worse, metric=metric, difference=d,
                             low=lo, high=hi, verdict=verdict))
    return pd.DataFrame(rows)
