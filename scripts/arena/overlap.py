"""Gaussian score likelihood for disjoint cohorts with shared LD."""
import numpy as np


def transform(z, ld, sizes):
    """Return normalized score, normalized information and information diagonal.

    sizes[j, k] is zero or the entire size of cohort k. Scores are
    sample-size-weighted meta z statistics of standardized effects.
    Cohorts must be independent and have matched LD and common effects.
    """
    z, r, sizes = [np.asarray(x, float) for x in (z, ld, sizes)]
    if (z.ndim != 1 or not z.size or r.shape != (len(z), len(z))
            or sizes.ndim != 2 or len(sizes) != len(z) or not sizes.shape[1]
            or not all(np.isfinite(x).all() for x in (z, r, sizes))
            or not np.allclose(r, r.T, rtol=0, atol=1e-8)
            or not np.allclose(np.diag(r), 1, rtol=0, atol=1e-8)
            or (sizes < 0).any() or (sizes != np.floor(sizes)).any()
            or (sizes.sum(1) <= 0).any()
            or ((sizes > 0) & (sizes != sizes.max(0))).any()):
        raise ValueError('invalid scores, LD or cohort membership')
    r = .5*(r+r.T)
    np.linalg.cholesky(r)
    n = sizes.sum(1)
    w = np.sqrt(sizes/n[:, None])
    noise = r*(w @ w.T)
    design = np.sqrt(n)[:, None]*r
    # Solve against the score covariance, not the LD matrix alone.
    proj = np.linalg.solve(noise, design)
    h = proj.T @ design
    h = (h+h.T)*.5
    diag = np.diag(h).copy()
    if not np.isfinite(h).all() or (diag <= 0).any():
        raise ValueError('invalid information matrix')
    s = np.sqrt(diag)
    return (proj.T @ z)/s, h/np.outer(s, s), diag
