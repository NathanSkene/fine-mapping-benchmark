"""Planted competitors with a known place in the ranking.

They use the truth, so they are never methods. They test the metrics.
"""
import numpy as np


def oracle(truth_b):
    return (truth_b != 0).astype(float), truth_b.copy()


def swap(pip, beta, truth, r, share=1., rng=None):
    """Move a share of correct calls to their best non-causal tag, the least visible error."""
    p, b = pip.copy(), beta.copy()
    free = ~truth
    for j in np.flatnonzero(truth):
        if not free.any():
            break
        k = np.argmax(np.where(free, r[j]**2, -1))
        if p[j] <= p[k] or (share < 1 and rng.random() >= share):
            continue
        s = np.sign(r[j, k]) or 1.
        p[j], p[k] = p[k], p[j]
        b[j], b[k] = s*b[k], s*b[j]
        free[k] = False
    return p, b


def shuffle(pip, beta, rng):
    o = rng.permutation(len(pip))
    return pip[o], beta[o]


def overconfident(pip, beta):
    """Same ranking and effects. Only the stated certainty is wrong."""
    with np.errstate(divide='ignore'):
        return -np.expm1(3*np.log1p(-pip)), beta.copy()
