"""Synthetic populations with known LD, built by recombining panel genotypes.

A synthetic person copies one panel member and switches to a fresh random member
between neighbouring variants with probability 1-exp(-distance/SCALE). Switches
are independent draws, so the population LD is exactly
    panel LD * exp(-distance/SCALE).
The Schur product keeps it positive definite and makes it full rank, unlike the
LD of a finite panel. Reference panels of any size are draws from that population.
"""
import numpy as np

SCALE = 1e6  # bp
# Expected causal variants per block and their share of the block heritability.
PARTS = {'sparse': [(1., 1.)], 'polygenic': [(.3, .5), (6., .5)], 'clustered': [(1., 1.)],
         'empty': []}


def decay(pos):
    return np.exp(-np.abs(np.subtract.outer(pos, pos))/SCALE)


def standardise(g):
    """Return centred, unit-variance columns and SDs. Monomorphic columns stay zero."""
    x = g-g.mean(0)
    sd = np.sqrt((x*x).mean(0))
    return x/np.where(sd > 0, sd, 1), sd


def exact(g, pos):
    x, sd = standardise(np.asarray(g, float))
    r = x.T @ x/len(x)*decay(pos)
    np.fill_diagonal(r, 1.)
    return r, sd


def people(g, pos, n, rng):
    """Draw n recombinant genotypes."""
    g, m = np.asarray(g), len(pos)
    stay = np.exp(-np.diff(pos, prepend=pos[0])/SCALE)
    out = np.empty((n, m), dtype=g.dtype)
    who = rng.integers(len(g), size=n)
    for j in range(m):
        move = rng.random(n) > stay[j]
        who[move] = rng.integers(len(g), size=move.sum())
        out[:, j] = g[who, j]
    return out


def reference(g, pos, n, rng):
    """Sample correlation in a reference panel of n people."""
    x, sd = standardise(people(g, pos, n, rng).astype(float))
    r = x.T @ x/n
    r[sd == 0], r[:, sd == 0] = 0, 0
    np.fill_diagonal(r, 1.)
    return r


def effects(weight, architecture, budget, rng):
    """Standardised effects for one block, and their class: 1 large, 2 small, 0 none.

    weight is relative to the genome mean, so a block rich in marks holds more causal variants.
    """
    m, p = len(weight), weight/len(weight)
    b, kind = np.zeros(m), np.zeros(m, int)
    for label, (count, share) in enumerate(PARTS[architecture], 1):
        hit = rng.random(m) < np.minimum(1, count*p)
        b[hit] += rng.normal(scale=np.sqrt(share*budget/count), size=hit.sum())
        kind[hit & (kind == 0)] = label
    return b, kind


def marks(m, share, run, rng):
    """Annotated variants in runs of the given mean length. A run of 1 is independent marks."""
    if run == 1:
        return (rng.random(m) < share).astype(int)
    out, on = np.empty(m, int), rng.random() < share
    for j, u in enumerate(rng.random(m)):
        out[j] = on
        on = u >= 1/run if on else u < share/(1-share)/run
    return out


def meta(z, r, missing, rng):
    """Drop variants from one of two equal cohorts whose complete meta-analysis is z.

    With e ~ N(0, R), (z+e)/sqrt(2) and (z-e)/sqrt(2) are independent cohort scans.
    """
    e = np.linalg.cholesky(r+1e-9*np.eye(len(z))) @ rng.normal(size=len(z))
    out = z.copy()
    for sign in (1, -1):
        out[missing == sign] = ((z+sign*e)/np.sqrt(2))[missing == sign]
    return out


def scan(r, b, n, rng):
    """RSS draw: z ~ N(sqrt(n) R b, R)."""
    return np.sqrt(n)*r @ b+np.linalg.cholesky(r+1e-9*np.eye(len(b))) @ rng.normal(size=len(b))
