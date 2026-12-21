"""Freeze the method settings separately from the synthetic phenotype seed."""
import os
from pathlib import Path

import numpy as np

from prepare import require


FB_REVISIONS = {
    'original': 'd03b7642b44c99eee1f3f2d0eb5e7b217cfb814e',
    'fitted': 'f465b558ab2fb682ac4619e555da8ddbb94675ee',
}


def settings(env=os.environ):
    variant = env.get('FB_VERSION', 'fitted')
    ld = env.get('BLOCK_LD', 'raw')
    seed = int(env.get('FB_SEED', '47'))
    require(variant in FB_REVISIONS and ld in ('raw', 'projected') and
            0 <= seed < 2**32, 'invalid method registration')
    return dict(fb_version=variant, fb_revision=FB_REVISIONS[variant],
                fb_seed=seed, block_ld=ld, gctb_ld_threads=1)


def projection():
    return np.loadtxt(Path('discovery/q.tsv'), ndmin=2) if settings()['block_ld'] == 'projected' else None


def block_ld(x, q):
    require(x.ndim == 2 and np.isfinite(x).all() and (x >= 0).all() and
            (x <= 2).all(), 'invalid discovery genotypes')
    if q is not None:
        require(q.shape[0] == len(x) and np.allclose(q.T @ q, np.eye(q.shape[1]), atol=1e-9)
                and np.allclose(q @ (q.T @ np.ones(len(x))), 1), 'invalid projection')
        x = x - q @ (q.T @ x)
    require((x.std(axis=0) > 1e-9).all(), 'constant genotype')
    return np.corrcoef(x, rowvar=False)
