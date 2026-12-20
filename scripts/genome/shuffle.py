"""Negative control in a fresh run tree, after truth creation and before registration."""
import numpy as np

from prepare import FEATURES, SITE


def shuffle(sites):
    rng = np.random.default_rng(47108)
    functional = FEATURES[1:4]
    shuffled = sites.copy()
    for _, block in shuffled.groupby('block'):
        shuffled.loc[block.index, functional] = rng.permutation(block[functional].to_numpy())
    return shuffled


def install(sites):
    for c, frame in sites.groupby('CHR'):
        prefix = f'discovery/ref.{c}'
        frame[SITE+FEATURES].to_csv(prefix+'.annot.gz', index=False, sep='\t')
        frame.to_csv(prefix+'.tsv', index=False, sep='\t')
