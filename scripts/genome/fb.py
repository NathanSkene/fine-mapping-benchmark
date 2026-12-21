"""Prepare a single genome-wide manifest for Functional BEATRICE. No per-locus tuning."""
from pathlib import Path
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

from prepare import FEATURES, require
from freeze import load_chr, train
from settings import block_ld, projection, settings

run, root = Path(sys.argv[1]), Path(os.environ['FM_FB']).resolve()
config = settings()
registration = json.loads((run/'settings.json').read_text())
require(config == registration, 'method settings differ from registration')
pin = config['fb_revision']
q = projection()
require(subprocess.check_output(['git', '-C', root, 'rev-parse', 'HEAD']).decode().strip() == pin
        and not subprocess.check_output(['git', '-C', root, 'status', '--porcelain']), 'FB checkout')
z = pd.read_csv(run/'scan.tsv', sep='\t').set_index('SNP').Z
require(z.index.is_unique, 'duplicate scan')
folder = run/'joint'
folder.mkdir()
rows = []
for c in range(1, 23):
    sites = load_chr(c)
    x = train(c, sites)
    require(np.allclose(x.mean(0)/2, sites.freq, atol=1e-9), 'dosage orientation')
    for number, block in sites.groupby('block'):
        directory = (folder/str(number)).resolve()
        directory.mkdir()
        paths = [directory/name for name in ['z', 'ld', 'a']]
        z.loc[block.SNP].to_csv(paths[0], sep=' ', header=False)
        np.savetxt(paths[1], block_ld(x[:, block.index], q), fmt='%.10g')
        block[['SNP']+FEATURES[1:]].to_csv(paths[2], sep=' ', header=False, index=False)
        rows.append([*paths, directory, int(block.N.iloc[0])])
manifest = pd.DataFrame(rows, columns=['z', 'LD', 'annot', 'target', 'N'])
manifest.to_csv(folder/'manifest', sep='\t', index=False)
subprocess.run([sys.executable, root/'beatrice_joint.py', '--manifest', folder/'manifest'],
               env=dict(os.environ, BEATRICE_DEVICE='cpu', FB_SEED=str(config['fb_seed']), OMP_NUM_THREADS='1'),
               check=True)
result = pd.concat([pd.read_csv(d/'pip.csv') for d in manifest.target])
require(result.variant_names.is_unique and set(result.variant_names) == set(z.index), 'partial FB')
require(result.pip.between(0, 1).all(), 'invalid FB probabilities')
(run/'fb-settings.json').write_text(json.dumps(config, indent=2))
result[['variant_names', 'pip']].rename(columns={'variant_names':'SNP', 'pip':'PIP'}).to_csv(
    run/'fb.tsv', index=False, sep='\t')
