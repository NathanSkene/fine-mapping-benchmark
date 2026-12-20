"""Invoke the pinned PolyFun code in process to reuse imports and fix the KMeans seed."""
from pathlib import Path
from types import SimpleNamespace
import runpy
import sys

import numpy as np

from prepare import digest, require, SITE

root, operation = Path(sys.argv[1]).resolve(), sys.argv[2]
pins = {'compute_ldscores.py': '4e694c3b9df652e987443a88e4d97f1d511c3e2fbe5de8ed0bb0b4d24a0d360c',
        'polyfun.py': 'c098908cd8966970ba64fd07b9797bcdaccfbdbc2556d006e955b2e0ee1161be'}
for name, pin in pins.items():
    require(digest(root/name) == pin, name+' pin mismatch')
sys.path.insert(0, str(root))
np.random.seed(47)
if operation == 'ld':
    from compute_ldscores import compute_ldscores
    for c in range(1, 23):
        prefix = f'discovery/ref.{c}'
        args = SimpleNamespace(bfile=prefix, annot=prefix+'.annot.gz', keep=None,
                               ld_wind_kb=1000, ld_wind_snps=None, ld_wind_cm=None,
                               chunk_size=50, allow_missing=False)
        ld = compute_ldscores(args)
        ld.to_parquet(prefix+'.l2.ldscore.parquet', index=False)
        ld[SITE+['base']].to_parquet(f'discovery/weight.{c}.l2.ldscore.parquet', index=False)
        print('LD scores', c, len(ld), flush=True)
else:
    sys.argv = [str(root/'polyfun.py'), '--compute-h2-L2', '--compute-ldscores',
                '--compute-h2-bins', '--sumstats', operation+'/scan.tsv',
                '--output-prefix', operation+'/pf', '--ref-ld-chr', 'discovery/ref.',
                '--w-ld-chr', 'discovery/weight.', '--bfile-chr', 'discovery/ref.',
                '--ld-wind-kb', '1000', '--skip-Ckmedian', '--num-bins', '5', '--nnls-exact']
    runpy.run_path(sys.argv[0], run_name='__main__')
