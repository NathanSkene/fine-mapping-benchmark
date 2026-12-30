"""Arena file contracts. The checks available to fit never read assessor truth."""
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = 'arena-fit/v3'
PARENTS = {'susie_learned': 'susie', 'fb_learned': 'fb', 'fb_shared': 'susie'}
KEYS = ['cell', 'ld', 'method']


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def scan_input(folder, shape):
    """Verify block layout and marker order against the pre-simulation panel."""
    raw = (folder/'scan.csv').read_bytes()
    scan = pd.read_csv(io.BytesIO(raw), dtype={'snp': str})
    keys = ['snp', 'block', 'chrom', 'pos']
    sites = pd.read_csv(folder.parent.parent/'sites.csv', usecols=keys, dtype={'snp': str})
    if (len(shape) != 3 or shape[1] != shape[2] or not shape[0] or not shape[1]
            or len(scan) != shape[0]*shape[1]
            or not np.array_equal(scan.block, np.repeat(np.arange(shape[0]), shape[1]))
            or scan[keys].isna().any().any() or not scan.snp.is_unique
            or scan.n.nunique() != 1 or not scan.groupby('block').chrom.nunique().eq(1).all()
            or not scan[keys].equals(sites[keys])):
        raise ValueError(f'{folder}: incorrect block layout or marker order')
    if (not np.isfinite(scan.z).all() or not np.isfinite(scan.n).all() or (scan.n <= 0).any()
            or ('information' in scan) != (folder.name == 'covered')
            or ('information' in scan and (not np.isfinite(scan.information).all()
                                           or (scan.information <= 0).any()))):
        raise ValueError(f'{folder}: invalid scan or information')
    return scan, digest(raw)


def ld_digest(path):
    """Bind dtype, shape, order and matrix entries without copying the panel."""
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_fit(folder, name, scan, scan_hash, ld_hash, *, allow_legacy=False):
    """Validate the receipt before using results for scoring or prior learning."""
    path = folder/f'{name}.json'
    rec = json.loads(path.read_text())
    if ([rec.get(k) for k in KEYS] != [folder.parent.name, folder.name, name]
            or rec.get('status') not in ('ok', 'failed', 'refused')):
        raise ValueError(f'{path}: incorrect fit identity or status')
    legacy = not {'format', 'scan_sha256', 'ld_sha256', 'result_sha256', 'parent_sha256'}.intersection(rec)
    if legacy:
        if not allow_legacy:
            raise ValueError(f'{path}: unverified positional receipt requires --allow-legacy')
    elif rec.get('scan_sha256') != scan_hash:
        raise ValueError(f'{path}: scan or receipt version mismatch')
    elif rec.get('format') == 'arena-fit/v2' and 'ld_sha256' not in rec:
        if not allow_legacy:
            raise ValueError(f'{path}: unverified LD requires --allow-legacy')
    elif rec.get('format') != VERSION or rec.get('ld_sha256') != ld_hash:
        raise ValueError(f'{path}: LD or receipt version mismatch')
    result = folder/f'{name}.result'
    if rec['status'] != 'ok':
        if result.exists() or 'result_sha256' in rec:
            raise ValueError(f'{path}: stale result for an unanswered arm')
        return rec, None
    if not legacy and name in PARENTS:
        parent = folder/f'{PARENTS[name]}.result'
        if rec.get('parent_sha256') != digest(parent.read_bytes()):
            raise ValueError(f'{path}: plain fit changed after prior learning')
    raw = result.read_bytes()
    if not legacy and rec.get('result_sha256') != digest(raw):
        raise ValueError(f'{path}: result checksum mismatch')
    d = pd.read_csv(io.BytesIO(raw), dtype={'snp': str})
    if (list(d) != (['pip', 'beta'] if legacy else ['snp', 'pip', 'beta'])
            or len(d) != len(scan) or not d.index.equals(scan.index)
            or (not legacy and not d.snp.equals(scan.snp))
            or not np.isfinite(d[['pip', 'beta']]).all().all() or not d.pip.between(0, 1).all()):
        raise ValueError(f'{path}: invalid result values or marker order')
    return rec, d


def check_grid(folders, expected):
    """Reject orphan results and missing registered fits before any tables are published."""
    actual = set()
    for f in folders:
        receipts = {p.stem for p in f.glob('*.json')}
        orphans = {p.stem for p in f.glob('*.result')} - receipts
        if orphans:
            raise ValueError(f'{f.parent.name}/{f.name}: {sorted(orphans)[0]} missing receipt')
        actual.update((f.parent.name, f.name, name) for name in receipts)
    if not actual:
        raise ValueError('no arena fits to score')
    if expected is not None:
        table = pd.read_csv(Path(expected), dtype=str, keep_default_na=False)
        if (list(table) != KEYS or table.empty or table.duplicated().any()
                or table.eq('').any().any()):
            raise ValueError('expected a unique nonempty cell,ld,method grid')
        wanted = set(table.itertuples(index=False, name=None))
        if actual != wanted:
            raise ValueError(f'fit grid mismatch, missing {sorted(wanted-actual)}, '
                             f'unexpected {sorted(actual-wanted)}')
