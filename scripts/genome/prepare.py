"""Make matched discovery and evaluator views from public BED and MAGE inputs."""
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

SITE = ["CHR", "SNP", "BP", "A1", "A2"]
FEATURES = ["base", "transcript", "exon", "near_tss", "low_maf"]
SOURCE = "https://doi.org/10.5281/zenodo.10535719"
BED = "1000G_phase3_common_norel"
HASHES = {
    "1000G_phase3_common_norel.bed": "4a33207e17ad1e7861db2dc7d849acba7b267e6f649afbcf0dd6603553331647",
    "1000G_phase3_common_norel.bim": "3184ad9c8afe03487f6c1ab0abd5ccf2c6665dce3a8cf67977331b1018a8ea2f",
    "1000G_phase3_common_norel.fam": "d16a66fee04a6dcfe8844c3100d6aa01df658b56e8849de3aa48451871af4750",
    "1000G_phase3_common_norel.fam2": "833478cbc4a10db395a433ba035064fcff8563cbe15b71956e26518b880c4f7c",

    "counts.gz": "b067f5389a983be3a0a22c186a27eb17793f4821b709d6515652847ef73cf77d",
    "meta.txt": "d3729189a1443e0b6e09caf6a13c3edaa4ff1a3bb552e147af4ffd385559c1e6",
    "refGene.txt.gz": "28e7fe22cf1923a6887c7b60e6004c75987f810b8374d4d396021a34ac0410d1",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(4194304), b''):
            h.update(b)
    return h.hexdigest()


def read_bed(path, n, m):
    require(path.stat().st_size == 3 + m*((n+3)//4), 'BED dimensions')
    with path.open('rb') as f:
        require(f.read(3) == b'\x6c\x1b\x01', 'Expected SNP-major PLINK BED')
    return np.memmap(path, mode='r', dtype='u1', offset=3, shape=(m, (n+3)//4))


# Each byte contains four ordered PLINK calls. Copy each quartet as one
# opaque 4-byte word, then view its bytes in the original order.
_CODES = (np.arange(256)[:, None] >> np.arange(0, 8, 2)) & 3
_QUARTETS = np.array([2, -1, 1, 0], dtype='i1')[_CODES].view('u4').ravel()


def unpack(raw, rows):
    """Decode SNP-major calls into a contiguous sample-by-marker matrix."""
    raw, rows = np.asarray(raw), np.asarray(rows)
    require(raw.ndim == 2 and raw.dtype == np.uint8 and rows.ndim == 1 and
            rows.dtype.kind in 'iu' and (rows >= 0).all() and
            (rows < 4*raw.shape[1]).all(), 'invalid BED data or sample index')
    out = np.empty((len(rows), len(raw)), dtype='i1')
    # Bound intermediate storage independently of chromosome length.
    step = max(1, (4 << 20)//max(4*raw.shape[1], len(rows), 1))
    for start in range(0, len(raw), step):
        calls = np.ascontiguousarray(_QUARTETS[raw[start:start+step]]).view('i1')
        out[:, start:start+step] = calls.T[rows]
    return out


def pack(x):
    require(np.isin(x, [0, 1, 2]).all(), 'non-hardcall')
    code = np.array([3, 2, 0], dtype='u1')[x.T]
    code = np.pad(code, [(0, 0), (0, -len(x) % 4)])
    return np.sum(code.reshape(len(code), -1, 4) << np.arange(0, 8, 2),
                  axis=2, dtype='u1').tobytes()


def phenotype(root):
    meta = pd.read_csv(root/'meta.txt', sep='\t').set_index('sample_kgpID')
    require(meta.index.is_unique, 'duplicate MAGE IDs')
    with gzip.open(root/'counts.gz', 'rt') as f:
        ids = next(f).split()[4:]
        require(len(set(ids)) == len(ids) and set(ids) == set(meta.index), 'MAGE IDs')
        total = np.zeros(len(ids))
        target = []
        for line in f:
            _, _, _, gene, counts = line.split('\t', 4)
            x = np.fromstring(counts, sep='\t')
            require(x.size == len(ids) and np.all(x >= 0), 'count format')
            total += x
            if gene == 'ENSG00000164308.17':
                target.append(x)
    require(len(target) == 1 and np.all(total > 0), 'ERAP2 missing')
    meta['y'] = pd.Series(np.log2(1 + 1e6*target[0]/total), index=ids)
    return meta.drop(['HG00237', 'NA11919'], errors='ignore')


def split(meta):
    # No outcome-dependent strata. EAS is never used for fitting.
    role = pd.Series('discovery', index=meta.index)
    for _, group in meta.groupby('population'):
        ids = sorted(group.index, key=lambda i: hashlib.sha256(('FM5/'+i).encode()).digest())
        role.loc[ids[:max(1, len(ids)//5)]] = 'within'
    role.loc[meta.continentalGroup == 'EAS'] = 'shift'
    return role


def intervals(root):
    result = {c: [[], [], []] for c in range(1, 23)}
    with gzip.open(root/'refGene.txt.gz', 'rt') as f:
        for line in f:
            r = line.split('\t')
            if r[2][3:] not in map(str, result):
                continue
            gene, exon, near = result[int(r[2][3:])]
            a, b = int(r[4]), int(r[5])
            gene.append((a, b))
            tss = a if r[3] == '+' else b-1
            near.append((tss-2000, tss+2001))
            exon.extend(zip(map(int, r[9].rstrip(',').split(',')),
                            map(int, r[10].rstrip(',').split(','))))
    return result


def overlap(bp, ranges):
    # One-based positions against zero-based half-open UCSC intervals.
    a, b = np.array(ranges).T
    return (np.searchsorted(np.sort(a), bp) > np.searchsorted(np.sort(b), bp)).astype(int)


def residual(y, design, n):
    coeff = np.linalg.lstsq(design[:n], y[:n], rcond=None)[0]
    e = y - design @ coeff
    return e / e[:n].std(ddof=1), coeff, e[:n].std(ddof=1)


def regress(x, y, q):
    # Frisch-Waugh-Lovell. A1 allele counts. y has already been residualised.
    xy = x.T @ y
    xx = (x*x).sum(0) - ((q.T @ x)**2).sum(0)
    require(np.all(xx > 1e-6), 'monomorphic after projection')
    df = len(x) - q.shape[1] - 1
    b = xy/xx
    se = np.sqrt((y @ y - b*xy) / (df*xx))
    z = b/se
    require(np.isfinite(z).all(), 'invalid GWAS')
    return b, se, z, 2*t.sf(abs(z), df)


def write_bed(prefix, sites, x, ids):
    Path(str(prefix)+'.bed').write_bytes(b'\x6c\x1b\x01' + pack(x))
    sites.assign(cm=0)[['CHR', 'SNP', 'cm', 'BP', 'A1', 'A2']].to_csv(
        str(prefix)+'.bim', sep='\t', header=False, index=False)
    with open(str(prefix)+'.fam', 'w') as f:
        for i in ids:
            print(i, i, 0, 0, 0, -9, file=f)


def prepare(root, stride):
    require(stride >= 1, 'invalid marker stride')
    for name, expected in HASHES.items():
        require(digest(root/name) == expected, name+' checksum')
    fam = pd.read_csv(root/(BED+'.fam'), sep=r'\s+', header=None)
    require(fam[1].is_unique, 'duplicate genotypes')
    meta = phenotype(root)
    meta = meta.loc[fam[1][fam[1].isin(meta.index)]].copy()
    check = pd.read_csv(root/(BED+'.fam2'), sep='\t').set_index('sample.ID').loc[meta.index]
    require((check.Population == meta.population).all(), 'population mismatch')
    require((check.sex == meta.sex.map({'XX': 2, 'XY': 1})).all(), 'sex mismatch')
    meta['role'] = split(meta)
    meta = meta.sort_values('role', kind='stable')
    rows = pd.Index(fam[1]).get_indexer(meta.index)
    n = (meta.role == 'discovery').sum()
    require(n > 300 and set(meta.role) == {'discovery', 'within', 'shift'}, 'insufficient overlap')
    print('participants', meta.role.value_counts().to_dict(), flush=True)
    dummies = pd.get_dummies(meta[['population', 'sex', 'batch']].astype(str), dtype=float)
    # Unknown target populations get the discovery average for population effects.
    dummies -= dummies.iloc[:n].mean()
    dummies.loc[meta.role == 'shift', dummies.columns.str.startswith('population_')] = 0
    design = np.column_stack([np.ones(len(meta)), dummies])
    u, s, _ = np.linalg.svd(design[:n], full_matrices=False)
    q = u[:, s > 1e-8]
    y, coef, scale = residual(meta.y.to_numpy(), design, n)
    Path('discovery').mkdir()
    Path('assessor').mkdir(mode=0o700)
    meta.assign(residual=y).to_csv('assessor/participants.tsv', sep='\t')
    # Discovery-only orthonormal basis, with no phenotypes or target rows.
    np.savetxt('discovery/q.tsv', q, delimiter='\t')
    np.savez('assessor/design.npz', design=design, coef=coef, scale=scale, q=q)
    bim = pd.read_csv(root/(BED+'.bim'), sep=r'\s+', header=None,
                      names=['CHR', 'SNP', 'cm', 'BP', 'A1', 'A2'])
    bed = read_bed(root/(BED+'.bed'), len(fam), len(bim))
    annotations = intervals(root)
    valid = (bim.A1.isin(list('ACGT')) & bim.A2.isin(list('ACGT')) &
             (bim.A1 != bim.A2) & ~bim.SNP.duplicated(False) &
             ~bim.duplicated(['CHR', 'BP'], keep=False))
    blocks, manifest = [], []
    for c in range(1, 23):
        sites = bim[valid & (bim.CHR == c)].sort_values('BP').iloc[::stride].copy()
        x = unpack(bed[sites.index], rows)
        ok = (x[:n] >= 0).all(axis=0)
        freq = x[:n].mean(axis=0)/2
        keep = ok & (freq >= .05) & (freq <= .95)
        sites = sites[keep].reset_index(drop=True)
        x = x[:, keep]
        require(len(sites) >= 40, 'too few common SNPs')
        sites['freq'] = freq[keep]
        sites['base'] = 1
        for k, ranges in zip(FEATURES[1:4], annotations[c]):
            sites[k] = overlap(sites.BP, ranges)
        sites['low_maf'] = (np.minimum(sites.freq, 1-sites.freq) < .2).astype(int)
        sites['sd'] = x[:n].std(axis=0, ddof=1)
        sites['N'] = n
        for k, v in zip(['b', 'se', 'Z', 'p'], regress(x[:n].astype(float), y[:n], q)):
            sites[k] = v
        sites['MAF'] = np.minimum(sites.freq, 1-sites.freq)
        for idx in np.array_split(np.arange(len(sites)), int(np.ceil(len(sites)/600))):
            block = len(blocks)+1
            sites.loc[idx, 'block'] = block
            blocks.append((block, c, int(sites.BP.iloc[idx[0]]), int(sites.BP.iloc[idx[-1]])))
        sites['block'] = sites.block.astype(int)
        prefix = 'discovery/ref.'+str(c)
        write_bed(prefix, sites, x[:n], meta.index[:n])
        np.save('assessor/target.'+str(c), x[n:])
        sites[SITE+FEATURES].to_csv(prefix+'.annot.gz', index=False, sep='\t')
        np.savetxt(prefix+'.l2.M', [sites[FEATURES].sum()], fmt='%d', delimiter='\t')
        sites[['SNP','b','se','Z','p']].to_csv('assessor/observed.tsv', mode='a', header=c==1,
                                               index=False, sep='\t')
        sites.drop(columns=['b','se','Z','p']).to_csv(prefix+'.tsv', index=False, sep='\t')
        manifest.append(dict(chr=c, eligible_sites=len(keep), retained=len(sites)))
        print(manifest[-1], flush=True)
    pd.DataFrame(blocks, columns=['Block', 'Chrom', 'Start', 'End']).to_csv(
        'discovery/blocks', sep='\t', index=False)
    for ext, offset in [('bed', 3), ('bim', 0), ('fam', 0)]:
        with open('discovery/all.'+ext, 'wb') as f:
            for c in range(1, 2 if ext == 'fam' else 23):
                data = Path('discovery/ref.%s.%s' % (c, ext)).read_bytes()
                f.write(data[0 if c == 1 else offset:])
    Path('assessor/coverage.json').write_text(json.dumps(dict(stride=stride, files=HASHES,
        chromosomes=manifest, n=int(n), rank=q.shape[1]), indent=2))


if __name__ == '__main__':
    prepare(Path(sys.argv[1]), int(sys.argv[2]))
