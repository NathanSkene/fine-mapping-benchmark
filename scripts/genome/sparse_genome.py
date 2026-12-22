"""Paired sparse posterior arms on a frozen discovery scan. No assessor input."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

from freeze import train, load_chr
from prepare import FEATURES, digest, require
from settings import block_ld

REVISION = 'fdf7d26660926860222e317630cb52888faf10bf'
ARMS = ('neural_raw', 'neural_projected', 'mixture_raw', 'mixture_projected',
        'flat_raw', 'flat_projected')


def read_odds(path, ids):
    t = pd.read_csv(path, sep='\t', keep_default_na=False, dtype={'variant_names': str})
    require(list(t) == ['variant_names', 'odds'] and ids.equals(t.variant_names),
            'neural profile order')
    a = t.odds.to_numpy(float)
    require(np.isfinite(a).all() and (a > 0).all(), 'invalid neural profile')
    return a/a.mean()


def score(run, odds_path, dest):
    method = Path(os.environ['FM_SPARSE']).resolve()
    require(subprocess.check_output(['git', '-C', method, 'rev-parse', 'HEAD']).decode().strip()
            == REVISION and not subprocess.check_output(['git', '-C', method, 'status',
                                                         '--porcelain']), 'method checkout')
    sys.path.insert(0, str(method))
    from scripts import genome_posterior as model
    require(Path(model.__file__).resolve() == method/'scripts/genome_posterior.py', 'module path')
    scan = pd.read_csv(run/'scan.tsv', sep='\t')
    require(scan.SNP.is_unique and scan.N.nunique() == 1 and set(scan.CHR) == set(range(1, 23)),
            'complete autosomal scan required')
    odds = read_odds(odds_path, scan.SNP)
    q = np.loadtxt('discovery/q.tsv', ndmin=2)
    dest.mkdir()
    registration = dict(scan=digest(run/'scan.tsv'), odds=digest(odds_path),
                        projection=digest('discovery/q.tsv'), revision=REVISION,
                        arms=list(ARMS), sigma_sq=.0899)
    (dest/'settings.json').write_text(json.dumps(registration, indent=2))
    output = {'SNP': scan.SNP}
    diagnostics = []
    for mode, projection in [('projected', q), ('raw', None)]:
        neural, mixture = {}, {}
        offset = 0
        for chrom in range(1, 23):
            sites = load_chr(chrom)
            keys = ['SNP', 'A1', 'A2', 'CHR', 'BP', 'N']
            part = scan.iloc[offset:offset+len(sites)]
            require(np.array_equal(sites[keys].values, part[keys].values), 'allele or order drift')
            dosage = train(chrom, sites).astype(float)
            require(np.allclose(dosage.mean(axis=0)/2, sites.freq, atol=1e-9), 'dosage orientation')
            neural[chrom], mixture[chrom] = [], []
            n = int(sites.N.iloc[0])
            df = n-2 if projection is None else n-q.shape[1]-1
            cursor = 0
            for _, block in sites.groupby('block', sort=False):
                pos = block.index.to_numpy()
                require(np.array_equal(pos, np.arange(cursor, cursor+len(block))), 'split block')
                cursor += len(block)
                ld = block_ld(dosage[:, pos], projection)
                args = (part.Z.to_numpy()[pos], ld, block[FEATURES[1:]].values, n, df)
                neural[chrom].append(model.evidence(*args, relative_odds=odds[offset+pos]))
                mixture[chrom].append(model.evidence(*args))
            offset += len(sites)
        require(offset == len(scan), 'missing markers')
        for label, blocks in [('neural', neural), ('mixture', mixture), ('flat', mixture)]:
            arm = label+'_'+mode
            prior = model.held_out_prior(blocks, flat=label == 'flat')
            values = []
            for chrom, group in blocks.items():
                diagnostics.append(dict(method=arm, chromosome=chrom, blocks=len(group),
                                        mean_odds=prior[chrom].sum(0) @ model.RATES))
                values.extend(b.predict(prior[chrom])[0] for b in group)
            output[arm] = np.concatenate(values)
    pd.DataFrame(diagnostics).to_csv(dest/'priors.csv', index=False)
    pd.DataFrame(output).to_csv(dest/'scores.tsv', sep='\t', index=False)
    receipt = {name: digest(dest/name) for name in ['settings.json', 'priors.csv', 'scores.tsv']}
    (dest/'receipt.json').write_text(json.dumps(receipt, indent=2))


def load_scores(run, dest, scan):
    reg = json.loads((dest/'settings.json').read_text())
    require(reg['revision'] == REVISION and reg['arms'] == list(ARMS)
            and reg['scan'] == digest(run/'scan.tsv') and reg['sigma_sq'] == .0899
            and reg['projection'] == digest('discovery/q.tsv'), 'candidate settings drift')
    receipt = json.loads((dest/'receipt.json').read_text())
    require(all(receipt[k] == digest(dest/k) for k in ['settings.json', 'scores.tsv', 'priors.csv']),
            'candidate receipt mismatch')
    df = pd.read_csv(dest/'scores.tsv', sep='\t')
    require(scan.SNP.equals(df.SNP) and scan.SNP.is_unique and set(df) == {'SNP', *ARMS},
            'candidate identifier mismatch')
    require(all(df[a].between(0, 1).all() for a in ARMS), 'invalid candidate scores')
    return df


if __name__ == '__main__':
    score(*map(Path, sys.argv[1:]))
