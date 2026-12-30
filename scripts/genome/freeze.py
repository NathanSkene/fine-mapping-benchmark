"""Freeze a measured or simulated discovery scan and matched private test outcomes."""
from pathlib import Path
import json
import sys
from datetime import date

import numpy as np
import pandas as pd

from settings import settings
from prepare import (SITE, FEATURES, SOURCE, digest, read_bed, regress, require,
                     residual, unpack)

TRAITS = ['ERAP2', 'sparse', 'enriched', 'diffuse', 'null']
METHODS = ['marginal', 'susie', 'polyfun', 'sbayesrc', 'gwfm', 'fb']


def load_chr(c):
    return pd.read_csv(f'discovery/ref.{c}.tsv', sep='\t')


def train(c, sites, columns=None):
    """Validate the full BED, then decode only the requested markers."""
    n = int(sites.N.iloc[0])
    packed = read_bed(Path(f'discovery/ref.{c}.bed'), n, len(sites))
    if columns is None:
        return unpack(packed, np.arange(n))
    columns = np.asarray(columns)
    require(columns.ndim == 1 and columns.dtype.kind in 'biu' and
            (len(columns) == len(sites) if columns.dtype.kind == 'b' else
             (columns >= 0).all() and (columns < len(sites)).all()), 'invalid BED selection')
    # Match train(c, sites)[:, columns] layout for downstream BLAS.
    return np.asfortranarray(unpack(packed[columns], np.arange(n)))


def complete(sites):
    require(set(sites.CHR) == set(range(1, 23)) and sites.SNP.is_unique and
            sites.N.nunique() == 1 and np.isfinite(sites[['b', 'se', 'Z', 'freq', 'p']]).all().all()
            and sites.se.gt(0).all(), 'invalid autosome scan')


def ledger(trait, seed, sample, sites, paths):
    n = int(sites.N.iloc[0])
    require(n == (sample.role == 'discovery').sum() and sample.index.is_unique,
            'sample overlap or count error')
    populations = sample[sample.role == 'discovery'].population.value_counts().to_dict()
    src = 'Internal discovery-only regression. See assessor/participants.tsv and assessor/coverage.json'
    pheno = ('ERAP2 ENSG00000164308.17 log2(1 + counts per million filtered gene counts)'
             if trait == 'ERAP2' else f'Synthetic {trait}, seed {seed}, 1KGP Phase 3 genotype panel')
    common = dict(trait=trait, phenotype=pheno, ancestry=str(populations), study_source=SOURCE,
        release_source=src, selection_reason='Open paired genotypes and independently held-out people',
        published_sample=dict(definition='MAGE source panel, no published GWAS used',
                              values=dict(panel=731), source=SOURCE),
        analysed_sample=dict(definition='Quantitative discovery only, residual SD units per A1 allele',
                             values=dict(N=n, populations=populations), source=src),
        release_scope='reduced', excluded_cohorts=[dict(name='EAS, within-population holdouts, '
            'swap IDs and unmatched participants', reason='Independent test and genotype QC', source=src)],
        twentythreeandme=dict(status='not_applicable', published_status='not_applicable', source=SOURCE),
        authorised_access_search=dict(locations=['Zenodo 10535719','Figshare 17838962','CX3 lab RDS'],
            date=str(date.today()), finding='Public paired cohort. No controlled participant records used.'),
        alternatives_checked=[dict(id='UKB', source='https://www.ukbiobank.ac.uk/',
                                    access='Local authorisation unconfirmed. Excluded.')],
        cohort_overlap=dict(status='none_known', handling='Unrelated panel, exclusive individual splits, '
            'discovery LD only. No external GWAS.', source=src+' and https://github.com/privefl/bigsnpr/blob/master/data-raw/1000G-phase3-common-norel.R'),
        decision='accepted', genome_build='GRCh37',
        counts_by_chromosome=sites.CHR.value_counts().to_dict())
    return dict(datasets=[dict(common, id=trait+'-'+p.suffix[1:], file=str(p.resolve()), sha256=digest(p))
                          for p in paths])


def simulate(sites, sample, trait, seed):
    rng = np.random.default_rng(seed)
    n = int(sites.N.iloc[0])
    p = np.ones(len(sites))
    if trait == 'enriched':
        p += 12 * sites.exon.to_numpy() + 6 * sites.near_tss.to_numpy()
    count = {'sparse': 22, 'enriched': 22, 'diffuse': 2000, 'null': 0}[trait]
    causal = rng.choice(len(p), count, replace=False, p=p/p.sum())
    truth = np.zeros(len(p))
    truth[causal] = rng.normal(size=count)
    g = np.zeros(len(sample))
    for c, frame in sites.groupby('CHR'):
        index = frame.index[truth[frame.index] != 0]
        if len(index):
            columns = frame.index.get_indexer(index)
            target = np.load(f'assessor/target.{c}.npy', mmap_mode='r')
            x = np.vstack([train(c, frame, columns), target[:, columns]])
            mean = 2*sites.freq.to_numpy()[index]
            g += (np.where(x < 0, mean, x)-mean) @ (truth[index]/sites.sd.to_numpy()[index])
    if count:
        g = g/g[:n].std()
    design = np.load('assessor/design.npz')
    y, _, _ = residual(g + rng.normal(size=len(sample)), design['design'], n)
    for c, frame in sites.groupby('CHR'):
        stats = regress(train(c, frame).astype(float), y[:n], design['q'])
        sites.loc[frame.index, ['b','se','Z','p']] = np.column_stack(stats)
    return y, truth != 0


def freeze(trait, seed, control="observed"):
    require(control in ["observed", "shuffled"], "control")
    require(trait in TRAITS, 'unregistered trait')
    sample = pd.read_csv('assessor/participants.tsv', sep='\t', index_col=0)
    sites = pd.concat([load_chr(c) for c in range(1, 23)], ignore_index=True)
    if trait == 'ERAP2' and 'Z' not in sites:
        stats = pd.read_csv('assessor/observed.tsv', sep='\t')
        require(stats.SNP.equals(sites.SNP), 'phenotype variant order')
        sites[['b','se','Z','p']] = stats[['b','se','Z','p']]
    run = Path(f'{trait}-{seed}')
    run.mkdir()
    private = Path('assessor')/run
    private.mkdir()
    if trait == 'ERAP2':
        require(seed == 47, 'Do not count duplicate measured panels')
        y = sample.residual.to_numpy()
    else:
        y, truth = simulate(sites, sample, trait, seed)
        np.save(private/'truth.npy', truth)
        np.save(private/'train.npy', y[:int(sites.N.iloc[0])])
    np.save(private/'y.npy', y[int(sites.N.iloc[0]):])
    complete(sites)
    if control == 'shuffled':
        from shuffle import shuffle, install
        require(not list(Path('discovery').glob('*.parquet')) and
                not list(Path('assessor').glob('*/registration.json')), 'fresh panel required')
        marks = shuffle(sites)
        sites[FEATURES] = marks[FEATURES]
        # Keep the measured scan out of simulation inputs.
        install(sites.drop(columns=['b', 'se', 'Z', 'p']))

    ma = run/'scan.ma'
    txt = run/'scan.tsv'
    sites[['SNP','A1','A2','freq','b','se','p','N']].to_csv(ma, sep='\t', index=False)
    sites[SITE+['MAF','N','Z']].to_csv(txt, sep='\t', index=False)
    sites[['SNP']+FEATURES].rename(columns={'base':'Intercept'}).to_csv(
        run/'annot', sep='\t', index=False)
    (private/'release.json').write_text(json.dumps(ledger(trait, seed, sample, sites, [ma, txt]), indent=2))
    (run/'settings.json').write_text(json.dumps(settings(), indent=2))
    (run/'block_ld.txt').write_text(settings()['block_ld'] + '\n')
    inputs = [ma, txt, run/'settings.json', run/'block_ld.txt', run/'annot',
              Path('discovery/blocks'), Path('discovery/q.tsv'), *sorted(Path('discovery').glob('ref.*')),
              *sorted(Path('discovery').glob('all.*'))]
    (private/'registration.json').write_text(json.dumps(dict(
        methods=METHODS, settings=settings(), seed=seed, trait=trait, control=control, inputs={str(p):digest(p) for p in inputs},
        assessor={str(p):digest(p) for p in [*sorted(private.glob('*.npy')),
                  Path('assessor/participants.tsv'), Path('assessor/design.npz'), *sorted(Path('assessor').glob('target.*.npy'))]}), indent=2))


if __name__ == '__main__':
    freeze(sys.argv[1], int(sys.argv[2]), *sys.argv[3:])
