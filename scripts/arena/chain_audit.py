"""Check GCTB arena runs with independent seeds. Reads no causal labels."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_run(prefix, log):
    text = Path(log).read_text()
    if ('MCMC cycles completed.' not in text or 'Analysis finished:' not in text
            or text.count('Analysis started:') != 1):
        raise ValueError('incomplete or concatenated run')
    fields = re.findall(r'^--(\S+)(?:[ \t]+(.*))?$', text, re.M)
    options = dict(fields)
    modes = set(options) & {'sbayes', 'gwfm'}
    if (len(options) != len(fields) or len(modes) != 1 or options[modes.pop()] != 'RC'
            or not {'annot', 'ldm-eigen', 'gwas-summary', 'seed', 'out'} <= options.keys()):
        raise ValueError('expected annotated SBayesRC or GWFM arena command')
    for name in ('annot', 'ldm-eigen', 'gwas-summary'):
        options[name] = str(Path(options[name]).resolve())
    if Path(options.pop('out')).resolve() != Path(prefix).resolve():
        raise ValueError('result and log prefixes differ')
    seed = int(options.pop('seed'))
    for key, pattern in [('version', r'GCTB (\S+)'), ('burn', r'Burn-in: (\d+) iterations'),
                         ('length', r'Chain length: (\d+) iterations')]:
        match = re.search(pattern, text)
        if not match:
            raise ValueError('missing version or chain settings')
        options[key] = match[1]
    result = Path(str(prefix)+'.snpRes')
    d = pd.read_csv(result, sep=r'\s+', dtype={'Name': str}, keep_default_na=False)
    if d.empty or not d.Name.is_unique or not d.PIP.between(0., 1.).all():
        raise ValueError('invalid SNP results')
    return options, seed, d.set_index('Name'), digest(result)


def audit(summary, annot, ld, runs, dest):
    """Require complete variant coverage and identical effect allele orientation."""
    if len(runs) < 2 or len({Path(p).resolve() for p, _ in runs}) != len(runs):
        raise ValueError('supply independent runs')
    summary, annot, ld, dest = map(Path, (summary, annot, ld, dest))
    source = pd.read_csv(summary, sep=r'\s+', dtype=str, keep_default_na=False)
    names = source.SNP
    ann = pd.read_csv(annot, sep=r'\s+', dtype=str, keep_default_na=False)
    info = pd.read_csv(ld/'snp.info', sep=r'\s+', dtype=str, keep_default_na=False)
    if (source.empty or not names.is_unique or not names.equals(ann.SNP)
            or not names.equals(info.ID) or not source[['A1', 'A2']].equals(info[['A1', 'A2']])):
        raise ValueError('misaligned input markers or alleles')
    options = {'gwas-summary': str(summary.resolve()), 'ldm-eigen': str(ld.resolve()),
               'annot': str(annot.resolve())}
    values, hashes = {}, {}
    for prefix, log in runs:
        settings, seed, d, fingerprint = read_run(prefix, log)
        if not values:
            if any(settings[k] != v for k, v in options.items()):
                raise ValueError('run does not match supplied inputs')
            options = settings
        elif settings != options:
            raise ValueError('changed analysis settings or inputs')
        if seed in values:
            raise ValueError('repeated seed')
        if len(d) != len(names) or not names.isin(d.index).all():
            raise ValueError('incomplete marker set')
        d = d.loc[names].reset_index()
        if not d[['A1', 'A2']].equals(source[['A1', 'A2']]):
            raise ValueError('alleles differ')
        values[seed], hashes[seed] = d.PIP.to_numpy(), fingerprint
    matrix = np.array(list(values.values()))
    high = matrix >= .9
    frame = pd.DataFrame({'SNP': names, **{f'pip_{k}': v for k, v in values.items()},
                          'mean_pip': matrix.mean(0), 'range_pip': np.ptp(matrix, axis=0),
                          'calls_90': high.sum(0)})
    record = dict(seeds=list(values), markers=len(frame), original=int(high[0].sum()),
                  unanimous=int(high.all(0).sum()), any_call=int(high.any(0).sum()),
                  average=int((frame.mean_pip >= .9).sum()),
                  original_unstable=int((high[0] & (frame.range_pip > .10)).sum()),
                  result_sha256=hashes, summary_sha256=digest(summary), annot_sha256=digest(annot),
                  ld_sha256={p.name: digest(p) for p in sorted(ld.iterdir()) if p.is_file()})
    dest.mkdir()
    frame.to_csv(dest/'chain_audit.csv', index=False)
    (dest/'diagnostic.json').write_text(json.dumps(record, indent=2))
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('summary', 'annot', 'ld', 'dest'):
        parser.add_argument('--'+name, required=True, type=Path)
    parser.add_argument('--run', dest='runs', action='append', nargs=2,
                        metavar=('PREFIX', 'LOG'), required=True)
    audit(**vars(parser.parse_args()))
