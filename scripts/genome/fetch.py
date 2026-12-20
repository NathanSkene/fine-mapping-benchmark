"""Acquire public inputs only. Run on a networked staging host, never a compute node."""
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

from prepare import BED, HASHES, digest, require

ZENODO = 'https://zenodo.org/records/10535719/files/MAGE.v1.0.data.zip?download=1'
SIZE = 59477326151


def download(url, path, byte_range=None):
    args = ['curl', '-fsSL', '--retry', '2', '--max-time', '3600']
    if byte_range:
        a, b = byte_range
        args += ['--range', f'{a}-{b}', '--max-filesize', str(b-a+1)]
    subprocess.run([*args, url, '-o', str(path)], check=True)
    if byte_range:
        require(path.stat().st_size == b-a+1, 'wrong range')


def fetch(root):
    root.mkdir(mode=0o700)
    panel = root/'genotypes.zip'
    download('https://ndownloader.figshare.com/files/17838962', panel)
    require(digest(panel) == 'bfdf17302e43f6f01e79885a600ef7b256f2dee93f4dbd5d0c3a8b658c3daa66',
            'genotype release mismatch')
    with ZipFile(panel) as z:
        for ext in ['bed', 'bim', 'fam', 'fam2']:
            name = BED+'.'+ext
            with z.open(name) as source, (root/name).open('wb') as dest:
                shutil.copyfileobj(source, dest)
    download('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz',
             root/'refGene.txt.gz')
    # ZIP64 uses absolute offsets. Reconstruct the central directory and two verified
    # byte ranges in a local sparse file. No need to fetch the QTL analysis results.
    tmp = root/'mage.sparse'
    part = root/'part'
    with tmp.open('xb') as f:
        for a, b in [(SIZE-1048576, SIZE-1), (5845656331,5885688770), (59476178681,59476218283)]:
            download(ZENODO, part, (a,b))
            f.seek(a)
            f.write(part.read_bytes())
    with ZipFile(tmp) as z:
        for suffix, name in [('/raw_pseudocounts.filtered.TSS.MAGE.v1.0.bed.gz','counts.gz'),
                             ('/sample.metadata.MAGE.v1.0.txt','meta.txt')]:
            member, = [item for item in z.namelist() if item.endswith(suffix)]
            (root/name).write_bytes(z.read(member))
    for name, expected in HASHES.items():
        require(digest(root/name) == expected, name+' checksum')
    tmp.unlink()
    part.unlink()


if __name__ == '__main__':
    fetch(Path(sys.argv[1]))
