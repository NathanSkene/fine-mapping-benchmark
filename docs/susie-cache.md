# Reusing raw LD for SuSiE and PolyFun

Opt in only when several fits use the **same audited discovery panel**.
The cache contains sensitive genotype correlations. Keep it in private
storage outside Git and separate from the assessment files. Budget
eight bytes per squared block width, summed across blocks, plus the
manifest. Report cache construction time and disk use separately from
the cost of each fit.

## Build once

Use the analysis host and the same R version as for the fits. Install
`digest` in the R library available to `Rscript --vanilla`. The benchmark
already pins `susieR` to 0.15.57. Run in the audited working directory
containing `discovery/`. Select a fresh, absolute cache path. The path's
parent directory must exist.

```sh
set -eu
umask 077
export BLOCK_LD=raw
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
scripts=/absolute/path/to/fine-mapping-benchmark/scripts/genome
cache=/private/path/to/new-cache
pin=$(Rscript --vanilla "$scripts/susie_cache.R" "$cache")
printf '%s\n' "$pin"
```

Save the printed SHA-256 in the trusted run record outside the cache,
along with the software digests and panel provenance. A failed build
leaves its directory for diagnosis. Retry in a fresh directory.

## Fit on an identical panel

Verify the release ledger for each new run as usual. Supply the saved
digest from the build record. Computing it from an unverified cache at
read time would defeat the integrity check. With the variables below,
both arms use the cache. The PolyFun arm still requires its own fitted
prior files for this scan.

```sh
export SUSIE_LD_CACHE="$cache" SUSIE_LD_SHA256="$pin"
Rscript --vanilla "$scripts/susie.R" "$run" susie
Rscript --vanilla "$scripts/susie.R" "$run" polyfun
```

A later invocation of `run.sh` inherits these variables. Unset **both**
for ordinary BED decoding or projected LD. The cached mode requires
support for hard links within the run directory. Failed fits may leave
a `.part` file. Preserve the failure and retry in a fresh run directory.

## What is verified

The manifest binds the raw mode, format, R version, chromosome BED,
BIM, FAM and site tables, ordered discovery participants in `all.fam`
and the block boundaries in `blocks`. A metadata change, including a
shuffled annotation table, requires a new cache. Build checks include
marker and allele order, chromosome and block order, sample counts,
BED layout and length, missing discovery calls, frequencies and standard
deviations. Each block uses the original R `cor(x)` calculation. Each
reader hashes the exact bytes before decoding that matrix. It also
checks the scan and supplied prior against the reference variants.
These checks cannot establish the provenance of a mislabeled input
panel. Verify the release on the host first and keep the panel and
cache immutable while in use.

No scan statistics, fitted priors or predictions enter the cache. The
method recomputes posteriors, convergence checks and per-allele effects
for every arm and scan. An absent pin, corrupt block, changed panel or
incompatible mode fails the arm. There is no silent fallback.

Run `python scripts/genome/test_susie_cache.py` for a synthetic test of
both arms, byte-identical prediction files and rejection of corrupted
inputs, including damage to the final block.
