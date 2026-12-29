# Preparing LD for the GCTB arena methods

GWFM, SBayesR and SBayesRC share a GCTB panel for the same LD and
ordered variant metadata. The arena writes the eigen files, marker and
block tables and pair list into a temporary sibling directory, checks
their SHA-256 digests, then publishes the complete directory in one
rename. Concurrent fits can build the same panel. Only one can publish
it. The other verifies the winning directory before using it.

## Reuse and recovery

Treat input files and published panels as immutable. The new arena.json
receipt binds the LD values, array shape and dtype, generated ordered
marker table and each GCTB input file. Scores and fitted effects can
vary between scans. The panel can be shared when all these inputs
agree. Verification reads the LD and panel files on every reuse. The
receipt detects stale and incomplete outputs, and assumes a trusted
directory.

Earlier directories with only ldm.info as a completion marker are
rejected. If verification fails, keep the old results for audit. Start
a fresh panel directory in a separate run root with the intended
inputs and let the adapter rebuild the files. Never copy a receipt to
another panel or modify a cache being used by a running fit.

## Parallelism and tests

To prepare independent eigen blocks concurrently, pin numerical library
threads **before starting Python** and pass the worker budget to the
usual fit command. The adapter uses the same budget in the later GCTB
process. Each preparation worker holds a block and its eigensystem in
memory. Choose the budget to fit the available cores and RAM.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python scripts/arena/run.py fit "$ROOT" --cell sparse-1 --ld exact --methods gwfm --threads 2
```

With any of these variables unset or different from 1 the adapter
builds the panel serially. Limit the sum of workers across simultaneous
fits. Eigensystems still come from NumPy. The optional Blood exporter
uses a read-only descriptor through /dev/fd on macOS and Linux so it
reads the same file even if the pathname changes. A detected change
aborts publication. Keep the same Python, NumPy and BLAS versions for
reproduction. Follow the [build instructions](arena.md#runtime-options)
and run the additional synthetic tests from the repository root.

```sh
unset FM_LDTAGS
python scripts/arena/test_eigen.py
FM_LDTAGS="$PWD/scripts/arena/blood/ldtags" python scripts/arena/test_eigen.py
```
