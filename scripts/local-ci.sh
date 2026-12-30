#!/usr/bin/env bash
# Local checks on synthetic fixtures. Leave the package logs for inspection.
set -euo pipefail
cd "$(dirname "$0")/.."
root="$PWD"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 R_PROFILE_USER=/dev/null _R_CHECK_FORCE_SUGGESTS_=false
unset FM_LDTAGS
py="${PYTHON:-python3}"
"$py" scripts/genome/test.py
"$py" scripts/genome/test_susie_cache.py
"$py" scripts/arena/test.py
"$py" scripts/arena/test_eigen.py
for f in scripts/genome/*.sh scripts/genome/*.pbs scripts/local-ci.sh; do bash -n "$f"; done
Rscript --vanilla scripts/rounds/test.R
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fm-check.XXXXXXXX")
echo "R package logs in $tmp"
cd "$tmp"
R CMD build "$root"
R CMD check --no-manual fmbenchmark_*.tar.gz
if grep -Eq 'Status:.*(ERROR|WARNING)' fmbenchmark.Rcheck/00check.log; then exit 1; fi
