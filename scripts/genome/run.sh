#!/usr/bin/env bash
# Called once per registered cell, in a new private directory.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
trait=${1:?trait}
seed=${2:?seed}
control=${3:?observed or shuffled}
run="$trait-$seed"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLCONFIGDIR="$PWD/plotcache" PYTHONDONTWRITEBYTECODE=1
mkdir logs
exec >logs/run.log 2>&1
date -u
sha256sum "$here"/*.py "$here"/*.R "$here"/*.sh "$AUDIT" "$GCTB" > logs/software.sha256
[[ $(git -C "$POLYFUN" rev-parse HEAD) == 8b17b4ec87fde11f8d216c049c08d1420cd25de6 ]]
[[ -z $(git -C "$POLYFUN" status --porcelain --untracked-files=no) ]]
inventory='from importlib.metadata import distributions; print("\n".join(sorted(d.name+"=="+d.version for d in distributions())))'
"$PYTHON" -c "$inventory" > logs/environment.txt
"$PF_PYTHON" -c "$inventory" > logs/polyfun-environment.txt
Rscript --vanilla -e 'library(susieR); print(sessionInfo())' > logs/R.txt
"$PYTHON" "$here/test.py"
"$PYTHON" "$here/prepare.py" "$INPUT" "$STRIDE"
"$PYTHON" "$here/freeze.py" "$trait" "$seed" "$control"
"$PYTHON" "$AUDIT" "assessor/$run/release.json" --verify-files > logs/audit.json
printf '%s\n' "$trait" "$seed" "$control" "$STRIDE" "${SMOKE:-0}" > logs/settings
# Keep every exit status and continue independent arms after failure.
attempt() {
    local name=$1
    shift
    local code=0
    "$@" >"logs/$name.log" 2>&1 || code=$?
    printf '%s\n' "$code" >"logs/$name.exit"
    return "$code"
}
(
    attempt ld bash "$here/gctb.sh" ld || exit 1
    attempt sbayesrc bash "$here/gctb.sh" "$run" sbayesrc || true
    attempt gwfm bash "$here/gctb.sh" "$run" gwfm
) &
gctb_pid=$!
(
    attempt ldscore "$PF_PYTHON" "$here/priors.py" "$POLYFUN" ld || exit 1
    attempt prior "$PF_PYTHON" "$here/priors.py" "$POLYFUN" "$run" || exit 1
    attempt polyfun Rscript --vanilla "$here/susie.R" "$run" polyfun
) &
pf_pid=$!
attempt susie Rscript --vanilla "$here/susie.R" "$run" susie &
susie_pid=$!
attempt fb "$PYTHON" "$here/fb.py" "$run" &
fb_pid=$!
for pid in "$pf_pid" "$gctb_pid" "$susie_pid" "$fb_pid"; do wait "$pid" || true; done
"$PYTHON" "$here/assess.py" "$run" results
date -u
