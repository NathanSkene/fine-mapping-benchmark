#!/usr/bin/env bash
set -euo pipefail
echo "649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346  $GCTB" | sha256sum -c -
threads=${THREADS:-4}
if [[ $1 == ld ]]; then
    "$GCTB" --bfile discovery/all --make-block-ldm --block-info discovery/blocks \
      --thread "$threads" --out discovery/ld
    test -s discovery/ld/snp.info
    "$GCTB" --ldm discovery/ld --make-ldm-eigen --thread "$threads" --out discovery/ld
    while read -r number rest; do
        [[ $number == Block ]] || test -s "discovery/ld/block$number.eigen.bin"
    done < discovery/blocks
    exit 0
fi
run=$1
case "$2" in
    sbayesrc) mode=--sbayes ;;
    gwfm) mode=--gwfm ;;
    *) exit 2 ;;
esac
params=()
if [[ ${SMOKE:-0} == 1 ]]; then params=(--chain-length 200 --burn-in 100); fi
"$GCTB" "$mode" RC --ldm-eigen discovery/ld --gwas-summary "$run/scan.ma" \
  --annot "$run/annot" --seed 47 --thread "$threads" "${params[@]}" --out "$run/$2"
test -s "$run/$2.snpRes"
