# PolyFun prior diagnostic

Keep a failed registered attempt unscored. Run this optional sensitivity
analysis only after the primary process has stopped. It uses existing,
trusted outputs from the same private run. It never reruns discovery,
changes a registration or reads individual outcomes. A completed control
can check whether replay preserves every prior file.

## What a zero means

PolyFun fits nonnegative coefficients for five bins. To report the
fraction of heritability in each bin, it divides each contribution by
their sum. A zero sum makes that ratio undefined. The two delete-group
estimates used for jackknife uncertainty have their own denominators.
These reporting ratios are separate from the already fitted coefficients
used to form leave-one-chromosome-out (LOCO) priors.

| Reproduced condition | Treatment in the secondary run |
| --- | --- |
| Control with nonzero denominators | Use the original calculations and compare all decompressed prior files byte for byte. |
| Zero delete-group total, positive full total | Keep the full fractions. Mark their jackknife covariance and standard errors missing. |
| Zero full total | Mark category fractions, their uncertainty and enrichment missing. Keep the original SNP fractions. |
| No positive LOCO weight, no positive assigned SNP weight, other failure or mismatched status | Fail the diagnostic. |

The existing PolyFun floor at the maximum SNP variance divided by 100
and its total-preserving rescaling still apply. With one or more
informative chromosomes this can make other chromosomes uniform. Report
both the count of chromosomes with only zero LOCO coefficients and the
number of blocks with constant weights after export. For a constant
block, normalization gives every SNP equal prior probability. Even a
successful replay can have little information for functional prioritization.

## Private invocation

Use the same pinned Python 3.12 environment, PolyFun checkout, discovery
panel and registered cell as the primary job. Verify the release ledger on
the analysis host first. Run from the directory containing `discovery/`.
Use a fresh private output directory outside the primary files and logs.
The parent directory must exist. For a grid with per-case log directories,
pass the directory named for that case in place of `logs`.

```bash
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 ARROW_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$PF_PYTHON" "$BENCH/scripts/genome/polyfun_diagnostic.py" \
  --polyfun "$POLYFUN" --primary "$run" --logs logs \
  --registration "assessor/$run/registration.json" \
  --out "$PRIVATE/$run-polyfun-diagnostic"
```

The default is a prior audit. Add `--fit` to that command for an
uncached run of the unchanged SuSiE script. Its LD mode comes from the
registration. Projected LD requires the registered projection matrix.
Only an exit of zero with `receipt.json` status `verified_fit` permits use
of `polyfun-loco-diagnostic-v1.tsv` for a separate sensitivity analysis.
A status of `verified_priors` covers only the priors. Keep failed directories
for provenance. Never link a diagnostic file into the primary run or
combine the two in a leaderboard.

The replay checks the pinned source revision and critical file hashes,
input labels, marker order and alleles, one-hot bin membership, per-bin
counts, and that the bin LD scores sum to the base LD score. It verifies
that the same denominator is zero, reconstructs prior weights from the
exported bin coefficients and checks the five-significant-digit output
with relative tolerance 0.000051. The receipt includes source and input
hashes, support counts and the original exit code. The primary registration
predates PolyFun intermediates. These checks cannot prove that a compatible
set of intermediate files came from a particular primary process. Preserve
the original private directory and its provenance. Intermediate symlinks
depend on those files remaining available.
