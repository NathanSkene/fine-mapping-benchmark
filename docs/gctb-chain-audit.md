# Repeating an arena GCTB fit

Use this diagnostic after fitting the same annotated SBayesRC or GWFM
model several times on the same files with different seeds. Keep every
run, including the primary run, in its own output prefix. Run from the
original working directory if any of the logged paths are relative.

    python scripts/arena/chain_audit.py \
        --summary discovery.ma --annot discovery.annot --ld reference \
        --run first first.log --run second second.log --run third third.log \
        --dest new-audit

The first prefix is the primary fit. Each prefix is followed by its log.
The command checks for completed cycles, the version, options, common input
paths, chain length, burn-in and distinct seeds. It requires a complete
marker set aligned to the arena inputs and effect alleles. Runs with dropped
variants need a separate missingness analysis. Do not fill absent rows with
zero. The input hashes record files at audit time. Preserve and verify launch
hashes separately to detect changes at the same path between runs.

The local chain_audit.csv holds every PIP, the range, the mean and the
number reaching 0.90. Keep it private. The diagnostic.json file counts
original, unanimous and any-run calls and calls from averaging probabilities
before thresholding. original_unstable counts primary calls with range
above 0.10. Inspect high-LD alternatives, automatic eigenvalue truncation
and convergence warnings. Low spread cannot establish convergence. The
average is exploratory unless it was registered as an arm in advance.
This diagnostic never replaces primary results and needs no truth labels.
