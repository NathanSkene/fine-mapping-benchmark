# Fine-mapping benchmark

Use an issue, milestone and issue branch. Run the package check and
`Rscript --vanilla scripts/rounds/test.R` before merging. Document changes to
the benchmark in docs/prospective-rounds.md. Keep all panels, incoming predictions,
individual records and output tables outside Git. Preserve the full registration
grid and failed attempts. Never use assessor objects or outcomes for method selection.
Scientific changes require a new round and fresh targets.

For arena region AP, check the large-effect target, mixed blocks, entirely
small-effect blocks and ties. Keep region_ap_v1 for historical comparisons.
Use a fresh --score-dir when replaying old results.

For GCTB run audits use the independent-seed tests in scripts/arena/test.py.
Check marker coverage, allele alignment, common inputs and settings. Keep
the primary prediction separate from exploratory averages.

For arena availability, test partial, failed and refused answers and an
incomplete reference. Keep call and deployment totals over all attempts.
Never impute rankings, calibration or log loss for absent predictions.

For scripts/genome run python scripts/genome/test.py and syntax-check the
shell and PBS files. Use fresh private run directories, verify the input
release ledger on the analysis host and keep every failed arm visible.
Never run a participant benchmark on public CI. Capture software hashes,
sample counts, marker coverage, holdout policy and convergence diagnostics.
For changes to BED decoding check all byte codes, missing calls, padding,
reordered samples, marker subsets and rejected or truncated inputs. Compare
complete scans, weights and predictions to the dense path.
For legacy pooled SBayesRC changes keep the null pilot check, the original
signal and sparsity assertions and the distinction from native GCTB.

For native runs keep the registered FB commit, optimiser seed and block LD mode
with each result. Use one thread in the stock GCTB 2.5.5 block builder. Check
serial marker and allele order before running the eigen and inference stages.
For paired dense studies pin the reference and sparse posterior revisions.
Preserve the original registration, record the discovery provenance of
relative odds and verify the candidate receipt before scoring. Check both
fixed-budget hits and false/true calls, retaining zero-call arms.

For scripts/arena run python scripts/arena/test.py. Every method reads the same
scan and LD files. Arms that receive simulation settings are bounds, not
competitors. Report a metric only where the decoy audit passes. Tune on seeds 1-9
and leave assessment seeds for one run with every arm kept.
Freeze the arena method grid before drawing targets. Use score --expected-grid
for the full comparison. Keep sites.csv, scan and receipt hashes, marker order
and the parent fit for learned arms. Refused and failed attempts cannot nominate
variants for any prediction policy. Keep legacy replay separate from new fits.

For shared-odds runs verify parent receipts, equality of enrichment ratios,
chromosome exclusion and fold centring. Report parent compute cost.
For cohort coverage verify the raw score identity across conditions, the
direct Gaussian likelihood, marker order and returned coefficient scale.
Keep the mask hidden in meta and shared in covered. Validate each LD
condition against its own decoys. Never infer overlap from sample totals.

For LD runtime changes, run the arena tests with and without FM_LDTAGS.
Build and test the optional Blood exporter as described in docs/arena.md.
Compare the ordered tag bytes, bootstrap draws and all decoys. Keep the
truth projections private to a single assessor invocation.

For GCTB panel changes, also run scripts/arena/test_eigen.py with both
exporters. Verify cache identity and serial versus parallel file equality.

Run scripts/local-ci.sh with PYTHON pointing at the benchmark interpreter
and R_LIBS set to the project library. Keep both Actions workflows manual.
Check undefined PolyFun summaries separately from failed coefficient fits.
Never replace a registered failure with a diagnostic replay.
For SuSiE inputs run scripts/genome/test_susie_cache.py. The local CI
runner includes this test. Require exact TSV parity and rejection of
changed panels, LD modes and damaged matrices, including late failures.
