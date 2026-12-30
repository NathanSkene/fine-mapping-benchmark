# Powered cross-method arena

For sensitivity to independent GCTB runs see the
[chain audit](gctb-chain-audit.md). Preserve the original predictions.

`scripts/arena` answers one question: given the same high-power scan and the same
LD, which method finds the causal variants? It also tests the metrics, because a
metric that cannot tell a causal variant from its neighbour cannot rank methods.

It complements the [native genome-wide benchmark](native-genome.md), which uses
real people but too few of them (N=478) for any fine-mapping method to have power.

## Design

- **Population.** A synthetic person copies a 1000 Genomes EUR genotype and
  switches to another random EUR person between neighbouring variants, with
  probability 1-exp(-distance/1 Mb). The population LD is then exactly the panel
  LD times exp(-distance/1 Mb). It is full rank and known without error.
- **Scan.** N=100,000. 200 blocks of 600 common variants, z ~ N(sqrt(N) R b, R).
  Each block carries 0.5/2,304 of heritability, as in a whole-genome trait.
- **Architecture.** *Sparse*: one expected causal variant per block. *Polygenic*:
  0.3 large and 6 small per block, half the variance each. Large effects are the
  target. Small ones are nearly all undetectable, so they are left out of the
  rankings, and calling one is never an error. *Empty*: no effects at all, where
  every call is false and refusing to answer is correct.
- **Annotation.** Around 5% of variants carry a mark. The generator gives
  marked variants 20 times the relative weight of unmarked variants. It
  normalises weights to a genome-wide mean of one. For each effect component,
  inclusion probability is the component's expected count per block times
  this weight divided by block width, capped at one. In *clustered*, runs
  average 10 marked variants, so tags often share the mark. In a shared
  enrichment comparison, SuSiE and FB use the same estimated enrichment
  ratio but convert it to marker priors on different scales.
- **LD given to the methods.** Exact, or the sample LD of 4,000 or 500 synthetic
  people from the same population. All methods read the same matrices.
- **Messy meta-analysis (`meta`).** Two cohorts of N/2, with 25% of variants
  missing from one of them. Methods get the exact LD and the total N.
- **Shift.** The same causal alleles in a synthetic East Asian population.

## Arms

| Role | Arm | What it is |
|---|---|---|
| plain | marginal | absolute z, a ranking with no posterior |
| plain | susie, susieinf | susieR and the SuSiE-inf author source, L=10 |
| plain | sbayesr | GCTB without the annotation |
| plain | fb | the diffuse sampler in the Functional BEATRICE repository, own scale estimate, annotation not read. It is a spike-and-slab Gibbs sampler, not the published neural model |
| learned | susie_learned, fb_shared | the same relative enrichment from plain block-local SuSiE on other chromosomes |
| learned | fb_learned | historical self-weighted FB, subject to feedback through other folds |
| learned | sbayesrc, gwfm | GCTB, learning the annotation jointly |
| bound | susie_true, susie_wrong | SuSiE given the true prior weights, or those weights shuffled |
| bound | fb_given, fb_true | Functional BEATRICE given the simulated causal fraction and variance, then the true weights as well |

For a matched annotation comparison, fit `susie,susie_learned,fb,fb_shared`
in that order. Both learned arms read the same plain SuSiE fit. Within each
training chromosome set the numerator in each mark class is the sum of
PIPs at least 0.1, plus half a hit. Divide by the class size and take
the marked to unmarked ratio. Both classes must occur outside every
target chromosome. The held-out weights are one and that ratio.
SuSiE normalises within each block. FB requires a checkout supporting
`scripts.diffuse --fold-odds` and centres over the target chromosome.
FB still estimates its variance and fraction on the remaining chromosomes.
Compare each learned arm with its own plain version. Include the SuSiE
parent in both standalone costs and report the additional time separately.
Review parent convergence even if both learners run successfully.

The historical `fb_learned` arm is retained for sensitivity runs only.
Its training PIPs can depend on target scores through estimation of the
other chromosomes' scale. A second path is the global intercept fitted to
all cross-fitted odds. Excluding the target rows from the final enrichment
ratio cannot undo either dependency. This is why the shared arm uses
block-local SuSiE as its parent and separate intercepts.

Compare plain with plain and learned with learned. Bound arms use simulation
settings and are never competitors. `scan.csv` is all that the other arms are
given. The gap between `susie` and `susie_true` shows roughly what the annotation
is worth to SuSiE. If it is small, the test cannot show a functional benefit. It is
not a strict ceiling: SuSiE rescales its prior within each block and always expects
the same number of effects.

A method without an answer scores as an abstention and keeps its row. Dropping it
would average only the scans it found easy. `refused` means that the method declined.
`failed` means that it crashed, which is ours to fix before anyone reads the table.
Scoring stops if an arm was not run on every seed of a condition.

The pooled table reports `answered`, `refused` and `failed` against all
registered `seeds`. Availability is `answered / seeds`. For a missing
answer the deployed predictor has zero weights. A submitted all-zero
posterior is still an answer and retains its scores.

- **Observed calls** (`true_90`, `false_90`, `false_tag_90`) count what
  was actually called against the simulation truth. Unanswered attempts
  contribute zero calls. Totals cover every registered seed.
- **Predicted errors** (`expected_false_90`) come from a method's reported
  posterior probabilities. This field stays blank for a missing answer
  and for any pool with an unanswered attempt. Do not compare a partial
  prediction with the observed total across all seeds.

A missing answer on even one seed leaves that method's pooled ranking
and posterior diagnostics undefined for the condition. Paired gains and
their intervals require answers on every seed from both methods. An
incomplete reference leaves other methods' own scores intact. Always
show availability and failures alongside performance.

## Receipts and registration

Before drawing targets, save a private CSV with exactly three columns,
`cell,ld,method`. Give each planned attempt its own row. Include the
reference arm (`susie`) for every combination of cell and LD. For example,
the development-only grid below pairs two arms on one seed.

```csv
cell,ld,method
sparse-1,exact,susie
sparse-1,exact,marginal
```

Use `python run.py score ROOT --expected-grid GRID.csv` after all fits
finish. This detects an entirely missing seed, condition or method as well
as unexpected attempts. Without a grid, the scorer can only compare arm
coverage across observed seeds of the same architecture and LD condition.
A missing or invalid receipt blocks publication of all three tables. Files
from an earlier successful run can still be present. Always check the exit
status and use a separate directory per round.

Keep the original panel `sites.csv` in ROOT. The scorer checks the scan
against its marker order, blocks and coordinates. A block must stay within one chromosome.
Use a common reference sample size and at least four chromosomes for
FB scale fitting. Each new `arena-fit/v3`
receipt identifies the cell, condition and method and records the scan
and LD file checksums. Successful answers carry ordered `snp,pip,beta` columns and a
result checksum. For a learned prior, run the corresponding plain method
first. If its result changes, regenerate the dependent fit. These checks
detect accidental changes. They cannot establish that an adapter labelled
its predictions correctly or that LD and truth were frozen independently.

For diagnostic replay of v2 or older `pip,beta` files, explicitly pass
`--allow-legacy` and retain the warning. Pre-v2 files lack verifiable scan
and result identity. The flag keeps checks on labels and checksums for
v2 receipts. Neither old format binds the LD matrix. New learned arms
require a v3 plain answer and consume the exact probabilities verified
against that receipt.

## Outputs

`pooled.csv` averages seeds. `leaderboard.csv` has one row per scan and arm.

- `ap`: average precision for large effects. This is the primary metric, and
  `ap_gain` is the paired difference from SuSiE with a 95% interval. The interval
  resamples LD blocks once for all seeds, because seeds share blocks.
- `region_ap` (v2) measures localisation of LD blocks containing at least
  one large effect. Rank each block by the highest PIP among markers that
  are eligible for variant AP. Omit small effects from this maximum.
  A block with small effects and null markers stays a negative example,
  ranked on its null markers. A block consisting entirely of small effects
  has no eligible marker and drops out of this ranking. A draw without any
  positive blocks has undefined AP. Only the assessor uses these labels.
- `region_ap_v1` retains the old maximum across every marker, including
  small effects. A method can correctly call a small effect in a negative
  block, so this definition can penalise the oracle. Use it to reproduce
  historical diagnostics. Both versions appear in the planted comparisons.
- `beats_tag`: how often a strong causal variant (N b^2 >= 30) has a higher PIP
  than its best tag. `beats_tag_0.95` is the same for tags with r2 0.95 to 0.99.
  A half is a coin toss. With one signal in a block, marginal z does about as well as any
  method without annotations, so this shows what annotations add and little else.
- `true_90`, `false_90`, `expected_false_90`: calls at PIP >= 0.9 against the
  errors the method itself predicts.
- `recall_claimed10`, `fdp_claimed10`: what a list with a claimed 10% FDR finds,
  and the false share it delivers. Read them together. Overconfidence raises the
  first.
- `log_loss` moves with background PIP and with exact zeros, which SuSiE reports
  by design. It audits certainty. Do not rank methods on it.

### Replaying an older arena

In historical tables without `region_ap_v1`, the `region_ap` column
meant v1. The scorer refuses to overwrite those tables or partial sets of
tables. Pass a fresh output directory to write the leaderboard, audit and
pooled scores side by side with the originals. For example, to diagnose
old positional results with the registered grid, use

```sh
python run.py score ROOT --expected-grid GRID.csv --allow-legacy --score-dir REPLAY
```

This is a retrospective check. Use a fresh round and prespecify which
version to report before ranking any new results. Swapping a causal
variant and a tag in the same block need not change a region maximum.
A regional ranking cannot establish variant-level localisation.

## Checking the metrics

`score` builds four decoys whose place is known in advance.

- **oracle**: the causal variants and their true effects.
- **swap**: each correct call moves to its best non-causal tag. This finds the
  right locus and always names the wrong variant. `swap_quarter` moves a quarter.
- **shuffle**: the same PIPs in random positions within the block.
- **overconfident**: the same ranking with inflated PIPs.

`audit.csv` states for each metric whether it orders these correctly (`pass`),
cannot see the difference (`blind`), lacks power (`unresolved`) or prefers the
worse arm (`WRONG`). Use a metric for a claim only where it passes.
`people_needed` is the size of a held-out cohort that would separate the two
arms with 80% power, for a trait with heritability 0.5. `people_to_separate` in
`leaderboard.csv` is the same for each method against SuSiE, using native effects.
Check it before planning a prediction contest.

## Prediction policies

Expected R2 is computed from the known LD, so there is no test-set noise.

- **native**: the method's own posterior mean effects.
- **budget**: the top 200 variants with joint ridge weights. Equal PIPs go to the
  larger effect.
- **lead**: one variant per block. There is no room to add tags.

A refusal or failed attempt supplies zero weights for all three policies.
Earlier scoring broke its all-zero ties and fit predictors on random markers.
Treat those historical budget and lead values as invalid. On a scan with
genetic signal, an empty predictor has zero R². On a scan or bootstrap
draw with zero genetic variance, R² is undefined for every arm. Recall is
also undefined whenever the draw contains no large effects.

## Running it

```sh
cd scripts/arena
export RSCRIPT=Rscript GCTB=/path/gctb FM_SPARSE=/path/functional-beatrice FM_INF=/path/fine-mapping-inf
python run.py panel ROOT --bfile 1000G_phase3_common_norel --samples 1000G_phase3_common_norel.fam2
python run.py simulate ROOT --seed 301 --architecture sparse
python run.py fit ROOT --cell sparse-301 --ld exact --methods marginal,susie,susie_learned
python run.py score ROOT --threads 4
python test.py
```

ROOT holds participant-derived LD and results. Keep it outside Git.

Seeds 1 to 9 and 101 to 103 are for development: the generator and the scoring were
revised after some of their results had been seen. Seeds 201 to 203 are the first
assessment, frozen on issue #11 before they were drawn. Use new seeds for the next.
All seeds share the same 200 LD blocks. A method developed on this generator needs a
different generator for its assessment. For a contest between groups, hold the truth
with someone outside them, as in the [prospective rounds](prospective-rounds.md).

## What it cannot show

- It is a simulation with Gaussian effects, common variants and equal block sizes.
- The panel is thin, with a median of 586 variants per Mb. Imputed or sequenced data
  has several times more, so real causal variants have more and closer tags. Every
  causal variant is typed.
- Global methods see 200 blocks, not the genome, so they learn their
  hyperparameters from less data than in practice. Functional BEATRICE needs its
  scale estimate to pass 3 standard errors with each chromosome left out, and refuses
  the whole scan if one does not. That happens here more than in genome-wide scans.
- Intervals resample blocks around finished fits. They leave out uncertainty in
  hyperparameters shared across blocks, so they are too narrow for global methods.
- GCTB keeps 99.5% of the LD variance, its default. That costs it some power to
  separate variants with r2 above 0.95.
- Methods run at their defaults. None uses an LD-mismatch correction.
- The reference panels come from the right population. Real mismatch in ancestry,
  imputation or per-variant sample size will be worse.
- It does not rank methods on real traits. That needs replication in held-out
  people from the same cohort.

### Known coverage in meta-analysis

Keep the original `meta` condition as a stress test with hidden coverage.
In a fresh round add the paired `covered` condition. From the same
simulation folder, run these steps once per cell before parallel fitting.

    python scripts/arena/run.py cover "$ROOT" --cell sparse-1
    python scripts/arena/run.py fit "$ROOT" --cell sparse-1 --ld covered --methods marginal,fb,susie
    python scripts/arena/run.py fit "$ROOT" --cell sparse-1 --ld meta --methods marginal,fb,susie

Use absolute paths. The two runs share the observed scores. Only the
covered run receives the membership counts. The transform uses the
shared LD and cohort design without reading effect sizes or causal labels.
Each independent cohort contributes either its full size or zero per
marker. Overlapping cohorts, varying effects across populations and
unknown or rank-deficient LD require a different analysis. Do not infer
sample overlap from sample sizes alone.

Let D contain the square roots of observed sample sizes on its diagonal.
The rows of W contain square roots of each marker's cohort shares. Scores
have design A = D R and noise covariance C = R elementwise multiplied by
W Wᵀ. The signal still includes effects of unobserved causal markers in
the contributing cohorts. Correcting just the noise covariance is insufficient.

    H = Aᵀ solve(C, A)
    h = Aᵀ solve(C, z)
    S = diag(sqrt(diag(H)))

The covered directory retains observed.csv with per-marker n and cohort
counts. The adapters receive the same scan.csv with normalized score
S⁻¹ h, information diagonal, observed_n and a reference n, together with
ld-covered.npy containing S⁻¹ H S⁻¹. FB uses the information diagonal
directly (requires score-information support). All scalar-size methods
fit on the equivalent reference scale. Their posterior mean effects are
multiplied by sqrt(n / information) to return to the original standardized
units. This changes the interpretation of those methods' effect priors.
Their internal approximations, including RSS adjustments and GCTB eigen
truncation, still apply. Compare within-method changes alongside coverage.

The optional `fb_external` sensitivity uses the earlier dense-panel
fraction 0.001 and per-marker variance budget 0.30 / 1376177, including on
empty scans. It cannot demonstrate that the architecture was identified.
Keep refusals separate. Use the decoy audit by cell **and** LD condition
before interpreting any rankings. Exact counts on known truth serve as
diagnostics independently of ranking.

### Runtime options

The assessor projects the fixed truth through each of the two LD matrices
once per assessment. It reuses those two vectors for all prediction policies,
methods and planted decoys. The projections stay in the assessor process.
No fit can read them through the method interface.

The default GWFM pair exporter uses NumPy. The optional Blood program reads
the same C-order little-endian float64 .npy file through a read-only mapping.
The Python caller supplies the byte offset, block width and ordered marker
names on standard input. The binary streams each block to standard output,
visiting only entries above the diagonal and retaining strict squared LD
above 0.5. It emits the same reversed marker order, signed correlations
and six-place ties-to-even rounding. Test with Blood 0.0.26 as follows.

```sh
(cd scripts/arena/blood && blood check && blood lint && blood test && blood build --opt 3)
python scripts/arena/test.py
export FM_LDTAGS="$PWD/scripts/arena/blood/ldtags"
python scripts/arena/test.py
```

Set the variable before building a new eigen directory. Existing eigen
directories are reused after verification against the arena.json receipt.
Setting the variable requests the native binary explicitly. A missing
executable, invalid input or failed export stops the fit. Leave the variable
unset to use the original exporter. Keep marker names
nonempty, without line breaks. The request including names must fit in
256 MiB. Record the compiler version, flags and binary hash for a run.
Only use trusted executables. The optional path changes preparation time
and leaves the sampler and its iteration count unchanged.

SuSiE uses a fixed pool of forked R workers across the LD blocks in a scan.
The worker count still follows the requested thread limit. Reusing processes
reduces startup cost but can retain more memory between blocks. Check PIPs,
effects, row order and convergence per block against the original schedule.

See [GCTB panel integrity and worker limits](arena-panels.md) for the
cache format, migration and additional tests.
