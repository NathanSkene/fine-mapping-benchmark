# Prospective assessment of fine-mapping methods

For sensitivity to independent GCTB runs see the
[chain audit](gctb-chain-audit.md). Preserve the original predictions.

## The questions

1. Which variants should we follow up at a particular locus? Give each regional
   method only that block. Report per-locus exact average precision (AP), top-one
   hits, availability and false calls, including null loci. Use the discovery
   flag for a separate selected-loci analysis. Show local and global methods
   side by side on identical loci, labelling the extra information.
2. Where should a genome-wide follow-up budget go? Fit all blocks of **one
   shared phenotype**, including subthreshold and null blocks. Compare global AP
   and recovery for a fixed total budget of one variant per block on average.
   Report Brier score, log loss (floor 1e-15), reliability bins and the false
   discovery proportion and recall at PIP >= 0.9. Sum counts before taking a
   pooled ratio. No calls means undefined precision. A null trait can still
   produce false calls.
3. Do annotations help? Compare each functional fit with its own within-block
   row shuffle (all columns together), and with the plain version where
   supported. The simple cross-fit control learns the first mark on other
   chromosomes and plugs it into SuSiE. This control knows the candidate mark.
   Test irrelevant, informative, effect-size-only and alternating enrichment,
   diffuse background, finite reference LD and masked causal variants. The truth
   event is sparse membership. A diffuse effect contributes to prediction but
   does not earn a sparse hit. Check each method's PIP definition before
   interpreting calibration. The SBayesRC reproduction counts every nonzero
   component. Keep that distinction visible for diffuse traits.
4. Does the signed signal transfer? Evaluate frozen scores separately in
   matched and shifted groups. A proxy in LD can predict well while missing the
   cause. Conversely, recovering a causal variant does not guarantee the right
   effect size. There is no composite rank.

## Development run

Run from this fork's root with the package's pinned susieR, digest and R >= 4.1.
If using renv, first export the project library so the vanilla R process
can find it with `export R_LIBS="$(Rscript -e 'cat(.libPaths()[1])')"`.
Use a new directory for every round. The seed is public for this rehearsal.

```sh
runner=scripts/rounds/run.R
root=results/rehearsal
Rscript --vanilla "$runner" generate "$root" 120936 6
Rscript --vanilla "$runner" predict "$root"
Rscript --vanilla "$runner" freeze "$root"
Rscript --vanilla "$runner" assess "$root" "$(cat "$root/commitment")" "$(cat "$root/receipts")" results/rehearsal-scores
```

The standard grid uses 22 simulated blocks, 32 variants per block before
masking, 1,500 discovery and 400 people per target. Six independent traits per
mechanism are useful for checking plumbing. Increase the number using a
precision calculation on independent development panels before inference.
Synthetic LD comes from two correlated Bernoulli haplotypes per person. The
shift changes frequencies and correlation strength. No synthetic group is
a human ancestry. All groups use the discovery mean and SD.

For the small extended adapter run use `generate "$root" 841022 1 extended`
with a fresh root. This uses eight blocks of 64, 1,500 discovery and 600 per
target in three mechanisms. Install Ckmeans.1d.dp and point FM_R at the R/
directory of [Lucas's benchmark revision](https://github.com/lucassiu14/fine-mapping-benchmark/tree/71b3f493435632c76ca3e2b2f21c5a654c93418c).
The two file hashes are checked. Point FM_FB at a clean checkout of
[Functional BEATRICE](https://github.com/lucassiu14/functional-beatrice/tree/d03b7642b44c99eee1f3f2d0eb5e7b217cfb814e)
and FM_PYTHON at its Python interpreter. The joint runner uses upstream CLI
defaults with a fixed seed on CPU. SBayesRC and PolyFun are **R reproductions**.
Neither qualifies as a verified run of the authors' software. The latter
treats each block as a chromosome, so this adapter rejects repeated chromosomes.
A failed joint model loses its submission. A local PolyFun failure after prior estimation loses only that block for regional scoring. Inspect
stderr and the runtime files for cause and elapsed seconds.

For a real-LD rehearsal, supply GRCh37 1000 Genomes Phase 3 v5b VCFs as
1.vcf.gz through 22.vcf.gz and the matching integrated_call_samples_v3.20130502.ALL.panel
as samples.tsv. For each chromosome extract bases 30000001–30200000 inclusive
from the [IGSR release](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/)
with tabix -h, then bcftools view -m2 -M2 -v snps -q .05:minor -Oz.
In a fresh R session run the following and continue at predict.

```r
source("scripts/rounds/reference.R")
set.seed(77209)
panel <- reference_panel("path/to/windows")
release("results/reference", list(panel), extended)
```

This draws 64 common SNPs per chromosome, fits synthetic effects and annotations,
and holds out 150 EUR and 150 EAS panel participants from the 350 EUR discovery
participants. These are panel labels. This checks real genotype correlations in
22 windows, without establishing kinship independence or real disease transfer.

## Running a blind round

Use independent designers, data custodians and assessors. Register hashed method
versions, compute and tuning limits, allowed inputs, failures, targets, primary
comparisons and a deadline before opening any holdout. Separate published
defaults, equal-budget tuning and author-submitted pipelines. Give teams the
same development resource. Require author validation on a common fixture before
calling a comparator native. No test feedback, tuning on target phenotypes or
moving a failed endpoint. Repeat on fresh populations, regions and traits next
round. Publish the full change log, including regressions.

Register entries with register() before release(). Retain the returned
commitment independently. Run predictors in separate workspaces with only
their assigned public view mounted, no assessor files, no other submissions
and no network. For locus-only participants supply one block at a time through
a trusted runner. The local harness enforces argument shape, not OS isolation.
Use opaque team codes. Files in public/ contain a list of blocks with chr, id,
n, signed marginal t in z, aligned correlation LD, n_ld, in_sample and optional A.
IDs are chromosome:position:reference:effect. Simulated positions are indices.
The full input fingerprint is sha(B) from panel.R.

External participants return CSV only at inbox/ENTRY/TASK.VIEW.csv with header
id,pip,beta,input. Include a row per ID, finite probabilities in [0,1],
optional signed standardized posterior mean effects (all NA if absent) and
the assigned input fingerprint on every row. Reordering is allowed. A duplicate,
unknown ID, mixed missing beta or bad fingerprint invalidates the submission.
Missing or incomplete blocks get zero operational hits. Probability scores and
prediction require complete panels, with macro AP conditional on usable loci.
Freeze the submission directory read-only at deadline, record the receipts hash
externally, then pass the two independently recorded hashes to assess.
Archive the scorer commit, environments, logs and results. Hashes detect drift.
They cannot establish independent custody, absence of prior exposure or equal
compute. Local rehearsals are open development runs.

## Assessment tables and independent target cohorts

Read overall.csv first including status. regions.csv retains each expected
block. calibration.csv contains counts, summed probability and true count.
prs.csv contains complete fits only. Native uses signed effects. Equal-budget
and high-confidence policies apply an identical block ridge refit to selected
variants with a fixed penalty 0.1 on the LD scale. Ridge-all is a common baseline.
A fixed random tie break applies to PRS. Budget recall integrates over ties.
Skill is one minus the ratio of residual sums of squares to the frozen baseline.
Negative is worse. Also report signed correlation, squared correlation, bias,
MSE and calibration slope. A constant score has undefined correlation.

contrasts.csv gives paired differences (first minus second) with descriptive
95% bootstrap intervals over independent panels for each mechanism. At least
five observed pairs are required for an interval. Always show paired and
registered counts. The comparisons are exploratory, without multiplicity
adjustment. Reused people or LD panels require clustered inference at the
independent cohort or family level.

For measured quantitative outcomes source score.R then transfer.R inside the
approved environment. transfer() accepts discovery and tuning lists of id and
family, named target lists with the same fields plus named residual y and X
(block matrices on the discovery scale, rows named by participant and columns by
allele ID), and a variant-by-method signed weights matrix. Instead of X, supply
blocks with file and sha256 columns to stream RDS matrices. Check scale, alignment,
frozen discovery-only baseline and common pseudonyms before recording the
approval fields in transfer.R. Use an empty character vector for each tuning
field if unused. Review exact GWAS releases, restricted components, sample
overlap, phenotype definitions, chromosome coverage and input hashes in an
audited release ledger. The declarations record human checks. They cannot
establish consent or detect aliases. Never upload target data to a public
runner. Real outcomes have no inferred causal labels. A case-control challenge
needs separately specified ascertainment and scoring.

## Why maintain separate tracks?

The [iteration log](autoresearch/iteration-004.md) records a focal method
configuration selected from 962 trials. It also documents the cost of invoking
a joint estimator at individual loci. Later [comparator repairs](https://github.com/lucassiu14/fine-mapping-benchmark/pull/56)
and [per-region exact AP](https://github.com/lucassiu14/fine-mapping-benchmark/blob/71b3f493435632c76ca3e2b2f21c5a654c93418c/R/evaluate_per_region.R)
are valuable improvements. They leave the independent evaluation question open.
See [Wu et al.](https://www.nature.com/articles/s41588-026-02549-3) for
genome-wide analysis and cross-ancestry prediction, [Cui et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11056999/)
for diffuse-effect stress tests, and [CASP](https://predictioncenter.org/)
for the independent assessment model.

When testing learned annotations, preregister the source of the training
probabilities and the intercept scope. For matched enrichment compare
`susie_learned` and `fb_shared` with their plain arms using the
[shared-odds procedure](arena.md). Include parent inference in each
standalone learner cost. Keep the earlier `fb_learned` sensitivity
separate from strictly held-out comparisons.

## Native genome-wide runs

The [native panel workflow](native-genome.md) fits GCTB, PolyFun with SuSiE,
plain SuSiE and joint Functional BEATRICE. It adds real measured expression,
an independent population holdout and paired annotation controls. Report the
small local data runs as open development experiments.

The genome workflow decodes PLINK calls in tiles. Simulation reads only
the causal columns for the genetic component of the phenotype, then uses
all eligible columns for discovery regression. Prediction selects the union
of the registered ridge budgets before decoding discovery genotypes. All
native effect predictions still use every marker. Require the same marker
order, alleles, held-out assignments and predictions across implementations.

## Legacy R sampler correction in round 5

The previous pooled SBayesRC approximation used region-specific annotation
refits to generate its pilot labels. This let the single-region instability
propagate into the shared regression. The new pilot keeps the initial sparse
prior fixed and learns annotations once across regions. The standalone
single-region warning remains. Use the old revision to reproduce earlier
results. Keep the two versions separate and use GCTB in the native track.
See tests/testthat/test-sbayesrc-pilot.R for the independent null check.

### Native genome-wide rounds

[Native execution](native-genome.md) registers phenotype and optimiser seeds
separately. Preserve historical and corrected FB as separate method versions.
Report matched raw LD and the projected LD sensitivity separately. Reruns on
already inspected targets are diagnostic. Reserve new outcomes for ranking.

### Paired analysis of a sparse genome-wide posterior

The existing native run stays intact. The optional second pass adds six
arms from Functional BEATRICE revision
`fdf7d26660926860222e317630cb52888faf10bf`. Use an independent registration
of the cells, frozen software hashes and input fingerprints before viewing
outcomes. The new code only reads candidate fits from the specified,
receipt-checked directory. Preserve any failures in both passes.

From the original working directory, with the reference run complete,
set FM_SPARSE to a clean checkout of that revision, use the same Python
environment with PYTHONDONTWRITEBYTECODE=1 and supply a TSV with columns
`variant_names` and `odds` in exact scan order. These are positive discovery
prior odds from the neural fit. Use the exported odds before model search,
never marginal PIPs. Concatenate the per-block prior_odds.tsv files in
manifest order, retaining one header. Record provenance separately.
Only the assessor may open the synthetic truth or held-out outcomes.

    python /path/to/scripts/genome/sparse_genome.py enriched-511 odds.tsv candidate
    python /path/to/scripts/genome/assess.py enriched-511 paired-results candidate

The neural arm retains fitted relative odds and rescales their shared
baseline. The neural shape can still reuse discovery evidence. The mixture
arm averages one-feature annotation profiles. The flat arm ignores the
annotations. All arms enumerate zero, one and two effects and use the other
chromosomes to estimate a prior over odds. The raw sensitivity reproduces
unprojected discovery LD with N-2 residual degrees of freedom. The projected
arm uses the scan covariates in both LD and degrees of freedom. It needs
discovery/q.tsv from the registered preparation. This is a sparse prior
experiment and cannot validate unrestricted multi-effect loci.

Mapping tables include actual and posterior-expected false counts at 0.90
and 0.95, true calls, false discovery proportion, recall and true variants
among the top 100 and 1,000. A scan with no calls has undefined FDP. A null
scan has undefined recall. Report calls per scan on nulls. Compare AP, Brier,
posterior mass, attribution of true and false calls and threshold-free
prediction at matching budgets. Do not treat a low call count as evidence
of calibration. Summarise seeds first, keeping alternative methods, LD
modes, marker density and simulation scenarios distinct.

### Arena registrations

Report the fraction of registered attempts answered in each condition.
Pool realised calls and deployment predictions over every attempt.
Require complete answers for pooled ranking and posterior diagnostics,
and complete answers from both methods for paired gains.

Freeze a unique row for every planned cell, LD condition and method before
simulation. Pass this CSV to the [arena scorer](arena.md#receipts-and-registration)
with `--expected-grid`. Retain refusals and failed fits. Keep them out of
variant selection for prediction. Use new targets for assessment after a
scoring change and label historical replays as diagnostics.

Regional AP v2 targets blocks with a large effect. Freeze this endpoint
separately from variant AP. Both exclude small-effect markers from the
ranking. Keep v1 for historical comparisons and retain the decoy results
for both versions. See [arena score replay](arena.md#replaying-an-older-arena).

### Cohort coverage

A paired meta-analysis round must fix marker coverage and the membership
information released to every method before drawing new assessment seeds.
Keep hidden and known-coverage scores separate, preserve refusals and
record exact calls on nulls. See [the arena design](arena.md#known-coverage-in-meta-analysis).

See [arena runtime options](arena.md#runtime-options) for local assessment
projections and optional Blood LD pair export. Retain reference comparisons
and record backend selection with the software versions for each round.

Check [GCTB panel integrity and worker limits](arena-panels.md) before reusing LD.

## Missing PolyFun summaries

Preserve the original exit status and declare the method unscored if it
fails. The [secondary diagnostic](polyfun-diagnostic.md) checks whether
valid chromosome-held-out coefficients were present when reporting failed.
A zero heritability denominator makes the corresponding ratio undefined.
Report that diagnostic separately, including the number of blocks with
constant prior weights. Such blocks cannot establish a benefit from
functional weighting within the locus.

## Local verification

Run `scripts/local-ci.sh` in the project environment. Set `PYTHON` to the
interpreter and `R_LIBS` to the R package library if necessary. This runs the
genome and arena tests, shell syntax checks, prospective round checks and
an R package build and check. The script prints the log directory. Both
hosted workflows require manual dispatch. Use only synthetic fixtures in CI.

## Repeated discovery panels

The [optional SuSiE LD cache](susie-cache.md) reuses raw LD across repeated
scans of the same discovery panel. Bind its manifest digest to the trusted
run record before fitting any arms. Use the same LD mode for every matched
comparison. Keep preparation time and storage in the resource accounting.
A cache mismatch is a failed attempt. Never change inputs to obtain a match.

## Credible-set coverage

`scripts/genome/susie.R` exports 95% credible sets to `<method>.cs.tsv`
(`block`, `cs_id`, `size`, `coverage`, `min_abs_corr`, `median_abs_corr`,
`snps`) atomically alongside `<method>.tsv`, writing a header-only file when
no credible sets pass purity and coverage. When truth labels and exported
credible sets (`<method>.cs.tsv` or GCTB `gwfm.lcs`) are present,
`scripts/genome/assess.py` validates membership and bounds and writes
`credible_sets.csv` comparing total sets, empirical coverage, false sets,
causal recall, size, purity and unconverged GWFM sets. Compare credible-set
coverage alongside PIP calibration and null false-set counts.
