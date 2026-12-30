# Native genome-wide benchmark

This is an open development round. Freeze the prediction code and roster before
running it. A second score on the same 246 individuals is a sensitivity analysis.
A prospective contest requires independent custody and fresh people.

## What is being predicted?

* [MAGE release 1.0](https://doi.org/10.5281/zenodo.10535719) has 731
  lymphoblastoid expression profiles. Use the raw pseudocount matrix and
  sample metadata. Drop HG00237 and NA11919 under the March 2026 swap notice.
  Use a single prespecified, heritable molecular phenotype, ERAP2
  (ENSG00000164308.17). Transform each sample separately as log2 of one plus
  counts per million across the release's filtered genes. The filtered list
  came from the original study. Never use its QTL results, PEER factors,
  population-wide ranks or fine-mapping posterior. This test may be dominated
  by one strong cis effect. It cannot establish disease prediction performance.
* Use [Phase 3 common SNPs](https://ndownloader.figshare.com/files/17838962)
  from the [bigsnpr preparation](https://github.com/privefl/bigsnpr/blob/4bc7f817640d393c7c3997c1a675509c2ea78b6c/data-raw/1000G-phase3-common-norel.R).
  The source used a KING threshold of 0.0884 and HapMap3 or UKB marker membership.
  The people come from 1000 Genomes. The marker list, relatedness screen and
  upstream QC predate the split. There is no additional family verification.
  Require unique IDs and agreement on sex and population. The intersection
  has 724 participants, including 478 discovery, 105 within-population
  holdouts and all 141 EAS participants as transfer holdouts. Within each
  remaining population take the first fifth rounded down by SHA-256 of
  `FM5/` plus ID. All methods share this split.
* Run a discovery GWAS on GRCh37 biallelic single-base sites with unique
  positions and IDs, complete discovery calls and discovery MAF at least 5%.
  The source has 1,664,852 sites, of which 1,376,177 remain in the dense
  run. STRIDE=40 keeps every fortieth eligible site before frequency QC
  and yields 34,435 markers. It is a computational smoke test. STRIDE=1
  keeps all eligible sites. Neither setting covers all sequenced variants.
  No external disease summary statistics, local UKB individuals or 23andMe
  records enter the analysis.
* Fit sex, population and sequencing batch by discovery least squares.
  Centre indicators on discovery, set unseen population contrasts to zero,
  scale residuals with discovery SD and project the covariates out of the
  discovery genotype for the marginal test. N is the participant count.
  The GWAS uses A1 dosage and two-sided t tests. By default all methods see the same
  raw discovery LD. Covariate-adjusted GWAS and raw multi-population LD
  need not agree. Evaluate that limitation before extrapolating.
* For synthetic traits, use the same people, with fresh Gaussian environmental
  noise and unit discovery genetic SD before adjustment. The sparse and
  enriched settings have 22 causal variants. Enriched selection weights
  equal 1 plus 12 for exon overlap and 6 within 2 kb of a TSS. Diffuse has
  2,000 effects and null has none. For these simulations every simulated
  nonzero effect is counted in truth. Use multiple independent seeds, retaining
  every attempt. No causal labels are inferred from measured outcomes.

## What each method gets

The common partition has consecutive groups of at most 600 markers, split
evenly within chromosome. Boundaries can cut LD. This is a baseline partition,
and future sensitivity runs should vary it. GCTB fits once across all blocks.
All functional methods get the same transcript, exon and TSS indicators from
[UCSC hg19 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz)
and the same discovery MAF below 20% indicator. Coordinates are converted
from zero-based half-open intervals. The shuffled arm jointly permutes the
three gene indicators inside blocks after generating truth. Keep MAF intact.

* [GCTB 2.5.5](https://gctbhub.cloud.edu.au/software/gctb/) creates its own
  block LD and eigen files. The block builder is run serially because
  multiple threads can write to shared vectors in this release. Check
  each marker and allele against the BIM before eigen decomposition.
  The eigen and fitting stages can still use multiple threads. Run both `--sbayes RC` and `--gwfm RC` on
  discovery data. Use upstream defaults, including tuning, and seed 47.
  SMOKE=1 overrides the chain length to 200 with 100 burn-in. Never rank
  these short chains. Inspect parameter and SNP R-hat, fit warnings, boundary
  estimates and effective sample size before inference. Standard SBayesRC is
  a single chain here. A complete SNP table is no guarantee of convergence.
* [PolyFun](https://github.com/omerwe/polyfun/tree/8b17b4ec87fde11f8d216c049c08d1420cd25de6)
  runs upstream LD-score calculation and all three stages of its CLI, with
  1 Mb LD windows, the base LD score as regression weight input, five bins,
  seeded K-means and exact NNLS. Pass SNPVAR to susieR 0.15.57 directly.
  The paired plain arm has the same SuSiE settings with uniform prior,
  L=10 and fixed residual variance. Both use the same unrounded Z.
  The two-stage implementation uses the current R interface, avoiding the
  older finemapper.py dependency on susieR 0.11.92. Small N can make annotation
  heritability very unstable. No fallback to uniform prior on failure.
* [Functional BEATRICE](https://github.com/NathanSkene/functional-beatrice/tree/f465b558ab2fb682ac4619e555da8ddbb94675ee)
  now defaults to the fitted-prior correction. It evaluates the same
  final prior for all configurations, includes every singleton and exports
  the marginal probabilities before conditional search. This remains a
  truncated approximation. The historical replay uses the original code
  at d03b7642b44c99eee1f3f2d0eb5e7b217cfb814e. Use separate campaign bases
  and checkouts. The absolute marginal Z comparator provides a ranking only.

### Independent null checks

Freeze the phenotype seed (SEED), optimiser seed (FB_SEED, default 47),
FB_VERSION (fitted or original) and BLOCK_LD (raw or projected) for each
cell. Vary one factor at a time. Pair versions on identical scan and
annotation hashes. Preserve every unscored run. Report the number of
variants with PIP at least 0.90, total PIP, Brier score and recovery on
simulations with known signals. A null phenotype has no defined AP.
Do not count repeated optimisations of one scan as independent phenotypes.

With BLOCK_LD=projected, the two SuSiE fits and Functional BEATRICE use
correlations of discovery genotypes after removing the fitted covariate
space. No outcome or test participant enters that basis. SuSiE coefficients
are rescaled with residual genotype SD. N remains the discovery headcount.
The native GCTB BED input and PolyFun LD score stage still use raw genotypes.
Interpret this as a within-method sensitivity check. It is not a matched
LD comparison across all methods. Use raw for the common-input track.
The settings, input hashes and private assessor files must be generated
before fitting. PBS cell names include the mode, version and optimiser seed.

## Assessing the results

Read status.csv before prediction.csv. A partial panel earns no prediction
score. A diagnostic flag is grounds to withhold an inference even when the
output is complete. Use PIP for ranking, with the same seeded tie break.
Compare identical top-100 and top-1,000 ridge refits, using discovery outcomes,
residualised discovery genotypes and a fixed 0.1 penalty on the LD scale.
Report signed native effects separately. SuSiE effects are converted to
per-allele units using the discovery SD. GCTB reports A1 effects directly.
Unknown alleles, missing IDs, invalid probabilities and drift invalidate a run.
Centre held-out dosages on discovery means, imputing missing calls to those
means. No outcome-driven recalibration or threshold search.

Skill is one minus squared prediction error divided by the frozen covariate
baseline's squared error. A negative value means prediction worsened.
Report signed r, squared r, calibration slope, bias and MSE in each group.
Paired contrasts use the same 2,000 participant bootstrap draws against
plain SuSiE within policy. These intervals condition on one fitted discovery
sample. They do not account for population clusters, training uncertainty or
multiple tests. Simulations add global and positive-block macro average
precision with ties grouped by threshold, Brier score, PIP mass and the count
of false calls at PIP at least 0.9. When credible-set files (`susie.cs.tsv`,
`polyfun.cs.tsv` or `gwfm.lcs`) are present alongside simulation truth, the
assessor validates every listed variant against `scan.tsv` and records
`credible_sets.csv` (empirical coverage, false sets, causal recall, mean and
median set size, claimed coverage, purity and unconverged GWFM sets) and
includes the files in `receipts.json`. Interpret mixture membership carefully.
Never pool these endpoints into a single rank.

## Execution

Stage the following under a user-private base on a networked host. Keep data
and results outside Git. The release auditor is the lab's
gwas-summary-stats/scripts/audit_manifest.py. Copy it under the base. The
workflow verifies hashes, checks declarations against both GWAS files and
retains the reduced-sample warnings. This check cannot establish consent.

```sh
cp -R /path/to/benchmark/scripts/genome ./genome
python genome/fetch.py public
git clone https://github.com/omerwe/polyfun.git polyfun
git -C polyfun checkout 8b17b4ec87fde11f8d216c049c08d1420cd25de6
git clone https://github.com/NathanSkene/functional-beatrice.git functional-beatrice
git -C functional-beatrice checkout f465b558ab2fb682ac4619e555da8ddbb94675ee
```

Use the Linux GCTB executable whose SHA-256 is enforced in gctb.sh. Provision a
separate PolyFun Python 3.12 environment with genome/requirements.txt. In
environment.sh export absolute paths for PYTHON (with NumPy, pandas, SciPy,
CPU PyTorch, absl-py, tqdm and matplotlib), PF_PYTHON, GCTB, R_LIBS_USER
(with susieR 0.15.57), and SCRATCH (existing private directory unique to this
campaign). Validate the modules for the host. No downloads occur in PBS.
Submit only from the base. Check live PBS state and the saved identity before
any retry. Each cell requires a fresh directory. One example pair follows.

```sh
qsub -v TRAIT=ERAP2,SEED=47,CONTROL=observed,STRIDE=1,SMOKE=0 genome/cx3.pbs
qsub -v TRAIT=ERAP2,SEED=47,CONTROL=shuffled,STRIDE=1,SMOKE=0 genome/cx3.pbs
```

For example, repeat five null phenotypes at a fixed optimiser seed.

```sh
for seed in 101 102 103 104 105; do
  qsub -v TRAIT=null,SEED=$seed,CONTROL=observed,STRIDE=40,SMOKE=1,FB_SEED=47,FB_VERSION=fitted,BLOCK_LD=raw genome/cx3.pbs
done
```

Other TRAIT values are sparse, enriched, diffuse and null. Use the same seed
in each matched control pair. Keep published hashes and independently timestamp
the registration before a blinded round. The local harness uses separate file
trees within a single account. It provides reproducibility checks without
adversarial isolation. The private run directory retains inputs and logs.
The PBS archive saves counts, provenance and aggregate scores under the base.
Read the recorded exit, method logs and status before claiming success.
