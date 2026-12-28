# Powered cross-method arena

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
  rankings, and calling one is never an error.
- **Annotation.** One mark on 5% of variants gives 20 times the prior odds, a
  strong and clean signal. In *clustered* the marks come in runs averaging 10
  variants, so tags often share the mark, as in real annotations.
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
| plain | fb | diffuse Functional BEATRICE, own scale estimate, annotation not read |
| learned | susie_learned, fb_learned | the same, with enrichment estimated from the plain fit on other chromosomes |
| learned | sbayesrc, gwfm | GCTB, learning the annotation jointly |
| bound | susie_true, susie_wrong | SuSiE given the true prior weights, or those weights shuffled |
| bound | fb_given, fb_true | Functional BEATRICE given the simulated causal fraction and variance, then the true weights as well |

Compare plain with plain and learned with learned. Bound arms use simulation
settings and are never competitors. The gap between `susie` and `susie_true` is
the most that SuSiE could gain from this annotation. If it is small, the test
cannot show a functional benefit.

A method that fails scores as an abstention and keeps its row, with the reason.
Dropping it would average only the scans it found easy.

## Outputs

`pooled.csv` averages seeds. `leaderboard.csv` has one row per scan and arm.

- `ap`: average precision for large effects. This is the primary metric, and
  `ap_gain` is the paired difference from SuSiE with a 95% interval. The interval
  resamples LD blocks once for all seeds, because seeds share blocks.
- `beats_tag`: how often a strong causal variant (N b^2 >= 30) has a higher PIP
  than its best tag. `beats_tag_0.95` is the same for tags with r2 0.95 to 0.99.
  A half is a coin toss.
- `true_90`, `false_90`, `expected_false_90`: calls at PIP >= 0.9 against the
  errors the method itself predicts.
- `recall_claimed10`, `fdp_claimed10`: what a list with a claimed 10% FDR finds,
  and the false share it delivers. Read them together. Overconfidence raises the
  first.
- `log_loss` moves with background PIP and with exact zeros, which SuSiE reports
  by design. It audits certainty. Do not rank methods on it.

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
- **budget**: the top 200 variants with joint ridge weights.
- **lead**: one variant per block. There is no room to add tags.

## Running it

```sh
cd scripts/arena
export RSCRIPT=Rscript GCTB=/path/gctb FM_SPARSE=/path/functional-beatrice FM_INF=/path/fine-mapping-inf
python run.py panel ROOT --bfile 1000G_phase3_common_norel --samples 1000G_phase3_common_norel.fam2
python run.py simulate ROOT --seed 101 --architecture sparse
python run.py fit ROOT --cell sparse-101 --ld exact --methods marginal,susie,susie_learned
python run.py score ROOT --threads 4
python test.py
```

ROOT holds participant-derived LD and results. Keep it outside Git. Seeds 1 to 9
are for development. A method developed on this generator needs a fresh one for
its assessment.

## What it cannot show

- It is a simulation with Gaussian effects, common variants and equal block sizes.
- Global methods see 200 blocks, not the genome, so they learn their
  hyperparameters from less data than in practice. Functional BEATRICE's scale
  estimator often declines to run at this size.
- GCTB keeps 99.5% of the LD variance, its default. That costs it some power to
  separate variants with r2 above 0.95.
- Methods run at their defaults. None uses an LD-mismatch correction.
- The reference panels come from the right population. Real mismatch in ancestry,
  imputation or per-variant sample size will be worse.
- It does not rank methods on real traits. That needs replication in held-out
  people from the same cohort.
