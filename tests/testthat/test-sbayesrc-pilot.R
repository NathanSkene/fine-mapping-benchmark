test_that("pooled SBayesRC pilots do not learn region-local annotation priors", {
  set.seed(331)
  p <- 40L
  g <- lapply(1:3, function(i)
    list(n = 200L, LD = diag(p),
         annotations_matrix = matrix(rbinom(p * 3L, 1, .2), p)))
  # Independent null z scores, no simulated phenotype or genotype generator.
  fit <- function(seed, interval) {
    set.seed(seed)
    regions <- lapply(g, function(x) list(z = rnorm(p)))
    prior <- run_sbayesrc_scenario_setup(g, regions, list(gamma_update_every = interval))
    expect_named(prior, "pooled_gamma")
    pip <- run_sbayesrc(z = regions[[1]]$z, LD = diag(p), n = 200L,
                        annotations = g[[1]]$annotations_matrix,
                        n_iter = 150L, burn_in = 75L,
                        pooled_gamma = prior$pooled_gamma)$pip
    list(prior = prior, pip = pip)
  }
  expect_equal(fit(1L, 10L), fit(1L, 101L))
  null_mass <- vapply(1:5, function(seed) mean(fit(seed, 10L)$pip), numeric(1))
  expect_lt(mean(null_mass), .1)
})
