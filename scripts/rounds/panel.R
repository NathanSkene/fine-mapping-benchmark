# Private generator. One trait across all blocks. No test genotype, phenotype,
# mechanism, truth, random state or evaluation split in the prediction object.
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2)
bind <- function(x) do.call(rbind, unname(x))
scenarios <- c("sparse", "enriched", "effect_size", "reversal", "diffuse",
               "null", "external_ld", "missing")

# Correlated diploid counts. Groups are artificial, without ancestry labels.
draw_dosage <- function(n, freq, rho) {
  hap <- function() {
    u <- matrix(runif(n * length(freq)), n)
    for (j in seq_along(freq)[-1]) {
      keep <- runif(n) < rho
      u[keep, j] <- u[keep, j - 1]
    }
    sweep(u, 2, freq, "<")
  }
  hap() + hap()
}

make_panel <- function(mode, blocks = 22L, p = 64L, n = 3000L, nt = 600L,
                       dosage = NULL) {
  stopifnot(mode %in% scenarios, p >= 8, blocks >= 2, n >= 50, nt >= 30)
  g <- lapply(seq_len(blocks), function(i) {
    f <- runif(p, .12, .48)
    rho <- runif(1, .6, .985)
    x <- if (is.null(dosage)) {
      rbind(draw_dosage(n + nt, f, rho),
            draw_dosage(nt, pmin(.8, pmax(.06, f + rnorm(p, 0, .09))), rho * .55))
    } else dosage(i, n, nt, p)
    stopifnot(all(dim(x) == c(n + 2 * nt, p)), all(is.finite(x)), all(x >= 0 & x <= 2))
    train <- x[seq_len(n), , drop = FALSE]
    x <- scale(x, colMeans(train), apply(train, 2, sd))
    stopifnot(all(is.finite(x)))
    a <- cbind(mark = rbinom(p, 1, .25), noise = rnorm(p), decoy = rbinom(p, 1, .25))
    tilt <- switch(mode, enriched = 2.5, reversal = if (i %% 2) -3 else 3, 0)
    k <- if (mode == "null") 0 else sample(0:3, 1, prob = c(.35,.35,.2,.1))
    idx <- sample.int(p, k, prob = exp(tilt * a[, 1]))
    b <- numeric(p)
    b[idx] <- rnorm(k) * if (mode == "effect_size") 1 + 4 * a[idx, 1] else 1
    bg <- if (mode == "diffuse") rnorm(p, sd = .085) else 0
    # Hide one uniformly chosen signal on non-null blocks, a random SNP otherwise.
    keep <- if (mode == "missing") setdiff(seq_len(p),
      if (k) idx[sample.int(k, 1)] else sample.int(p, 1)) else seq_len(p)
    ids <- if (is.null(dosage)) paste0(i, ":", seq_along(keep), ":A:G") else colnames(x)[keep]
    stopifnot(length(ids) == length(keep))
    X <- x[,keep,drop = FALSE]
    colnames(X) <- ids
    ld <- if (mode == "external_ld") cor(draw_dosage(300, f, rho)) else cor(X[seq_len(n),])
    dimnames(ld) <- list(ids, ids)
    list(signal = drop(x %*% (b + bg)), X = X, ld = ld, a = a[keep,,drop = FALSE],
         truth = b[keep] != 0, total = k)
  })
  signal <- Reduce("+", lapply(g, "[[", "signal"))
  d <- seq_len(n)
  if (sd(signal[d]) > 0) signal <- signal * sqrt(.35) / sd(signal[d])
  y <- signal + rnorm(length(signal), sd = sqrt(.65))
  y <- (y - mean(y[d])) / sd(y[d])
  public <- lapply(seq_along(g), function(i) {
    b <- g[[i]]
    r <- drop(crossprod(b$X[d,], y[d])) / (n - 1)
    list(chr = i, id = colnames(b$X), n = n, z = r * sqrt((n-2)/(1-r^2)),
         LD = b$ld, A = b$a, n_ld = if (mode == "external_ld") 300 else n, in_sample = mode != "external_ld")
  })
  group <- function(j) list(y = y[j], X = lapply(g, function(b) b$X[j,,drop = FALSE]))
  list(public = public, truth = lapply(g, "[[", "truth"),
       total = vapply(g, "[[", 0, "total"), mode = mode,
       groups = list(matched = group(n + seq_len(nt)), shifted = group(n + nt + seq_len(nt))))
}

views <- function(blocks) {
  shuffled <- lapply(blocks, function(b) {
    b$A <- b$A[sample.int(nrow(b$A)),,drop = FALSE]
    b
  })
  list(plain = lapply(blocks, function(b) { b$A <- NULL; b }),
       functional = blocks, shuffled = shuffled)
}
