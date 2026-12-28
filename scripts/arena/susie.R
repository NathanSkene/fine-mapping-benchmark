# susie.R LD.npy scan.csv out.csv workers [weights]
# LD.npy is a C-ordered float64 stack of equal-sized symmetric blocks.
suppressPackageStartupMessages({library(susieR); library(parallel)})
a <- commandArgs(TRUE)
s <- read.csv(a[2]); n <- s$n[1]
rows <- split(seq_len(nrow(s)), s$block)
p <- length(rows[[1]]); stopifnot(lengths(rows) == p)
con <- file(a[1], "rb"); head <- readBin(con, "raw", 10); close(con)
offset <- 10 + sum(as.integer(head[9:10]) * c(1, 256))
stopifnot(file.size(a[1]) == offset + 8 * length(rows) * p^2)
one <- function(b) {
  i <- rows[[b]]
  f <- file(a[1], "rb"); on.exit(close(f)); seek(f, offset + (b - 1) * p^2 * 8)
  R <- matrix(readBin(f, "double", p^2), p)
  w <- if (length(a) > 4) s[[a[5]]][i] else NULL
  fit <- susie_rss(z = s$z[i], R = R, n = n, L = 10, max_iter = 200, prior_weights = w)
  data.frame(i = i, pip = susie_get_pip(fit), beta = coef(fit)[-1], ok = isTRUE(fit$converged))
}
d <- mclapply(seq_along(rows), one, mc.cores = as.integer(a[4]), mc.preschedule = FALSE)
stopifnot(all(vapply(d, is.data.frame, TRUE)))
write.csv(do.call(rbind, d), a[3], row.names = FALSE)
