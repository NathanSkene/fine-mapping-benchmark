# Methods can only return keyed probabilities and optional signed coefficients.
# No method-specific fallback, threshold or refitting policy.
prediction <- function(b, pip, beta = NA_real_) {
  stopifnot(length(pip) == length(b$id), length(beta) == length(pip) ||
              (length(beta) == 1 && is.na(beta)))
  data.frame(id = b$id, pip = as.numeric(pip), beta = as.numeric(beta))
}

single <- function(b) {
  # Gaussian single-effect prior, prior odds 1:1 for any signal vs null.
  v <- .01 * b$n
  logbf <- .5 * (b$z^2 * v/(1+v) - log1p(v)) - log(length(b$id))
  w <- exp(c(0, logbf) - max(0, logbf))
  p <- (w/sum(w))[-1]
  prediction(b, p, p * b$z * v/(1+v)/sqrt(b$n))
}

susie <- function(b, prior = NULL) {
  f <- suppressMessages(susieR::susie_rss(z = unname(b$z), R = b$LD, n = b$n,
    L = min(10L, length(b$id)), prior_weights = prior,
    estimate_residual_variance = b$in_sample, max_iter = 200))
  if (!isTRUE(f$converged)) stop("SuSiE failed to converge")
  prediction(b, susieR::susie_get_pip(f), susieR::susie_get_posterior_mean(f))
}

# A simple annotation comparator. Learn a mark enrichment from OTHER
# chromosomes only. Not a reimplementation of PolyFun.
crossfit <- function(B) {
  mass <- lapply(B, function(b) single(b)$pip)
  chr <- vapply(B, "[[", 0, "chr")
  bind(lapply(seq_along(B), function(i) {
    train <- which(chr != chr[i])
    stopifnot(length(train) > 0)
    x <- unlist(lapply(B[train], function(b) b$A[,1]))
    p <- unlist(mass[train])
    rates <- vapply(0:1, function(k) (sum(p[x == k]) + 1)/(sum(x == k) + 2), 0)
    susie(B[[i]], rates[1 + B[[i]]$A[,1]])
  }))
}

# Pinned academic reimplementations in Lucas's eval/per-region revision.
# Load only from an assessor-reviewed checkout on the predictor host.
lucas <- function(B, method) {
  path <- file.path(Sys.getenv("FM_R"), paste0("wrapper_", method, ".R"))
  pins <- c(sbayesrc = "034a18c7d4d71d061a59e59adb8f8add1873bfc67aec88aa800298a3dccd163c",
            polyfun_susie = "669932b9a848fdee1ddefbab2d4a468cf979802af7772ef25707fc1af52be0e0")
  stopifnot(digest::digest(file = path, algo = "sha256") == pins[[method]])
  source(path, local = TRUE)
  z <- lapply(B, "[[", "z")
  ld <- lapply(B, "[[", "LD")
  a <- if (!is.null(B[[1]]$A)) lapply(B, "[[", "A")
  n <- unique(vapply(B, "[[", 0, "n"))
  stopifnot(length(n) == 1)
  if (method == "sbayesrc") {
    fit <- sbayesrc(z, ld, n, a, seed = 47L)
    return(bind(lapply(seq_along(B), function(i)
      prediction(B[[i]], fit$pip[[i]], fit$beta[[i]]))))
  }
  # This implementation splits by block parity. Require one block per chromosome.
  stopifnot(!anyDuplicated(vapply(B, "[[", 0, "chr")))
  prior <- polyfun_priors(z, ld, a, n,
    n_ld = vapply(B, function(b) if (b$in_sample) n else b$n_ld, 0))$prior
  # The shared prior was estimated successfully. A local HESS error
  # cannot invalidate the fits of other loci.
  bind(lapply(seq_along(B), function(i) tryCatch(
    prediction(B[[i]], run_polyfun_susie(z[[i]], ld[[i]], n, prior[[i]])$pip),
    error = function(e) {
      message("PolyFun block ", i, " failed: ", conditionMessage(e))
      NULL
    })))
}

fb <- function(B) {
  root <- normalizePath(Sys.getenv("FM_FB"), mustWork = TRUE)
  stopifnot(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"), stdout = TRUE) ==
              "d03b7642b44c99eee1f3f2d0eb5e7b217cfb814e",
            !length(system2("git", c("-C", shQuote(root), "status", "--porcelain"), stdout = TRUE)))
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  write <- function(x, path) write.table(x, path, row.names = FALSE, col.names = FALSE, quote = FALSE)
  manifest <- bind(lapply(seq_along(B), function(i) {
    b <- B[[i]]
    d <- file.path(tmp, i)
    dir.create(d)
    write(data.frame(b$id, b$z), file.path(d, "z"))
    write(b$LD, file.path(d, "ld"))
    write(data.frame(b$id, b$A), file.path(d, "a"))
    data.frame(z = file.path(d, "z"), LD = file.path(d, "ld"),
               annot = file.path(d, "a"), target = d, N = b$n)
  }))
  path <- file.path(tmp, "manifest")
  write.table(manifest, path, sep = "\t", row.names = FALSE, quote = FALSE)
  log <- system2(Sys.getenv("FM_PYTHON", "python3"),
    c(shQuote(file.path(root, "beatrice_joint.py")), "--manifest", shQuote(path)),
    env = c("FB_SEED=47", "OMP_NUM_THREADS=1", "BEATRICE_DEVICE=cpu"),
    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop(paste(tail(log, 3), collapse = " "))
  bind(lapply(manifest$target, function(d) {
    x <- read.csv(file.path(d, "pip.csv"))
    data.frame(id = x$variant_names, pip = x$pip, beta = NA_real_)
  }))
}

methods <- list(abf = function(B) bind(lapply(B, single)),
                susie = function(B) bind(lapply(B, susie)), crossfit = crossfit,
                fb = fb, sbayes = function(B) lucas(B, "sbayesrc"),
                polyfun = function(B) lucas(B, "polyfun_susie"))
