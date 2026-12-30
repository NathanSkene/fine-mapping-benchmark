# Hold the fine-mapper, LD, data and settings fixed. Only the prior changes.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2, args[2] %in% c("susie", "polyfun"),
          as.character(packageVersion("susieR")) == "0.15.57")
set.seed(47)
mode <- readLines(file.path(args[1], "block_ld.txt"), warn = FALSE)
stopifnot(identical(mode, Sys.getenv("BLOCK_LD", "raw")))
stopifnot(mode %in% c("raw", "projected"))
if (mode == "projected") {
  q <- as.matrix(read.delim("discovery/q.tsv", header = FALSE))
  stopifnot(max(abs(crossprod(q) - diag(ncol(q)))) < 1e-8,
            max(abs(q %*% colSums(q) - 1)) < 1e-8)
}
run <- args[1]
scan <- read.delim(file.path(run, "scan.tsv"), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(scan$SNP), identical(sort(unique(scan$CHR)), 1:22))
output <- file.path(run, paste0(args[2], ".tsv"))
cs_output <- file.path(run, paste0(args[2], ".cs.tsv"))
stopifnot(!file.exists(output), !file.exists(cs_output))
cache <- Sys.getenv("SUSIE_LD_CACHE", NA_character_)
pin <- Sys.getenv("SUSIE_LD_SHA256", NA_character_)
cached <- !is.na(cache) || !is.na(pin)
if (cached) {
  stopifnot(!is.na(cache), !is.na(pin), !is.unsorted(scan$CHR))
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  source(file.path(dirname(script), "susie_cache.R"))
  load_ld <- open_cache(cache, pin, mode)
  # Never publish a partial cached prediction, even on a late checksum failure.
  destination <- output
  output <- paste0(destination, ".part")
  cs_destination <- cs_output
  cs_output <- paste0(cs_destination, ".part")
  stopifnot(!file.exists(output), !file.exists(cs_output))
}
failed <- integer()
cs_rows <- list()
for (chr in 1:22) {
  prefix <- paste0("discovery/ref.", chr)
  sites <- read.delim(paste0(prefix, ".tsv"))
  d <- scan[scan$CHR == chr, ]
  keys <- c("SNP", "A1", "A2", "BP", "CHR", "N")
  stopifnot(all(d[keys] == sites[keys]), length(unique(d$N)) == 1)
  n <- d$N[1]
  if (args[2] == "polyfun") {
    p <- read.delim(file.path(run, paste0("pf.", chr, ".snpvar_constrained.gz")))
    stopifnot(nrow(p) == nrow(d), !anyDuplicated(p$SNP))
    p <- p[match(d$SNP, p$SNP), ]
    stopifnot(all(d[keys] == p[keys]), all(is.finite(p$SNPVAR)), all(p$SNPVAR > 0))
  }
  if (!cached) {
    con <- file(paste0(prefix, ".bed"), "rb")
    stopifnot(identical(as.integer(readBin(con, "raw", 3)), c(108L, 27L, 1L)))
  }
  for (block in unique(sites$block)) {
    i <- which(sites$block == block)
    scale <- sites$sd[i]
    if (cached) {
      ld <- load_ld(block, length(i))
    } else {
      bytes <- as.integer(readBin(con, "raw", ceiling(n/4)*length(i)))
      stopifnot(length(bytes) == ceiling(n/4)*length(i))
      calls <- vapply(0:3, function(k) bitwAnd(3L, bitwShiftR(bytes, 2*k)), integer(length(bytes)))
      x <- matrix(c(2, NA, 1, 0)[t(calls)+1], ncol=length(i))[seq_len(n), , drop=FALSE]
      stopifnot(max(abs(colMeans(x)/2 - sites$freq[i])) < 1e-7)
      if (mode == "projected") {
        stopifnot(nrow(q) == n)
        x <- x - q %*% crossprod(q, x)
        scale <- apply(x, 2, sd)
        stopifnot(all(is.finite(scale)), all(scale > 1e-9))
      }
    }
    prior <- if (args[2] == "polyfun") p$SNPVAR[i]/sum(p$SNPVAR[i]) else NULL
    result <- tryCatch({
      fit <- susieR::susie_rss(z = d$Z[i], R = if (cached) ld else cor(x), n = n, L = 10L,
        prior_weights = prior, estimate_residual_variance = FALSE, max_iter = 200)
      stopifnot(isTRUE(fit$converged))
      cs_block <- NULL
      if (!is.null(fit$sets$cs) && length(fit$sets$cs) > 0) {
        cs_list <- fit$sets$cs
        cs_names <- names(cs_list)
        if (is.null(cs_names)) cs_names <- paste0("L", seq_along(cs_list))
        pur <- fit$sets$purity
        cs_block <- data.frame(
          block = rep.int(block, length(cs_list)),
          cs_id = cs_names,
          size = vapply(cs_list, length, integer(1)),
          coverage = as.numeric(fit$sets$coverage),
          min_abs_corr = as.numeric(pur$min.abs.corr),
          median_abs_corr = as.numeric(pur$median.abs.corr),
          snps = vapply(cs_list, function(idx) paste(d$SNP[i][idx], collapse = ","), character(1)),
          stringsAsFactors = FALSE
        )
      }
      list(
        variants = data.frame(SNP=d$SNP[i], A1=d$A1[i], A2=d$A2[i], PIP=susieR::susie_get_pip(fit),
                              A1Effect=susieR::susie_get_posterior_mean(fit)/scale),
        cs = cs_block
      )
    }, error = function(e) {
      message("Block ", block, " failed. ", conditionMessage(e))
      NULL
    })
    if (is.null(result)) failed <- c(failed, block) else {
      write.table(result$variants, output, append=file.exists(output), col.names=!file.exists(output),
                  quote=FALSE, row.names=FALSE, sep="\t")
      if (!is.null(result$cs)) cs_rows[[length(cs_rows) + 1L]] <- result$cs
    }
  }
  if (!cached) close(con)
  message("Finished chromosome ", chr)
}
if (length(failed)) stop("Incomplete blocks ", paste(failed, collapse=", "))
cs_df <- if (length(cs_rows) > 0) do.call(rbind, cs_rows) else data.frame(
  block = integer(), cs_id = character(), size = integer(), coverage = numeric(),
  min_abs_corr = numeric(), median_abs_corr = numeric(), snps = character(),
  stringsAsFactors = FALSE
)
write.table(cs_df, cs_output, quote=FALSE, row.names=FALSE, sep="\t")
if (cached) {
  stopifnot(file.link(output, destination), file.remove(output),
            file.link(cs_output, cs_destination), file.remove(cs_output))
}
