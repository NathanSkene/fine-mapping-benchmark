# Assess a previously frozen set of signed predictions inside the data enclave.
# discovery, tuning and group id/family vectors use the same pseudonym namespace.
# A prepared group is an RDS list(id, family, y, X), with X a list of matrices,
# or blocks a table of paths and sha256s for streaming genotypes. No executable loaders.
transfer <- function(discovery, tuning, targets, weights, approval) {
  stopifnot(isTRUE(approval$permitted), isTRUE(approval$release_audited),
            isTRUE(approval$overlap_reviewed), isTRUE(approval$alleles_aligned),
            isTRUE(approval$baseline_frozen), isTRUE(approval$scale_verified),
            identical(approval$weights, sha(weights)), length(targets) > 0,
            !anyDuplicated(names(targets)), all(nzchar(names(targets))),
            length(names(targets)) == length(targets),
            is.matrix(weights), !is.null(rownames(weights)), all(is.finite(weights)),
            !anyDuplicated(rownames(weights)), all(nzchar(rownames(weights))),
            !is.null(colnames(weights)), !anyDuplicated(colnames(weights)))
  cohorts <- c(list(discovery, tuning), targets)
  seen <- character()
  for (g in cohorts) {
    stopifnot(is.character(g$id), is.character(g$family), !anyNA(c(g$id,g$family)),
              length(g$id) == length(g$family), !anyDuplicated(g$id), all(nzchar(c(g$id,g$family))))
    labels <- c(paste0("id/",g$id), paste0("family/",g$family))
    stopifnot(!any(labels %in% seen))
    seen <- c(seen, labels)
  }
  stopifnot(length(discovery$id) > 0)
  bind(lapply(names(targets), function(label) {
    g <- targets[[label]]
    stopifnot(length(g$id) == length(g$y), identical(names(g$y),g$id),
              is.numeric(g$y), length(g$id) > 2, !is.function(g$X))
    score <- matrix(0, length(g$y), ncol(weights))
    offset <- 0
    disk <- !is.null(g$blocks)
    for (i in seq_len(if (disk) nrow(g$blocks) else length(g$X))) {
      if (disk) {
        file <- g$blocks$file[i]
        stopifnot(digest::digest(file = file, algo = "sha256") == g$blocks$sha256[i])
        x <- readRDS(file)
      } else x <- g$X[[i]]
      j <- offset + seq_len(ncol(x))
      stopifnot(is.matrix(x), all(is.finite(x)), identical(rownames(x), g$id),
                identical(colnames(x), rownames(weights)[j]))
      score <- score + x %*% weights[j,,drop = FALSE]
      offset <- offset + ncol(x)
    }
    stopifnot(offset == nrow(weights))
    bind(lapply(seq_len(ncol(weights)), function(i)
      data.frame(group = label, method = colnames(weights)[i],
                 as.list(utility(g$y,score[,i])))))
  }))
}
