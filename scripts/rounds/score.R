source("scripts/rounds/round.R")
source("scripts/rounds/freeze.R")

average_precision <- function(p, y) {
  if (!any(y)) return(NA_real_)
  o <- order(p, decreasing = TRUE)
  end <- !duplicated(p[o], fromLast = TRUE)
  tp <- cumsum(y[o])[end]
  sum(diff(c(0, tp)) * tp/which(end))/sum(y)
}

# Expected recall under uniform tie-breaking at a fixed budget.
hits <- function(p, y, k) {
  k <- min(k, length(p))
  cut <- sort(p, decreasing = TRUE)[k]
  sum(y[p > cut]) + (k - sum(p > cut)) * mean(y[p == cut])
}

# r is the discovery marginal correlation recovered from the signed t.
refit <- function(b, use) {
  w <- numeric(length(use))
  if (any(use)) {
    t <- b$z[use]
    w[use] <- solve(b$LD[use,use,drop = FALSE] + diag(.1, sum(use)),
                    t / sqrt(b$n - 2 + t^2))
  }
  w
}

# Frozen prediction evaluated relative to a discovery-fitted baseline.
# y is outcome minus that baseline, on the discovery scale. No target refit.
utility <- function(y, score) {
  stopifnot(length(y) == length(score), all(is.finite(c(y, score))), sd(y) > 0)
  varies <- sd(score) > 0
  r <- if (varies) cor(y, score) else NA_real_
  c(n = length(y), r = r, r2 = r^2, skill = 1 - sum((y-score)^2)/sum(y^2),
    slope = if (varies) cov(y, score)/var(score) else NA_real_,
    bias = mean(score-y), mse = mean((score-y)^2))
}

# Can consume one aligned target block at a time inside an authorised enclave.
predict_group <- function(B, group, weights) {
  z <- matrix(0, length(group$y), ncol(weights))
  k <- 0
  for (i in seq_along(B)) {
    x <- if (is.function(group$X)) group$X(i) else group$X[[i]]
    stopifnot(identical(colnames(x), B[[i]]$id), nrow(x) == nrow(z),
              is.matrix(x), all(is.finite(x)))
    if (!is.null(group$id)) stopifnot(identical(rownames(x), group$id))
    j <- k + seq_len(ncol(x))
    z <- z + x %*% weights[j,,drop = FALSE]
    k <- k + ncol(x)
  }
  bind(lapply(seq_len(ncol(z)), function(j)
    data.frame(policy = colnames(weights)[j], as.list(utility(group$y, z[,j])))))
}

read_entry <- function(file, panel, view) {
  if (!file.exists(file)) return(NULL)
  x <- read.csv(file, colClasses = c("character","numeric","numeric","character"),
                row.names = NULL, comment.char = "", fill = FALSE)
  id <- ids(panel$public)
  stopifnot(identical(names(x), c("id","pip","beta","input")), nrow(x) > 0,
            all(x$input == panel$hash[[view]]), !anyDuplicated(x$id), all(x$id %in% id),
            all(is.finite(x$pip)), all(x$pip >= 0 & x$pip <= 1),
            all(is.finite(x$beta)) || all(is.na(x$beta) & !is.nan(x$beta)))
  x[match(id, x$id),,drop = FALSE]
}

score_panel <- function(panel, x) {
  B <- panel$public
  index <- split(seq_along(ids(B)), rep(seq_along(B), lengths(panel$truth)))
  y <- unlist(panel$truth, use.names = FALSE)
  p <- if (is.null(x)) rep(NA_real_, length(y)) else x$pip
  total <- sum(panel$total)
  regions <- bind(lapply(seq_along(B), function(i) {
    j <- index[[i]]
    ok <- !anyNA(p[j])
    data.frame(block = i, ok, causal = panel$total[i], visible = sum(y[j]),
      discovered = max(abs(B[[i]]$z)) >= qnorm(1 - 2.5e-8),
      ap = if (ok) average_precision(p[j], y[j]) else NA_real_,
      top1 = if (ok) hits(p[j], y[j], 1) else 0,
      brier = if (ok) mean((p[j]-y[j])^2) else NA_real_,
      calls = if (ok) sum(p[j] >= .9) else 0,
      tp = if (ok) sum(p[j] >= .9 & y[j]) else 0)
  }))
  # Partial loci receive no operational credit. No fabricated probabilities.
  complete <- all(regions$ok)
  eligible <- regions$ok & regions$visible > 0
  calls <- sum(regions$calls)
  tp <- sum(regions$tp)
  budget <- length(B)
  overall <- data.frame(complete, coverage = mean(regions$ok), total, visible = sum(y),
    n_ap = sum(eligible), macro_ap = if (any(eligible)) mean(regions$ap[eligible]) else NA_real_,
    global_ap = if (complete) average_precision(p,y) else NA_real_,
    brier = if (complete) mean((p-y)^2) else NA_real_,
    log_loss = if (complete) -mean(log(pmax(1e-15, ifelse(y,p,1-p)))) else NA_real_,
    expected = if (complete) sum(p) else NA_real_,
    calls, tp, fp = calls - tp, fdp = if (calls) 1 - tp/calls else NA_real_,
    recall = if (total) tp/total else NA_real_,
    top1_recall = if (total) sum(regions$top1)/total else NA_real_,
    budget_recall = if (total) (if (complete) hits(p,y,budget) else 0)/total else NA_real_)
  out <- list(overall = overall, regions = regions)
  if (!complete) return(out)
  bin <- cut(p, c(0,.001,.01,.1,.5,.9,.95,.99,1), include.lowest = TRUE)
  out$calibration <- aggregate(cbind(n = rep(1, length(p)), mass = p, true = as.integer(y)),
                               list(bin = bin), sum)
  # Tie order independent of truth and identical across methods.
  set.seed(713)
  top <- rank(-p, ties.method = "random") <= budget
  fit <- function(mask) unlist(lapply(seq_along(B), function(i) refit(B[[i]], mask[index[[i]]])))
  weights <- cbind(equal_budget = fit(top), high_confidence = fit(p >= .9),
                   ridge_all = fit(rep(TRUE, length(p))))
  if (all(is.finite(x$beta))) weights <- cbind(weights, native = x$beta)
  out$prs <- bind(lapply(names(panel$groups), function(group)
    data.frame(group, predict_group(B, panel$groups[[group]], weights))))
  out
}

assess <- function(root, commitment, destination, receipts) {
  stopifnot(identical(inventory(root), receipts))
  private <- file.path(root,"assessor")
  files <- list.files(private, full.names = TRUE)
  seal <- vapply(files, function(f) digest::digest(file = f, algo = "sha256"), "", USE.NAMES = FALSE)
  stopifnot(identical(sha(seal), commitment), !dir.exists(destination))
  reg <- readRDS(file.path(private, "registry.rds"))
  tasks <- setdiff(basename(files), "registry.rds")
  rows <- list()
  for (task in tasks) {
    panel <- readRDS(file.path(private, task))
    for (i in seq_len(nrow(reg))) {
      r <- reg[i,]
      file <- file.path(root,"inbox", r$entry, paste0(task, ".", r$view, ".csv"))
      x <- tryCatch(read_entry(file, panel, r$view), error = function(e) e)
      state <- if (inherits(x, "error")) "invalid" else if (is.null(x)) "missing" else
        if (anyNA(x$pip)) "partial" else "complete"
      reason <- if (state == "invalid") conditionMessage(x) else NA_character_
      if (state == "invalid") x <- NULL
      ans <- score_panel(panel,x)
      ans$overall$status <- state
      ans$overall$validation <- reason
      ans$overall$submission <- if (file.exists(file)) digest::digest(file=file,algo="sha256") else NA
      for (k in names(ans))
        rows[[k]] <- c(rows[[k]], list(data.frame(task, mode = panel$mode, entry = r$entry, ans[[k]])))
    }
  }
  stopifnot(identical(inventory(root), receipts), dir.create(destination))
  writeLines(receipts, file.path(destination,"receipts"))
  tables <- lapply(rows, bind)
  tables$contrasts <- contrasts_by_panel(tables)
  for (k in names(tables)) write.csv(tables[[k]], file.path(destination,paste0(k,".csv")), row.names=FALSE)
  writeLines(commitment, file.path(destination,"commitment"))
  invisible(tables)
}

# Compare matched independent phenotype panels, never SNPs as replicates.
# Split by mechanism and (for prediction) group and policy before calling.
paired <- function(tab, a, b, metric, draws = 2000L) {
  stopifnot(a != b, metric %in% names(tab), length(unique(tab$mode)) == 1,
            length(unique(tab$group)) <= 1, length(unique(tab$policy)) <= 1)
  get <- function(entry) {
    t <- tab[tab$entry == entry,,drop = FALSE]
    stopifnot(!anyDuplicated(t$task))
    setNames(t[[metric]], t$task)
  }
  x <- get(a)
  y <- get(b)
  j <- intersect(names(x), names(y))
  d <- x[j] - y[j]
  d <- d[is.finite(d)]
  ci <- rep(NA_real_,2)
  if (length(d) >= 5) {
    set.seed(919)
    ci <- unname(quantile(replicate(draws, mean(sample(d, replace = TRUE))), c(.025,.975)))
  }
  data.frame(a,b,metric, paired = length(d), delta = if (length(d)) mean(d) else NA_real_,
             low = ci[1], high = ci[2])
}

# Predefined within-method annotation ablations, plus every method vs SuSiE.
contrasts_by_panel <- function(tables) {
  entries <- unique(tables$overall$entry)
  reference <- "susie-plain-locus"
  pairs <- lapply(setdiff(entries, reference), function(e) c(e,reference))
  for (e in grep("-functional-",entries,value=TRUE))
    pairs <- c(pairs, list(c(e,sub("-functional-","-shuffled-",e))))
  pairs <- Filter(function(x) all(x %in% entries), pairs)
  if (!length(pairs)) return(NULL)
  result <- list()
  compare <- function(t, metrics, group = NA_character_, policy = NA_character_) {
    bind(lapply(pairs, function(pair) bind(lapply(metrics, function(metric)
      data.frame(mode = t$mode[1], group, policy, panels = length(unique(t$task)),
                 paired(t,pair[1],pair[2],metric))))))
  }
  for (m in unique(tables$overall$mode)) {
    t <- subset(tables$overall, mode == m)
    result <- c(result,list(compare(t, c("coverage","brier","global_ap","budget_recall","recall"))))
    if (is.null(tables$prs)) next
    for (g in unique(tables$prs$group)) {
      u <- subset(tables$prs, mode == m & group == g & policy == "equal_budget")
      if (!nrow(u)) next
      v <- merge(t[,c("task","entry","mode")],u,all.x=TRUE)
      v$group <- g
      v$policy <- "equal_budget"
      result <- c(result,list(compare(v,c("skill","r2"),g,"equal_budget")))
    }
  }
  bind(result)
}
