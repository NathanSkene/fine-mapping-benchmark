# Usage from repository root in docs/prospective-rounds.md
source("scripts/rounds/score.R")
args <- commandArgs(trailingOnly = TRUE)
action <- args[1]
root <- args[2]
stopifnot(!anyNA(args[1:2]))
if (action == "generate") {
  set.seed(as.integer(args[3]))
  reps <- as.integer(args[4])
  stopifnot(reps > 0)
  pilot <- identical(args[5], "extended")
  modes <- if (pilot) c("enriched","reversal","null") else scenarios
  generate <- function(mode) {
    if (pilot) make_panel(mode, blocks = 8, p = 64, n = 1500)
    else make_panel(mode, blocks = 22, p = 32, n = 1500, nt = 400)
  }
  print(release(root, lapply(rep(modes, reps), generate), if (pilot) extended else standard))
} else if (action == "predict") {
  public <- file.path(root, "public")
  entries <- if (length(args) > 2) args[-(1:2)] else read.csv(file.path(public, "registry.csv"))$entry
  for (e in entries) predict_entry(public, file.path(root,"inbox"), e)
} else if (action == "freeze") {
  print(freeze(root))
} else if (action == "assess") {
  assess(root, args[3], args[5], args[4])
} else stop("Unknown action")
