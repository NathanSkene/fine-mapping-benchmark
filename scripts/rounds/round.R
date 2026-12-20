source("scripts/rounds/panel.R")
source("scripts/rounds/methods.R")

ids <- function(B) unlist(lapply(B, "[[", "id"), use.names = FALSE)
register <- function(method, view, scope = "genome") {
  data.frame(method, view, scope, entry = paste(method, view, scope, sep = "-"))
}
standard <- rbind(register(c("abf","susie"), "plain", "locus"),
                  register("crossfit", c("functional","shuffled")))
extended <- rbind(standard, register("sbayes", c("plain","functional","shuffled")),
                  register("polyfun", c("functional","shuffled")),
                  register("fb", c("functional","shuffled")))

release <- function(root, panels, registry = standard) {
  stopifnot(!dir.exists(root), length(panels) > 0, nrow(registry) > 0,
            !anyDuplicated(registry$entry), all(grepl("^[a-zA-Z0-9_-]+$", registry$entry)),
            all(registry$scope %in% c("locus","genome")),
            all(registry$view %in% c("plain","functional","shuffled")))
  for (d in c("public","assessor","inbox")) stopifnot(dir.create(file.path(root, d), recursive = TRUE))
  tasks <- sample.int(length(panels))
  for (i in tasks) {
    panel <- panels[[i]]
    key <- sha(panel$public)
    stopifnot(!anyDuplicated(ids(panel$public)))
    file <- file.path(root, "assessor", key)
    stopifnot(!file.exists(file))
    v <- views(panel$public)
    panel$hash <- vapply(v, sha, "")
    saveRDS(panel, file)
    for (name in unique(registry$view)) {
      saveRDS(v[[name]], file.path(root, "public", paste(key, name, sep = ".")))
    }
  }
  saveRDS(registry, file.path(root, "assessor", "registry.rds"))
  write.csv(registry, file.path(root, "public", "registry.csv"), row.names = FALSE)
  files <- list.files(file.path(root, "assessor"), full.names = TRUE)
  seal <- vapply(files, function(f) digest::digest(file = f, algo = "sha256"), "", USE.NAMES = FALSE)
  writeLines(sha(seal), file.path(root, "commitment"))
  invisible(sha(seal))
}

# Trusted local adapters only. External teams submit CSV, never executable objects.
predict_entry <- function(public, inbox, entry) {
  reg <- read.csv(file.path(public, "registry.csv"))
  r <- reg[reg$entry == entry,,drop = FALSE]
  stopifnot(nrow(r) == 1, r$method %in% names(methods), grepl("^[a-zA-Z0-9_-]+$", entry))
  dir <- file.path(inbox, entry)
  stopifnot(dir.create(dir))
  for (name in list.files(public, pattern = paste0("[.]", r$view, "$"))) {
    B <- readRDS(file.path(public, name))
    stamp <- sha(B)
    set.seed(47)
    run <- methods[[r$method]]
    jobs <- if (r$scope == "locus") lapply(B, list) else list(B)
    t <- proc.time()[3]
    failures <- 0L
    rows <- lapply(jobs, function(job) tryCatch(run(job), error = function(e) {
      failures <<- failures + 1L
      message(entry, " ", name, " ", conditionMessage(e))
      NULL
    }))
    pred <- bind(Filter(Negate(is.null), rows))
    if (!is.null(pred)) {
      pred$input <- stamp
      write.csv(pred, file.path(dir, paste0(name, ".csv")), row.names = FALSE)
    }
    elapsed <- unname(proc.time()[3]-t)
    missing_ids <- length(setdiff(ids(B), pred$id))
    write.csv(data.frame(jobs = length(jobs), failures, missing_ids, seconds = elapsed),
              file.path(dir,paste0(name,".runtime")), row.names = FALSE)
    message(entry, " ", name, " seconds ", round(elapsed, 2))
  }
}
