# The organiser publishes the returned digest before the assessor sees outcomes.
# Recompute over paths and contents before and after assessment.
inventory <- function(root) {
  base <- file.path(root,"inbox")
  files <- sort(list.files(base, recursive = TRUE, all.files = TRUE, no.. = TRUE),
                method = "radix")
  checks <- vapply(file.path(base,files), function(f) {
    stopifnot(!nzchar(Sys.readlink(f)))
    digest::digest(file = f, algo = "sha256")
  }, "", USE.NAMES = FALSE)
  sha(list(files, checks))
}

freeze <- function(root) {
  path <- file.path(root,"receipts")
  stopifnot(!file.exists(path))
  token <- inventory(root)
  writeLines(token, path)
  token
}
