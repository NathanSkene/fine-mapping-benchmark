# Semi-synthetic check on the same disjoint participants across 22 autosomes.
# Run from repo root with a directory containing the files specified in docs.
source("scripts/rounds/round.R")
reference <- function(dir, n = 350, nt = 150, p = 64) {
  samples <- read.table(file.path(dir,"samples.tsv"), header = TRUE, sep = "\t", fill = TRUE)
  choose <- function(pop, k) sample(samples$sample[samples$super_pop == pop], k)
  id <- c(choose("EUR", n + nt), choose("EAS", nt))
  stopifnot(!anyDuplicated(id))
  lapply(1:22, function(i) {
    file <- file.path(dir, paste0(i,".vcf.gz"))
    con <- gzfile(file,"rt")
    on.exit(close(con))
    line <- readLines(con, 1)
    while (startsWith(line, "##")) line <- readLines(con, 1)
    fields <- strsplit(line, "\t")[[1]]
    j <- match(id, fields)
    stopifnot(fields[1] == "#CHROM", !anyNA(j), all(j > 9))
    rows <- strsplit(readLines(con), "\t")
    name <- vapply(rows, function(r) paste(r[c(1,2,4,5)], collapse = ":"), "")
    x <- vapply(rows, function(r) {
      stopifnot(r[1] == as.character(i), r[9] == "GT", grepl("^[ACGT]$",r[4]),
                grepl("^[ACGT]$",r[5]))
      c(0,1,1,2)[match(r[j], c("0|0","0|1","1|0","1|1"))]
    }, numeric(length(j)))
    colnames(x) <- name
    f <- colMeans(x[seq_len(n),])/2
    eligible <- which(!duplicated(name) & colSums(is.na(x)) == 0 & f >= .05 & f <= .95)
    stopifnot(length(eligible) >= p)
    x[,sort(sample(eligible, p))]
  })
}
reference_panel <- function(dir) {
  x <- reference(dir)
  panel <- make_panel("enriched", n = 350, nt = 150,
                      dosage = function(i, n, nt, p) x[[i]])
  panel$mode <- "reference_enriched"
  panel
}
