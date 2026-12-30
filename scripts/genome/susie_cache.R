# Private, raw discovery LD only. The caller pins the manifest outside the cache.
sha_file <- function(path) digest::digest(file = path, algo = "sha256")
sha_bytes <- function(x) digest::digest(x, algo = "sha256", serialize = FALSE)

panel_identity <- function() {
  paths <- c("discovery/blocks", "discovery/all.fam",
             as.vector(outer(paste0("discovery/ref.", 1:22),
                             c(".bed", ".bim", ".fam", ".tsv"), paste0)))
  stopifnot(all(file.exists(paths)))
  list(format = "susie-raw-ld-v1", mode = "raw", R = R.version.string,
       panel = vapply(paths, sha_file, character(1)))
}

check_matrix <- function(r, m) {
  stopifnot(is.double(r), identical(dim(r), c(m, m)), all(is.finite(r)),
            all(diag(r) == 1), max(abs(r)) <= 1, identical(r, t(r)))
}

decode_raw <- function(con, n, sites) {
  m <- nrow(sites)
  count <- ceiling(n / 4) * m
  bytes <- as.integer(readBin(con, "raw", count))
  stopifnot(length(bytes) == count)
  calls <- vapply(0:3, function(k) bitwAnd(3L, bitwShiftR(bytes, 2*k)), integer(count))
  x <- matrix(c(2, NA, 1, 0)[t(calls)+1], ncol=m)[seq_len(n), , drop=FALSE]
  # Padding belongs to the BED encoding, never to the sample.
  stopifnot(!anyNA(x), max(abs(colMeans(x)/2 - sites$freq)) < 1e-7,
            all(sites$sd > 0), max(abs(apply(x, 2, sd) - sites$sd)) < 1e-7)
  cor(x)
}

build_chromosome <- function(chr, directory, participants, blocks) {
  prefix <- paste0("discovery/ref.", chr)
  sites <- read.delim(paste0(prefix, ".tsv"))
  bim <- read.table(paste0(prefix, ".bim"), colClasses = "character", quote = "",
                    comment.char = "")
  n <- nrow(participants)
  stopifnot(nrow(sites) > 0, nrow(bim) == nrow(sites), ncol(bim) == 6,
            all(sites$CHR == chr), all(sites$N == n), !anyDuplicated(sites$SNP),
            !anyNA(sites$SNP), all(sites$A1 != sites$A2), !is.unsorted(sites$BP),
            all(bim[[1]] == chr), all(bim[[2]] == sites$SNP),
            all(bim[[4]] == sites$BP), all(bim[[5]] == sites$A1),
            all(bim[[6]] == sites$A2),
            identical(sha_file(paste0(prefix, ".fam")), sha_file("discovery/all.fam")))
  runs <- rle(sites$block)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  stopifnot(identical(runs$values, blocks$Block), all(sites$BP[starts] == blocks$Start),
            all(sites$BP[ends] == blocks$End))
  con <- file(paste0(prefix, ".bed"), "rb")
  on.exit(close(con))
  stopifnot(identical(as.integer(readBin(con, "raw", 3)), c(108L, 27L, 1L)))
  hashes <- character(length(ends))
  for (j in seq_along(ends)) {
    i <- starts[j]:ends[j]
    r <- decode_raw(con, n, sites[i, ])
    check_matrix(r, length(i))
    path <- file.path(directory, paste0(blocks$Block[j], ".bin"))
    writeBin(as.vector(r), path, size = 8, endian = "little")
    # Bind the digest to the in-memory matrix, never trust a failed disk write.
    hashes[j] <- sha_bytes(writeBin(as.vector(r), raw(), size = 8, endian = "little"))
    stopifnot(identical(sha_file(path), hashes[j]))
  }
  stopifnot(!length(readBin(con, "raw", 1L)))
  list(ids = sites$SNP, hashes = hashes)
}

build_cache <- function(directory) {
  stopifnot(identical(Sys.getenv("BLOCK_LD", "raw"), "raw"),
            !file.exists(directory), dir.create(directory, mode = "0700"))
  identity <- panel_identity()
  participants <- read.table("discovery/all.fam", colClasses = "character",
                             quote = "", comment.char = "")
  blocks <- read.delim("discovery/blocks")
  stopifnot(nrow(participants) > 1, ncol(participants) == 6,
            !anyNA(participants[[2]]), !anyDuplicated(participants[[2]]),
            identical(unique(blocks$Chrom), 1:22), !is.unsorted(blocks$Chrom),
            identical(blocks$Block, seq_len(nrow(blocks))))
  hashes <- character(nrow(blocks))
  ids <- vector("list", 22)
  for (chr in 1:22) {
    rows <- blocks$Chrom == chr
    result <- build_chromosome(chr, directory, participants, blocks[rows, ])
    ids[[chr]] <- result$ids
    hashes[rows] <- result$hashes
    message("Cached chromosome ", chr)
  }
  stopifnot(!anyDuplicated(unlist(ids)), identical(panel_identity(), identity))
  # A failed build never publishes a usable manifest.
  path <- file.path(directory, "manifest.rds")
  saveRDS(list(identity = identity, hashes = hashes), paste0(path, ".part"),
          compress = FALSE)
  stopifnot(file.rename(paste0(path, ".part"), path))
  cat(sha_file(path), "\n", sep = "")
}

open_cache <- function(directory, pin, mode) {
  stopifnot(identical(mode, "raw"), nzchar(directory), grepl("^[0-9a-f]{64}$", pin))
  path <- file.path(directory, "manifest.rds")
  bytes <- readBin(path, "raw", file.size(path))
  stopifnot(identical(sha_bytes(bytes), pin))
  manifest <- unserialize(bytes)
  stopifnot(identical(manifest$identity, panel_identity()))
  message("Using verified raw LD manifest ", pin)
  function(block, m) {
    path <- file.path(directory, paste0(block, ".bin"))
    size <- 8 * m * m
    stopifnot(file.size(path) == size)
    bytes <- readBin(path, "raw", size)
    stopifnot(identical(sha_bytes(bytes), manifest$hashes[[block]]))
    r <- matrix(readBin(bytes, "double", m*m, size = 8, endian = "little"), nrow = m)
    check_matrix(r, m)
    r
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) == 1)
  build_cache(args[1])
}
