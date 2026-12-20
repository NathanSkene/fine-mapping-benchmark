source("scripts/rounds/score.R")
source("scripts/rounds/transfer.R")
bad <- function(x) stopifnot(inherits(try(force(x), silent=TRUE),"try-error"))
stopifnot(average_precision(c(.003,.002),c(TRUE,FALSE)) == 1,
          average_precision(c(.5,.5),c(FALSE,TRUE)) == .5,
          hits(c(.9,.9,.1),c(FALSE,TRUE,FALSE),1) == .5,
          is.na(average_precision(0,FALSE)))
y <- c(-1,0,1)
stopifnot(utility(y,-y)["r2"] == 1, utility(y,-y)["skill"] == -3,
          utility(y,y)["skill"] == 1, utility(y,y*0)["skill"] == 0)

set.seed(9)
panels <- lapply(scenarios, make_panel, blocks = 4, p = 10, n = 200, nt = 40)
P <- panels[[1]]
B <- P$public
stopifnot(all(vapply(B, function(b) identical(names(b),
  c("chr","id","n","z","LD","A","n_ld","in_sample")), TRUE)))
stopifnot(all(vapply(panels[[8]]$truth, sum, 0) == pmax(0,panels[[8]]$total-1)), !any(unlist(panels[[6]]$truth)))
f <- tempfile()
cmt <- release(f, panels)
bad(release(f,panels))
public <- file.path(f,"public")
inbox <- file.path(f,"inbox")
e <- standard$entry[1]
predict_entry(public, inbox, e)
v <- readRDS(file.path(public,paste0(sha(B),".plain")))
stopifnot(is.null(v[[1]]$A), identical(views(B)$functional,B))
path <- file.path(inbox,e,paste0(sha(B),".plain.csv"))
x <- read.csv(path)
save <- function(x) write.csv(x,path,row.names=FALSE)
check <- function() read_entry(path, readRDS(file.path(f,"assessor",sha(B))),"plain")
save(x[nrow(x):1,])
stopifnot(identical(check()$id, ids(B)))
save(rbind(x,x[1,]))
bad(check())
save(transform(x,pip=1.01))
bad(check())
save(transform(x,input="another-round"))
bad(check())
save(transform(x,beta=Inf))
bad(check())
save(x[-1,])
token <- freeze(f)
bad(freeze(f))
a <- assess(f,cmt,tempfile(), token)
save(x)
bad(assess(f,cmt,tempfile(), token))
save(x[-1,])
stopifnot(nrow(a$contrasts) > 0, nrow(a$overall) == length(panels)*nrow(standard),
          sum(a$overall$status == "missing") == 24, sum(a$overall$status == "partial") == 1,
          !sha(B) %in% a$prs$task, sum(a$overall$coverage == .75) == 1)
writeLines("changed",file.path(f,"assessor","unexpected"))
bad(assess(f,cmt,tempfile(), token))
null <- score_panel(panels[[6]], transform(x, pip=1))$overall
stopifnot(null$fp == 40, null$fdp == 1, is.na(null$macro_ap))
fit <- susie(B[[1]])
stopifnot(all(is.finite(fit$beta)), all(fit$pip >= 0 & fit$pip <= 1))
stopifnot(nrow(crossfit(B)) == length(ids(B)))
tab <- data.frame(task=rep(1:6,2),mode="a",entry=rep(c("a","b"),each=6),m=c(1:6,2:7))
stopifnot(paired(tab,"a","b","m")$high == -1)
bad(paired(rbind(tab,tab),"a","b","m"))

cohort <- function(id) list(id=id, family=id)
g <- cohort(letters[1:3])
g$y <- setNames(y,g$id)
g$X <- list(matrix(y,3,1,dimnames=list(g$id,"1:3:A:G")))
w <- matrix(1,1,1,dimnames=list("1:3:A:G","one"))
policy <- list(permitted=TRUE,release_audited=TRUE,overlap_reviewed=TRUE,
               baseline_frozen=TRUE,scale_verified=TRUE,alleles_aligned=TRUE,weights=sha(w))
test <- function(g) transfer(cohort("d"),cohort("e"),list(test=g),w,policy)
stopifnot(test(g)$skill == 1)
bad(transfer(cohort("a"),cohort("d"),list(test=g),w,policy))
bad(test(within(g,family[1] <- "d")))
bad(test(within(g,X[[1]] <- X[[1]][3:1,,drop=FALSE])))
bad(test(within(g,colnames(X[[1]]) <- "1:3:G:A")))
policy$release_audited <- FALSE
bad(test(g))
message("Prospective round invariants passed")
