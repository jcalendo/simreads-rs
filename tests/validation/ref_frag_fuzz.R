# Random cases for Rsubread:::.simFragments(), for the fragment-simulation port: wide
# parameter ranges, 1 to 100,000 transcripts, lengths 1 to 10,000, expression levels that
# are log-normal, sparse, tied, subnormal or huge. Seeded: the same file every run.
# Usage: Rscript ref_frag_fuzz.R OUTDIR [N=1500] [SEED=20261204]
# Writes frag_fuzz.txt: per case "case", "len", "expr" lines, then either the result
# ("nfrag", "tx", "fl", "st", "next" as in ref_frag.R) or "err <R's message>".
suppressPackageStartupMessages(library(Rsubread))
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
N <- if (length(a) >= 2) as.integer(a[2]) else 1500L
seed0 <- if (length(a) >= 3) as.integer(a[3]) else 20261204L
dir.create(out, showWarnings = FALSE, recursive = TRUE)
f17 <- function(x) sprintf("%.17g", x)
wl <- function(con, ...) writeLines(paste(c(...), collapse = " "), con)
pick <- function(x) x[sample.int(length(x), 1)]

con <- file(file.path(out, "frag_fuzz.txt"), "w")
n_ok <- 0L; n_err <- 0L
for (ci in seq_len(N)) {
  set.seed(seed0 + ci)
  K <- pick(c(1, 1, 2, 3, 5, 10, 50, 200, 1000, 5000, if (ci %% 50 == 0) 100000))
  mn <- pick(c(1L, 2L, 30L, 50L, 75L, 75L, 100L, 150L, 300L))
  mx <- mn + pick(c(0L, 1L, 2L, 5L, 100L, 425L, 425L, 1000L, 5000L))
  mean <- pick(c(180, 180, runif(1, 1, 3000), mn, mx, (mn + mx) / 2, 1, 1e4))
  # sd far below mean overflows exp(dgamma - mean) (R stops with "NA in probability
  # vector"); keep such cases, but rarer
  sd <- if (runif(1) < 0.1) pick(c(1, 0.5, 1e-6, exp(runif(1, log(0.01), log(3000))))) else
    pick(c(40, mean / 4, mean / 2, mean, 2 * mean, exp(runif(1, log(mean / 6), log(3000)))))
  lens <- switch(pick(1:4),
    sample.int(10000L, K, replace = TRUE),
    pmax(1L, mn + sample(-5:5, K, replace = TRUE)),
    rep(pick(c(1L, mn, mx, 2L * mx)), K),
    c(sample(1:200, K, replace = TRUE)))
  expr <- switch(pick(c(1, 1, 2, 2, 3, 3, 6, 6, 4, 5)),
    rlnorm(K, 0, 2),
    { e <- rexp(K); e[sample.int(K, K %/% 2)] <- 0; e },
    rep(1, K),
    rep(5e-324, K) * sample(1:3, K, replace = TRUE),
    rlnorm(K, 0, 1) * 1e300,
    sample(c(0, 1, 2), K, replace = TRUE))
  lib <- pick(c(1L, 2L, 10L, 1000L, 10000L, 100000L))
  wl(con, "case", seed0 + ci, lib, mn, mx, f17(mean), f17(sd))
  wl(con, "len", lens)
  wl(con, "expr", f17(expr))
  set.seed(seed0 + ci)
  sf <- tryCatch(Rsubread:::.simFragments(lens, expr, lib, mn, mx, mean, sd),
                 error = function(e) e)
  if (inherits(sf, "condition")) {
    wl(con, "err", gsub("[\r\n]+", " ", conditionMessage(sf)))
    n_err <- n_err + 1L
    next
  }
  nxt <- runif(1)
  wl(con, "nfrag", sf$n.fragments)
  rp <- sf$read.positions
  wl(con, "tx", rp[, 1])
  wl(con, "fl", rp[, 2])
  wl(con, "st", rp[, 3])
  wl(con, "next", f17(nxt))
  n_ok <- n_ok + 1L
}
close(con)
cat(sprintf("frag_fuzz: %d cases, %d where R stops\n", n_ok + n_err, n_err))
