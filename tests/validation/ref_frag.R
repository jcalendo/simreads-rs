# Reference outputs of Rsubread:::.simFragments() for the fragment-simulation port.
# Usage: Rscript ref_frag.R OUTDIR
suppressPackageStartupMessages(library(Rsubread))
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
f17 <- function(x) sprintf("%.17g", x)
wl <- function(con, ...) writeLines(paste(c(...), collapse = " "), con)

con <- file(file.path(out, "frag.txt"), "w")
mkcase <- function(id, lens, expr, lib, mn, mx, mean, sd) {
  set.seed(id)
  sf <- Rsubread:::.simFragments(lens, expr, lib, mn, mx, mean, sd)
  nxt <- runif(1)
  wl(con, "case", id, lib, mn, mx, f17(mean), f17(sd))
  wl(con, "len", lens)
  wl(con, "expr", f17(expr))
  wl(con, "nfrag", sf$n.fragments)
  rp <- sf$read.positions
  wl(con, "tx", rp[, 1])
  wl(con, "fl", rp[, 2])
  wl(con, "st", rp[, 3])
  wl(con, "next", f17(nxt))
}
set.seed(1)
# realistic-ish length mixture including many short transcripts near the limits
L1 <- c(sample(60:520, 300, replace = TRUE), sample(500:8000, 300, replace = TRUE), 75, 76, 74, 499, 500, 501)
E1 <- rexp(length(L1))^2; E1[sample.int(length(L1), 80)] <- 0
id <- 0L
for (par in list(c(75, 500, 180, 40), c(100, 400, 250, 60), c(50, 600, 150, 80), c(75, 500, 180, 10),
                 c(75, 300, 120, 120), c(30, 2000, 300, 200), c(75, 75, 180, 40), c(150, 151, 150, 2))) {
  for (lib in c(1L, 1000L, 100000L)) {
    id <- id + 1L
    mkcase(id, L1, E1, lib, par[1], par[2], par[3], par[4])
  }
}
# all-short transcripts (every fragment hits the redraw loop), integer expression
L2 <- sample(75:200, 50, replace = TRUE); E2 <- rep(1L, 50)
mkcase(100L, L2, E2, 50000L, 75L, 500L, 180, 40)
# one transcript only
mkcase(101L, 1000L, 5, 10000L, 75L, 500L, 180, 40)
# heavy-tailed expression across 20000 transcripts
L3 <- sample(80:30000, 20000, replace = TRUE); E3 <- rexp(20000)^4
mkcase(102L, L3, E3, 200000L, 75L, 500L, 180, 40)
close(con)
cat("ok\n")
