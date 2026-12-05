# Reference run of Rsubread::simReads() for the differential test.
# Usage: Rscript ref_sim.R key=value ...
#   fasta, expr (TSV: id<TAB>level), prefix, seed, lib, rl, truth(0/1), err(0/1),
#   qref (path or ""), pe(0/1), min, max, mean, sd, simplify(0/1), ss(0/1/2)
suppressPackageStartupMessages(library(Rsubread))
kv <- commandArgs(trailingOnly = TRUE)
a <- setNames(sub("^[^=]*=", "", kv, useBytes = TRUE), sub("=.*$", "", kv, useBytes = TRUE))
num <- function(k) as.numeric(a[[k]])
flag <- function(k) a[[k]] == "1"
simplify <- flag("simplify")
# Transcript order and names, as simReads sees them (scanFasta also draws from the RNG,
# which is harmless here because set.seed() follows).
# If scanFasta() fails here, carry on: simReads() calls it again, after checking the
# levels and the other arguments, and the error must come in simReads()'s order.
meta <- tryCatch(scanFasta(a[["fasta"]], simplify, quiet = TRUE), error = function(e) NULL)
tab <- read.delim(a[["expr"]], header = FALSE, colClasses = c("character", "numeric"),
                  quote = "", na.strings = c("NA", "NaN", ""), comment.char = "")
i <- if (is.null(meta)) NA else match(meta$TranscriptID, tab[[1]])
if (anyNA(i)) {
  # scanFasta() mangled names (a quote, a tab, a line break...): give the levels in file
  # order, so that simReads() itself shows what it does with them.
  cat("NOTE: names from scanFasta() not in the expression table; levels in file order\n")
  expr <- tab[[2]]
} else expr <- tab[[2]][i]
qref <- if (nzchar(a[["qref"]])) a[["qref"]] else NULL
set.seed(as.integer(a[["seed"]]))
res <- simReads(a[["fasta"]], expr, a[["prefix"]], library.size = num("lib"), read.length = num("rl"),
                truth.in.read.names = flag("truth"), simulate.sequencing.error = flag("err"),
                quality.reference = qref, paired.end = flag("pe"),
                fragment.length.min = num("min"), fragment.length.max = num("max"),
                fragment.length.mean = num("mean"), fragment.length.sd = num("sd"),
                simplify.transcript.names = simplify, strandSpecific = num("ss"))
write.table(res, paste0(a[["prefix"]], ".counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
