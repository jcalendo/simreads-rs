# Reference: run Rsubread's own C summary routine (the one behind scanFasta())
# and keep its .faSummary file, so it can be compared byte-for-byte.
# Usage: Rscript ref_scan.R FASTA SIMPLIFY(0|1) OUTPREFIX
suppressPackageStartupMessages(library(Rsubread))
a <- commandArgs(trailingOnly = TRUE)
fa <- normalizePath(a[1], mustWork = TRUE)
simplify <- a[2] == "1"
prefix <- a[3]
sp <- Rsubread:::.R_param_splitor
cmd <- paste("RscanFasta", "--summarizeFasta", "--transcriptFasta", fa, "--outputPrefix", prefix, sep = sp)
cmd <- paste(cmd, "--quiet", sep = sp)
if (simplify) cmd <- paste(cmd, "--simpleTranscriptId", sep = sp)
n <- length(unlist(strsplit(cmd, sp)))
invisible(.C("R_generate_random_RNAseq_reads", as.integer(n), as.character(cmd), PACKAGE = "Rsubread"))
# Also confirm that this equals what scanFasta() itself returns (data.frame read of the same file).
if (file.exists(paste0(prefix, ".faSummary"))) {
  tab <- read.delim(paste0(prefix, ".faSummary"), stringsAsFactors = FALSE, header = TRUE)
  sf <- tryCatch(scanFasta(fa, simplify, quiet = TRUE), error = function(e) NULL)
  if (!is.null(sf) && !identical(sf, tab)) cat("NOTE: scanFasta() differs from raw file read\n")
}
