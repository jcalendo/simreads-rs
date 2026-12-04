# Generate reference values from R itself for the ported R RNG/math routines.
# Usage: Rscript ref_rmath.R OUTDIR
# Values are written with %.17g, which round-trips doubles exactly.
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
f17 <- function(x) sprintf("%.17g", x)
wl <- function(con, ...) writeLines(paste(c(...), collapse = " "), con)

seeds <- c(0L, 1L, 42L, -1L, 123456789L, -2147483647L, 2147483647L, 20261202L)

# 1. set.seed state + runif stream
con <- file(file.path(out, "unif.txt"), "w")
for (s in seeds) {
  set.seed(s)
  st <- .Random.seed
  wl(con, "seed", s, "state", st[-1])
  wl(con, "runif", f17(runif(3000)))
}
close(con)

# 2. rbinom grid; after each batch record one more runif to pin the stream position
con <- file(file.path(out, "rbinom.txt"), "w")
ns <- c(1, 2, 5, 29, 30, 31, 60, 100, 1000, 12345, 1e5, 1e7, 99999999)
ps <- c(1e-9, 1e-4, 0.003, 0.01, 0.1, 0.3, 0.49999, 0.5, 0.50001, 0.7, 0.97, 0.999999)
i <- 0L
for (n in ns) for (p in ps) {
  i <- i + 1L
  set.seed(1000L + i)
  x <- rbinom(400, n, p)
  wl(con, "case", 1000L + i, f17(n), f17(p), "x", x, "next", f17(runif(1)))
}
close(con)

# 3. rmultinom on assorted probability vectors (including zeros and huge K)
con <- file(file.path(out, "rmultinom.txt"), "w")
set.seed(7)
cases <- list()
for (K in c(1, 2, 3, 10, 500, 20000, 250000)) for (size in c(0L, 1L, 37L, 100000L, 10000000L)) {
  pr <- rexp(K)^3
  if (K > 3) pr[sample.int(K, K %/% 4)] <- 0
  cases[[length(cases) + 1]] <- list(K = K, size = size, prob = pr)
}
# Vectors where the long-double division in rmultinom matters: size * pp lands on 30, the
# switch between rbinom's inversion and BTPE algorithms, so dividing in double instead
# (found by a mutation search) picks the other algorithm.
for (cc in list(
  list(64L, c(4.6875e-1, 7.966661832810192e-3, 8.497149812909573e-2, 3.506527737478806e-1, 8.765906629021356e-2)),
  list(240L, c(1.25e-1, 9.590757667127373e-2, 1.7351814190492335e-1, 4.2421285930487745e-2, 1.5989403483682882e-1, 1.792296843344073e-1, 2.2402927632207914e-1)),
  list(64L, c(4.6875e-1, 1.451205179663678e-1, 1.5403809857368933e-1, 2.3209138345994296e-1)),
  list(61L, c(5e-1, 6.909288926462143e-2, 1.255360476287554e-1, 5.8199374871801685e-2, 1.3152721742755547e-1, 4.776742204846798e-3, 1.1086772860241931e-1)),
  list(128L, c(2.34375e-1, 1.7073639434043114e-1, 3.779850977476436e-1, 2.1003340244482033e-1, 6.870105467104899e-3)),
  list(80L, c(3.75e-1, 6.443449890479194e-2, 7.959672403365356e-2, 8.497561909809902e-2, 2.799152673401831e-1, 1.1607789062327245e-1)),
  list(128L, c(2.34375e-1, 2.2127092395146145e-1, 5.08862840217426e-2, 2.698538626449381e-1, 2.2361392938185792e-1)),
  list(240L, c(1.25e-1, 4.707459209767753e-2, 1.6467688989200344e-1, 6.528615974181486e-2, 3.746315172569425e-1, 1.6212564783788333e-1, 6.120519317367846e-2)),
  list(60L, c(5e-1, 1.0799603228793686e-1, 1.5448526879295416e-1, 1.136445458160964e-1, 1.2387415310301252e-1)),
  list(96L, c(3.125e-1, 2.1045822633656847e-1, 3.233783180773099e-1, 1.6232398267673868e-2, 2.448481272406381e-2, 1.1294624459438407e-1)),
  list(240L, c(1.25e-1, 1.9081366307008288e-1, 2.4429008157235094e-1, 3.956825627720877e-1, 4.421369258547857e-2)),
  list(64L, c(4.6875e-1, 1.7200173402999802e-1, 1.478777150625004e-1, 2.113705509075016e-1))))
  cases[[length(cases) + 1]] <- list(K = length(cc[[2]]), size = cc[[1]], prob = cc[[2]])
for (ci in seq_along(cases)) {
  cc <- cases[[ci]]
  set.seed(500L + ci)
  x <- rmultinom(1L, size = cc$size, prob = cc$prob)
  wl(con, "case", 500L + ci, cc$size, "prob", f17(cc$prob))
  wl(con, "x", x, "next", f17(runif(1)))
}
close(con)

# 4. sample.int(n, size, TRUE, prob): both walker (nc > 200) and inversion
con <- file(file.path(out, "sample.txt"), "w")
mk <- list(
  unif = function(n) rep(1, n),
  gam = function(n) exp(dgamma(seq_len(n) + 74, shape = 20.25, scale = 180 / 20.25, log = TRUE)),
  sparse = function(n) { p <- rexp(n); p[seq(1, n, by = 3)] <- 0; p },
  skew = function(n) rexp(n)^6,
  ties = function(n) rep(c(1, 2, 2, 3), length.out = n)
)
for (n in c(1, 2, 5, 100, 200, 201, 202, 250, 426, 1000, 5000)) for (nm in names(mk)) {
  set.seed(99L)
  pr <- mk[[nm]](n)
  if (all(pr == 0)) next
  set.seed(3000L + n)
  x <- sample.int(n, size = 2000, replace = TRUE, prob = pr)
  wl(con, "case", 3000L + n, n, nm, "prob", f17(pr))
  wl(con, "x", x, "next", f17(runif(1)))
}
close(con)

# 5. dgamma(log=TRUE) over shape/scale grids as simReads derives them
con <- file(file.path(out, "dgamma.txt"), "w")
x <- c(seq(1, 2000), 0.5, 1e-300, 1e5, 1e8)
for (mean in c(10, 50, 100, 180, 250, 300)) for (sd in c(1, 5, 10, 20, 40, 50, 60, 72, 80, 100, 150, 180, 200, 300, 500)) {
  alpha <- (mean / sd)^2
  beta <- mean / alpha
  wl(con, "par", f17(mean), f17(sd), f17(alpha), f17(beta), "y", f17(dgamma(x, shape = alpha, scale = beta, log = TRUE)))
}
# mean/sd ratios in (2.5, 2.9]: shape - 1 = (mean/sd)^2 - 1 falls in (5.25, 7.41], which reaches
# stirlerr()'s 13-, 15- and 17-term series (n in (6.6, 7.3], (6.1, 6.6], (5.25, 6.1]). The grid above
# has no such ratio, yet realistic settings (mean 200 / sd 75, mean 270 / sd 100) land there.
set.seed(5)
for (r in c(seq(2.501, 2.9, length.out = 40), runif(20, 2.5, 2.9))) for (mean in c(150, 200, 270)) {
  sd <- mean / r
  alpha <- (mean / sd)^2
  beta <- mean / alpha
  wl(con, "par", f17(mean), f17(sd), f17(alpha), f17(beta), "y", f17(dgamma(x, shape = alpha, scale = beta, log = TRUE)))
}
close(con)

# 6. long-double reductions
con <- file(file.path(out, "vec.txt"), "w")
set.seed(11)
for (k in 1:40) {
  v <- switch(k %% 4 + 1, rexp(1000) * 10^runif(1000, -10, 10), rnorm(5000), exp(rnorm(426, -5, 3)), -rexp(100) * 1e300)
  wl(con, "v", f17(v))
  wl(con, "sum", f17(sum(v)), "mean", f17(mean(v)), "cumsum", f17(cumsum(v)))
}
close(con)
cat("ok\n")

# 7. R_strtod as used by read.delim(colClasses = "numeric"): random decimal strings
set.seed(77)
rd <- function(k) paste(sample(0:9, k, replace = TRUE), collapse = "")
strs <- c(
  vapply(1:60000, function(i) paste0(rd(sample(1:20, 1)), ".", rd(sample(1:25, 1))), ""),
  vapply(1:60000, function(i) sprintf("%.*e", sample(0:20, 1), runif(1) * 10^sample(-40:40, 1)), ""),
  vapply(1:60000, function(i) sprintf("%.17g", rexp(1)^sample(1:6, 1)), ""),
  vapply(1:60000, function(i) format(runif(1) * 10^sample(-20:20, 1), digits = 15), ""),
  vapply(1:20000, function(i) paste0(rd(sample(1:12, 1)), "e", sample(-330:310, 1)), ""),
  as.character(sample.int(1e9, 20000)),
  "8.492659077107216e-16", "1.9716e-12", "0x1A", "0x1.8p3", "0x.8", "-0x10p-2", "  12.5", "12.5  ", "+3", "-0",
  "1e-320", "4.9e-324", "2.5e-324", "1.7976931348623157e308", "1.8e308", "Inf", "-inf", "Infinity", "NaN", ".5", "5.",
  "0.000000000000000000000000000001e-290", "123456789012345678901234567890e-330")
writeLines(strs, file.path(out, "strtod_in.txt"))
x <- read.delim(file.path(out, "strtod_in.txt"), header = FALSE, colClasses = "numeric", quote = "", comment.char = "",
                strip.white = FALSE, na.strings = character(0))[[1]]
writeLines(sprintf("%.17g", x), file.path(out, "strtod_out.txt"))
cat("strtod ok\n")

# 8. type.convert() classes for transcript-name columns (as read.delim types the .faSummary table)
set.seed(88)
pool <- c("TRUE", "T", "F", "FALSE", "true", "True", "1", "-2", "+3", "007", "2147483647", "-2147483648", "99999999999",
          "1.5", ".5", "5.", "1e5", "1E-3", "1e", "1d5", "0x1p3", "0x10", "0x1.8", "0x", "0xg", "Inf", "-inf", "Infinity",
          "NaN", "nan", "NA", "NAN", "NAi", "NA  ", " ", "", "  ", "1i", "2+3i", "1-2i", "i", "3+i", "1e5i", "0x1p3i",
          " 7", "7 ", " 7 ", "\v3", "3\v", "tx1", "ENST00000456328.2", "1 2", "1,5", "-", "+", ".", "e5", "1L", "0b1")
con <- file(file.path(out, "typecvt.txt"), "w")
for (k in 1:20000) {
  x <- sample(pool, sample(1:4, 1), replace = TRUE)
  cl <- class(type.convert(x, as.is = TRUE, na.strings = "NA"))
  writeLines(paste(c(cl, sprintf("%d", nchar(x, type = "bytes")), x), collapse = "\t"), con)
}
close(con)

# 9. numeric fields as the simulation harness reads expression values (ref_sim.R)
bits <- c("1", "2", "0", ".", "5", "e", "E", "-", "+", " ", " ", "x", "p", "N", "A", "a", "n", "I", "f", "i", "\v")
fields <- c(vapply(1:30000, function(i) paste(sample(bits, sample(1:7, 1), replace = TRUE), collapse = ""), ""),
            "1 000", " N A ", "  ", "NAN", "- 2", "NaN", "", "1e 5", "0x 1p3", "nan", "+Inf ", "\v3", "3\v", "NA", "N A N")
ok <- vapply(fields, function(f) {
  con <- textConnection(paste0("id\t", f))
  r <- tryCatch(read.delim(con, header = FALSE, colClasses = c("character", "numeric"), quote = "",
                           na.strings = c("NA", "NaN", ""), comment.char = "")$V2, error = function(e) "ERR")
  if (identical(r, "ERR")) "ERR" else if (is.na(r) && !is.nan(r)) "NA" else sprintf("%.17g", r)
}, "")
writeLines(paste(ok, fields, sep = "\t"), file.path(out, "numfield.txt"))
cat("typecvt/numfield ok\n")

# 10. The same two, with bytes that are not UTF-8 and Unicode white space. In a UTF-8
# locale isBlankString() decodes with mbrtowc and tests iswspace, so invalid bytes stop
# R (where it looks at them) and U+3000 etc. are blank. "ERR" lines carry R's message.
stopifnot(l10n_info()[["UTF-8"]])
b <- function(...) rawToChar(as.raw(c(...)))
mb <- c(b(0xe9), b(0x74, 0x78, 0xe9), b(0xe9, 0x74, 0x78), b(0x31, 0xe9), b(0x20, 0xe9),
        b(0xe3, 0x80, 0x80), b(0x31, 0xe3, 0x80, 0x80), b(0xe3, 0x80, 0x80, 0x31), b(0xe3, 0x80, 0x80, 0xe9),
        b(0xc2, 0xa0), b(0x31, 0xc2, 0xa0), b(0xe2, 0x80, 0x87), b(0x31, 0xe2, 0x80, 0x87), b(0xe1, 0x9a, 0x80),
        b(0xe2, 0x80, 0xa8), b(0xe2, 0x81, 0x9f), b(0x31, 0xe2, 0x80, 0x8a), b(0xef, 0xbb, 0xbf), b(0xc2, 0x85),
        b(0xed, 0xa0, 0x80), b(0xf4, 0x90, 0x80, 0x80), b(0xf8, 0x88, 0x80, 0x80, 0x80), b(0xc0, 0x80),
        b(0xe4, 0xb8), b(0x80), b(0xfe), b(0x31, 0x69, 0xe9), b(0x31, 0x2b, 0xe9), b(0x1c), b(0x31, 0x1f),
        "txé", "中", "1é", "1+2i", "1", "T", "F", "NA", " ", "", "tx1", "2.5", "1i", "0x1p3")
mb <- unique(mb)
set.seed(89)
con <- file(file.path(out, "typecvt_mb.txt"), "wb")
for (k in 1:20000) {
  x <- sample(mb, sample(1:4, 1), replace = TRUE)
  cl <- tryCatch(class(type.convert(x, as.is = TRUE, na.strings = "NA")),
                 error = function(e) paste0("ERR:", conditionMessage(e)))
  writeLines(paste(c(cl, sprintf("%d", nchar(x, type = "bytes")), x), collapse = "\t"), con, useBytes = TRUE)
}
close(con)
# Longer strings, so that R's error message hits its byte budget (Mbrtowc gives
# mbrtowc() at most MB_CUR_MAX bytes, less every byte written) at many positions.
mpieces <- c(letters[1:8], " ", "1", b(0xe9), b(0x80), b(0xfe), b(0xe4, 0xb8, 0xad), b(0xe4, 0xb8),
             b(0xc2, 0xa0), b(0xc2), b(0xe3, 0x80, 0x80), b(0xf0, 0x9f, 0x98, 0x80), b(0xf0, 0x9f),
             b(0xf4, 0x90, 0x80, 0x80), b(0xf8, 0x88, 0x80, 0x80, 0x80), b(0xfc, 0x84, 0x80, 0x80, 0x80, 0x80),
             b(0xc0, 0x80), b(0xe0, 0x80, 0x80), b(0xe0, 0x80), b(0xed, 0xa0, 0x80), b(0xed, 0xa0), b(0xe0, 0xa0, 0x80))
set.seed(91)
con <- file(file.path(out, "typecvt_mbmsg.txt"), "wb")
for (k in 1:20000) {
  x <- paste(sample(mpieces, sample(3:12, 1), replace = TRUE), collapse = "")
  x <- c(x, sample(c("a", "1", "T"), 1))
  cl <- tryCatch(class(type.convert(x, as.is = TRUE, na.strings = "NA")),
                 error = function(e) paste0("ERR:", conditionMessage(e)))
  writeLines(paste(c(cl, sprintf("%d", nchar(x, type = "bytes")), x), collapse = "\t"), con, useBytes = TRUE)
}
close(con)
mbits <- c(rep(c("1", "2", ".", "e", "-", " "), 4), "i", "N", "A", "\v", "\f",
           rep(c(b(0xe3, 0x80, 0x80), b(0xe1, 0x9a, 0x80), b(0xe2, 0x80, 0xa9), b(0xe2, 0x80, 0x8a)), 2),
           b(0xc2, 0xa0), b(0xe9), b(0x85), b(0x1c), b(0xe2, 0x80, 0x87), b(0xe4, 0xb8), "é")
set.seed(90)
mfields <- unique(vapply(1:8000, function(i) paste(sample(mbits, sample(1:5, 1), replace = TRUE), collapse = ""), ""))
tf <- tempfile()
mok <- vapply(mfields, function(f) {
  writeBin(charToRaw(paste0("id\t", f, "\n")), tf)
  r <- tryCatch(read.delim(tf, header = FALSE, colClasses = c("character", "numeric"), quote = "",
                           na.strings = c("NA", "NaN", ""), comment.char = "")$V2, error = function(e) "ERR")
  if (identical(r, "ERR")) "ERR" else if (is.na(r) && !is.nan(r)) "NA" else sprintf("%.17g", r)
}, "")
con <- file(file.path(out, "numfield_mb.txt"), "wb")
writeLines(paste(mok, mfields, sep = "\t"), con, useBytes = TRUE)
close(con)
cat("typecvt_mb/numfield_mb ok\n")

# 11. Numbers as simReads() gets them from R code: as.numeric() of the text simreads gets on
# its command line (the same double as the literal in R code; checked below). Decimals with
# many digits, exponents, hex and the special values.
set.seed(92)
n <- 100000
digits <- function(k) vapply(k, function(m) paste(sample(0:9, m, TRUE), collapse = ""), "")
lits <- c(paste0(sample(0:5000, n, TRUE), ".", digits(sample(1:16, n, TRUE))),
          paste0(digits(sample(1:20, 20000, TRUE)), "e", sample(-12:12, 20000, TRUE)),
          paste0(".", digits(sample(1:20, 10000, TRUE))),
          "1e5", "1e+05", "-0", "0x1p4", "0x1A", "Inf", "-Inf", "inf", "Infinity", "NaN", "1e-320", "1.8e308",
          "180", "40", "75", "100000", "0.5", "99.5", "74.5", "100000000.4")
v <- as.numeric(lits)
stopifnot(identical(v[1:1000], vapply(lits[1:1000], function(t) eval(parse(text = t)), 0, USE.NAMES = FALSE)))
writeLines(paste(sprintf("%.17g", v), lits, sep = "\t"), file.path(out, "literal.txt"))
cat("literal ok\n")
