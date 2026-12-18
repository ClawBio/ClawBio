# Capture R coloc.abf reference numbers for two quantitative traits measured on
# UNEQUAL variant sets with no sdY supplied, for
# tests/fixtures/unequal_sets_sdy/r_reference.json.
#
# coloc.abf estimates an unsupplied sdY from each dataset as it is handed in
# (sdY.est over that dataset's varbeta, MAF and N), and only then merges the two
# on their shared variants. The other capture scripts supply sdY, so they do not
# reach this path.
#
# Inputs: fixtures/unequal_sets_sdy/trait{1,2}.tsv, written by make_inputs.py
# there, plus the review's three-variant example inlined below.
#
# As with capture_r_reference.R, the GPL R package is never installed, imported
# or vendored into this repository, and this script is NOT run by the test
# suite. Run it in an environment of your own; it prints the fixture as JSON.
#
#   Rscript capture_r_reference_unequal_sets.R   # needs coloc 5.2.3: remotes::install_version("coloc", "5.2.3")
#
# Run from this tests/ directory. Captured with R 4.6.1 and coloc 5.2.3.

suppressMessages(library(coloc))
f <- "fixtures/unequal_sets_sdy/"
ds <- function(x) list(beta = x$beta, varbeta = x$se^2, snp = x$variant_id,
                       MAF = pmin(x$eaf, 1 - x$eaf), N = x$n, type = "quant")
t1 <- ds(read.delim(paste0(f, "trait1.tsv")))
t2 <- ds(read.delim(paste0(f, "trait2.tsv")))
sdy <- function(d) suppressWarnings(coloc:::sdY.est(d$varbeta, d$MAF, d$N))
invisible(capture.output(r <- suppressWarnings(suppressMessages(coloc.abf(t1, t2)))))
pp <- r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")]
cat(sprintf('{"coloc_version": "%s", "nsnps": %d,\n "sdY": {"trait1": %.17g, "trait2": %.17g},\n',
            packageVersion("coloc"), as.integer(r$summary["nsnps"]), sdy(t1), sdy(t2)))
cat(sprintf(' "pp": {"PP.H0": %.17g, "PP.H1": %.17g, "PP.H2": %.17g, "PP.H3": %.17g, "PP.H4": %.17g},\n',
            pp[1], pp[2], pp[3], pp[4], pp[5]))

# The review's example: trait 1 has three variants, EAF 0.3, N 1000 and no sdY;
# trait 2 has two of them and sdY 1. Both chr1 A/G, default priors.
a <- list(beta = c(0.056, 0, 0), varbeta = c(0.02, 0.02, 0.005)^2, snp = c("s1", "s2", "s3"),
          MAF = rep(0.3, 3), N = 1000, type = "quant")
b <- list(beta = c(0.18, 0), varbeta = c(0.025, 0.025)^2, snp = c("s1", "s2"), sdY = 1,
          type = "quant")
invisible(capture.output(rr <- suppressWarnings(suppressMessages(coloc.abf(a, b)))))
cat(sprintf(' "review_example": {"sdY_trait1": %.17g, "PP.H4": %.17g}}\n',
            sdy(a), rr$summary["PP.H4.abf"]))
