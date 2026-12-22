# Reference output of WaveletComp (GPL-2, not a dependency of dissect), for
# the tests of compute_cwt(). Run from the root of DISSeCT-imu-R, with
# WaveletComp installed:
#
#   Rscript dev/make_wavelet_reference.R
#
# Writes tests/testthat/fixtures/wavelet_reference.json: a synthetic signal
# (1500 samples at 300 Hz) and the Power and Period of
# WaveletComp::analyze.wavelet() with the settings of the article, every
# 5th sample.
set.seed(1)
n <- 1500
t <- (seq_len(n) - 1) / 300
x <- cumsum(rnorm(n)) / 5 + sin(2 * pi * 7 * t) + 0.5 * sin(2 * pi * 15 * t) * (t > 2.5)
wc <- WaveletComp::analyze.wavelet(data.frame(x = x), "x", dt = 1 / 300, dj = 1 / 20,
                                   lowerPeriod = 1 / 20, upperPeriod = 1 / 2.5,
                                   loess.span = 0, make.pval = FALSE, verbose = FALSE)
keep <- seq(1, n, by = 5)
ref <- list(x = x, keep = keep, period = wc$Period,
            power = lapply(keep, function(i) signif(wc$Power[, i], 17)),
            WaveletComp = as.character(utils::packageVersion("WaveletComp")))
writeLines(jsonlite::toJSON(ref, digits = NA, auto_unbox = TRUE),
           "tests/testthat/fixtures/wavelet_reference.json")
