## Checks lm_acquisition_functions.R against simulated learners with known slopes.
##   Rscript studies/llm/test_lm_acquisition.R
suppressPackageStartupMessages(library(here))
source(here("studies", "llm", "lm_acquisition_functions.R")); set.seed(1)
near <- function(x, y, tol) stopifnot(abs(x - y) < tol)

## an accumulator: kappa * log(D) = difficulty - log(p), with frequency-independent difficulty
sim <- function(kappa, n = 4000, sd_p = 1.4, sd_d = 1.4) {
  lp <- rnorm(n, -9, sd_p); d <- rnorm(n, 12, sd_d)
  data.frame(prob = exp(lp), D_50 = exp((d - lp) / kappa),
             lexical_class = factor(sample(c("a", "b"), n, TRUE)))
}
s1 <- slopes(sim(1)); near(s1[["b"]], -1, .06); near(s1[["e"]], .5, .06)          # pure: e = 1 - r^2 >= 0
s12 <- slopes(sim(12)); near(s12[["b"]], -1/12, .01); near(s12[["e"]], 1 - 12/2, .4) # accelerating: e < 0

## four_pl recovers a known midpoint and scale on the paper's 18 budgets
x <- log10(c(.5,.75,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5,6,7,8,12,16,24) * 1e6)
f <- four_pl(x, 3 + 6 / (1 + exp((x - 6.4) / .3)) + rnorm(18, 0, .01))
near(f$mid, 6.4, .1); near(f$sc, .3, .06)

near(crossing(c(1, 10, 100), c(0, 1, 3), 2), 10^1.5, 1e-6)
stopifnot(is.na(crossing(c(1, 10), c(2, 3), 1)), is.na(crossing(c(1, 10), c(0, 1), 5)))
stopifnot(clean_word("chicken (animal)") == "chicken", clean_word("TV") == "tv")
## seed noise pulls the raw exposure slope toward +1; e_corr recovers the noiseless slope
truth <- sim(12); truth$word <- as.character(seq_len(nrow(truth)))
noisy <- do.call(rbind, lapply(1:10, function(s)
  data.frame(seed = s, word = truth$word, l = log(truth$D_50) + rnorm(nrow(truth), 0, .4))))
f_mean <- function(d) { a <- aggregate(l ~ word, d, mean); data.frame(word = a$word, D_50 = exp(a$l)) }
prep <- function(a) merge(a, truth[c("word", "prob", "lexical_class")], by = "word")
e0 <- slopes(truth)[["e"]]; raw <- slopes(prep(f_mean(noisy)))[["e"]]
near(split_half(noisy, f_mean, prep)$e_corr, e0, .5); stopifnot(raw > e0 + 1)

cat("all checks passed\n")
