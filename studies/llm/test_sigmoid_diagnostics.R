## Checks sigmoid_diagnostics_functions.R on curves with known answers.
##   Rscript studies/llm/test_sigmoid_diagnostics.R
suppressPackageStartupMessages(library(here))
source(here("studies", "llm", "sigmoid_diagnostics_functions.R")); set.seed(1)
near <- function(x, y, tol) stopifnot(abs(x - y) < tol)
x <- log10(c(.5,.75,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5,6,7,8,12,16,24) * 1e6)

## a full logistic: recovered, essentially all observed, preferred to a power law
y <- curve4(x, 9, 3, 6.5, .1) + rnorm(18, 0, .02); p <- fit4(x, y); d <- diagnose(x, y, p)
near(p$up, 9, .1); near(p$lo, 3, .1); near(p$mid, 6.5, .02); near(p$sc, .1, .02)
stopifnot(kept(p), d$r2 > .99, d$seen > .98, d$mid_in, d$d_aicc > 10)

## a power law: the logistic still fits closely, but it is extrapolating and AICc says so
y <- 2 + 4 * (10^x / 5e5)^-.4 + rnorm(18, 0, .02); p <- fit4(x, y); d <- diagnose(x, y, p)
stopifnot(d$r2 > .98, d$seen < .7, d$d_aicc < 0)

## fixing the upper asymptote at its true value recovers the scale from half a curve
y <- curve4(x, 11, 3, 5.7, .4) + rnorm(18, 0, .02); p <- fit4(x, y, up = 11)
near(p$up, 11, 1e-9); near(p$sc, .4, .05)

## share observed: a curve cut at its midpoint shows half its drop
near(diagnose(seq(6, 9, .1), curve4(seq(6, 9, .1), 9, 3, 6, .2), list(up = 9, lo = 3, mid = 6, sc = .2))$seen, .5, 1e-3)
near(aicc(18, 18, 3), 2*4 + 2*4*5/13, 1e-9)
stopifnot(!kept(data.frame(up = 5, lo = 4.5, mid = 6, sc = .3)), !kept(data.frame(up = NA, lo = NA, mid = NA, sc = NA)))
cat("all checks passed\n")
