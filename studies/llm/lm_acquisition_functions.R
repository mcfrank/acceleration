## Functions for lm_acquisition.R, kept separate so test_lm_acquisition.R can check them
## on simulated learners whose true slopes are known.

clean_word <- function(x) tolower(trimws(sub("[ ]*\\(.*\\)$", "", x)))

## The paper's four-parameter logistic (paper/build_cache_short.R, four_pl_sc), returning
## the midpoint as well as the scale. x is log10 training words, y is surprisal in nats.
four_pl <- function(x, y) tryCatch(suppressWarnings({
  f <- nls(y ~ lo + (up - lo) / (1 + exp((x - mid) / sc)),
           start = list(up = max(y), lo = min(y), mid = mean(x), sc = 0.5),
           lower = c(up = min(y)-5, lo = min(y)-5, mid = min(x)-3, sc = 1e-3),
           upper = c(up = max(y)+5, lo = max(y)+5, mid = max(x)+3, sc = 50),
           algorithm = "port", control = nls.control(maxiter = 200, warnOnly = TRUE))
  z <- coef(f)
  data.frame(mid = z[["mid"]], sc = z[["sc"]], rng = z[["up"]] - z[["lo"]])
}), error = function(e) data.frame(mid = NA_real_, sc = NA_real_, rng = NA_real_))

## Budget at which y first rises through C, interpolating in log(words). NA if it starts
## above C (acquired before the first budget) or never reaches it.
crossing <- function(words, y, C) {
  o <- order(words); x <- log(words[o]); y <- y[o]
  i <- which(y >= C)[1]
  if (is.na(i) || i == 1) return(NA_real_)
  exp(x[i-1] + (C - y[i-1]) / (y[i] - y[i-1]) * (x[i] - x[i-1]))
}

## b: slope of log(acquisition point) on log(frequency); e: slope of log(exposures) on
## log(acquisition point). Class intercepts, common slope.
slopes <- function(d) {
  d <- transform(d, lD = log(D_50), lp = log(prob)); d$lN <- d$lD + d$lp
  c(b = coef(lm(lD ~ lp + lexical_class, d))[["lp"]],
    e = coef(lm(lN ~ lD + lexical_class, d))[["lD"]])
}
boot_slopes <- function(d, R = 1000) {
  d <- droplevels(as.data.frame(d)); s <- slopes(d)
  bs <- replicate(R, slopes(d[sample(nrow(d), replace = TRUE), ]))
  q <- apply(bs, 1, quantile, c(.025, .975))
  data.frame(n = nrow(d), b = s[["b"]], b_lo = q[1, "b"], b_hi = q[2, "b"],
             e = s[["e"]], e_lo = q[1, "e"], e_hi = q[2, "e"], sd_log_acq = sd(log(d$D_50)))
}
class_slopes <- function(d) do.call(rbind, lapply(split(d, d$lexical_class), function(x) {
  if (nrow(x) < 10) return(NULL)
  m <- summary(lm(log(D_50 * prob) ~ log(D_50), x))$coefficients
  data.frame(lexical_class = x$lexical_class[1], n = nrow(x), e = m[2, 1], se = m[2, 2])
}))

## Reliability of acquisition points. Seeds are split in half at random, f() dates each word
## from each half, and prep() attaches class and frequency. r is the within-class
## correlation of the two halves' log acquisition points. e_corr is the exposure slope with
## var(log D) replaced by the covariance between halves, which seed noise does not inflate.
split_half <- function(d, f, prep, R = 20) {
  sd <- unique(d$seed); within <- function(x, g) x - ave(x, g)
  o <- replicate(R, {
    h <- sample(sd, floor(length(sd) / 2))
    m <- merge(prep(f(d[d$seed %in% h, ])), f(d[!d$seed %in% h, ]), by = "word", suffixes = c("", "_2"))
    x <- within(log(m$D_50), m$lexical_class); y <- within(log(m$D_50_2), m$lexical_class)
    p <- within(log(m$prob), m$lexical_class)
    c(cor(x, y), 1 + (cov(x, p) + cov(y, p)) / 2 / cov(x, y))
  })
  data.frame(r = median(o[1, ]), e_corr = median(o[2, ]))
}
