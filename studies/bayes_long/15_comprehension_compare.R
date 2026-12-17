## 15_comprehension_compare.R -- comprehension against production on the same forms
## (paper/REVISION_PLAN.md, A2; bundles from 00d_comprehension_bundles.R).
##
## 1. kappa for every comp_* fit, with convergence checks.
## 2. M2 against M0 (is kappa > 1 supported?), and the birth clock against the 6-month clock.
## 3. kappa/beta for nouns, where beta is the slope of word easiness on log frequency. A noisier
##    report shrinks kappa and beta together, so kappa/beta tells real differences from noise.
##    English and Norwegian only (no Japanese frequency list). The 90% interval resamples words.
## 4. Scatter: how far a form falls from the child's own growth line, as a percentage of age.
##    Dividing by kappa makes the two measures comparable.
## 5. Average proportion of words by age, observed and as fitted by M2 and M0.
##
## Usage:  Rscript studies/bayes_long/15_comprehension_compare.R [summaries_dir]
## Writes paper/cache/si_comprehension.rds (tbl-comprehension and fig-comprehension in the SI).
## Needs the bundles from 00d_comprehension_bundles.R and fits/norwegian_word_freq.rds from
## standard_model_2.

suppressPackageStartupMessages({library(wordbankr); library(dplyr); library(readr); library(loo); library(here)})
DIR <- commandArgs(trailingOnly = TRUE); DIR <- if (length(DIR)) DIR[1] else here("fits", "bayes_long_refits", "summaries")
src <- readLines(here("studies", "bayes_long", "00_prepare_bundles.R"))   # WB_VERSION, harmonize_items
eval(parse(text = src[1:(grep("^## ---- run:", src)[1] - 1)]))
source(here("studies", "llm", "lm_acquisition_functions.R"))              # clean_word
paper_src <- parse(here("paper", "build_cache_short.R"), keep.source = FALSE)   # kappa_pop_ci
for (e in paper_src) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("kappa_pop_ci"))) eval(e)
set.seed(20261216)
rd <- function(tag, what) readRDS(file.path(DIR, paste0(tag, ".", what, ".rds")))
rd_items <- function(tag) read.csv(file.path(DIR, paste0(tag, "_psi.csv")))$item
have <- function(tag, what = "summary") file.exists(file.path(DIR, paste0(tag, ".", what, ".rds")))

## ---- 1. kappa -------------------------------------------------------------------
tags <- sub("\\.summary\\.rds$", "", list.files(DIR, "^comp_.*_m[23]\\.summary\\.rds$"))
kap <- bind_rows(lapply(tags, function(g) {
  s <- as.data.frame(rd(g, "summary")); d <- rd(g, "diag"); k <- s[s$variable == "kappa_pop", ]
  if (grepl("_m3$", g)) {   # population interval: includes which children were sampled
    dr <- as.data.frame(rd(g, "draws")); n <- nrow(read.csv(file.path(DIR, paste0(g, "_child.csv"))))
    k[c("q5", "q95")] <- kappa_pop_ci(dr$kappa_pop, dr$sigma_b, n)
  }
  data.frame(fit = sub("_[up]_(m[23])$", " \\1", sub("^comp_", "", g)), measure = sub(".*_([up])_m[23]$", "\\1", g),
             kappa = sprintf("%.1f [%.1f, %.1f]", k$mean, k$q5, k$q95), est = k$mean, lo = k$q5, hi = k$q95, rhat = max(s$rhat),
             ess = min(s$ess_bulk), divergent = sum(unlist(d$num_divergent)))
}))
both <- full_join(filter(kap, measure == "u"), filter(kap, measure == "p"), by = "fit", suffix = c("_u", "_p"))
print(transmute(both, fit, understood = kappa_u, produced = kappa_p, ratio = round(est_u / est_p, 2)), row.names = FALSE)
cat(sprintf("worst R-hat %.3f, lowest ESS %.0f, divergences %d\n", max(kap$rhat), min(kap$ess), sum(kap$divergent)))

## ---- 2. model comparison ----------------------------------------------------------
elpd <- function(tag) {l <- rd(tag, "loo"); if (!inherits(l, "loo")) l <- l$loo; l$pointwise[, "elpd_loo"]}
gain <- function(a, b, label) if (have(a, "loo") && have(b, "loo")) {
  e <- elpd(a) - elpd(b); cat(sprintf("%-42s %7.0f (SE %.0f)\n", label, sum(e), sqrt(length(e)) * sd(e)))
}
for (d in c("thal", "norwegian", "japanese")) for (m in c("u", "p")) {
  g <- paste0("comp_", d, "_", m, "_m")
  gain(paste0(g, 2), paste0(g, 0), paste(d, m, "M2 over M0"))
  gain(paste0(g, 2), sprintf("comp_%s_clock6_%s_m2", d, m), paste(d, m, "birth clock over 6-month clock"))
}

## ---- 3. kappa/beta, nouns -----------------------------------------------------------
freq <- list(thal = readRDS(here("fits", "english_word_freq.rds")),
             norwegian = readRDS(here("..", "standard_model_2", "fits", "norwegian_word_freq.rds")))
## Committed word list, with the uni_lemma labels of the Wordbank release the bundles were built from
## (v2.0; later releases relabel boots, rain and tv). Every bundle item must be found in it.
WG_ITEMS <- readRDS(here("paper", "cache", "wordbank_items_wg.rds"))
ratio <- list()
for (d in names(freq)) {
  g <- paste0("comp_", d, "_", c(u = "u", p = "p"), "_m2"); names(g) <- c("u", "p")
  if (!all(have(g))) {cat(d, ": waiting for fits\n"); next}
  it <- filter(WG_ITEMS, language == UNITS$language[UNITS$slug == d]) |> mutate(form_type = "WG") |> harmonize_items() |>
    (\(h) {stopifnot(all(rd_items(g["u"]) %in% h$item)); h})() |> filter(lexical_category == "nouns") |> transmute(item, w = clean_word(item_definition)) |> distinct(item, .keep_all = TRUE)
  w <- lapply(g, function(x) read_csv(file.path(DIR, paste0(x, "_psi.csv")), show_col_types = FALSE) |> select(item, delta_j))
  x <- inner_join(w$u, w$p, by = "item", suffix = c("_u", "_p")) |> inner_join(it, by = "item") |>
    inner_join(transmute(freq[[d]], w = tolower(w), lp = log(prob)), by = "w")
  k <- sapply(g, function(x) {s <- as.data.frame(rd(x, "summary")); s$mean[s$variable == "kappa_pop"]})
  slope <- function(x) c(u = -cov(x$delta_j_u, x$lp), p = -cov(x$delta_j_p, x$lp)) / var(x$lp)
  b <- slope(x); r <- k / b
  bs <- replicate(4000, {y <- k / slope(x[sample(nrow(x), replace = TRUE), ]); c(y, y[["u"]] / y[["p"]])})
  q <- apply(bs, 1, quantile, c(.05, .95))
  cat(sprintf("%s, %d nouns: understood beta %.2f (R2 %.2f), kappa/beta %.1f [%.1f, %.1f]; produced beta %.2f (R2 %.2f), kappa/beta %.1f [%.1f, %.1f]; ratio %.2f [%.2f, %.2f]\n",
              d, nrow(x), b["u"], cor(x$delta_j_u, x$lp)^2, r["u"], q[1, 1], q[2, 1],
              b["p"], cor(x$delta_j_p, x$lp)^2, r["p"], q[1, 2], q[2, 2], r["u"] / r["p"], q[1, 3], q[2, 3]))
  ratio[[d]] <- data.frame(dataset = d, n_nouns = nrow(x), measure = c("u", "p"), est = unname(r), lo = q[1, 1:2], hi = q[2, 1:2],
                           rel = unname(r["u"] / r["p"]), rel_lo = q[1, 3], rel_hi = q[2, 3], row.names = NULL)
}

## ---- 4. scatter around each child's own line ----------------------------------------
BUN <- here("fits", "bayes_long_comp")
bundle <- function(d, m) readRDS(file.path(BUN, sprintf("bundle_comp_%s_%s.rds", d, m)))$stan_data
diffs  <- function(g) read.csv(file.path(DIR, paste0(g, "_psi.csv")))$delta_j
## Warm's weighted likelihood ability, finite even for a form with no words
ability <- function(y, delta) uniroot(function(t) {
  p <- plogis(t - delta); w <- p * (1 - p)
  sum(y) - sum(p) + sum(w * (1 - 2 * p)) / (2 * sum(w))
}, range(delta) + c(-8, 8))$root
## residual SD around one line per child in log age, over the common slope: a proportion of age
scatter <- function(ch, x, th) {
  one <- t(sapply(split(seq_along(ch), ch), function(i) {
    dx <- x[i] - mean(x[i]); dy <- th[i] - mean(th[i]); b <- sum(dx * dy) / sum(dx^2)
    c(rss = sum((dy - b * dx)^2), df = length(i) - 2, sxy = sum(dx * dy), sxx = sum(dx^2))
  }))
  function(i = seq_len(nrow(one))) {s <- colSums(one[i, ]); sqrt(s[["rss"]] / s[["df"]]) / (s[["sxy"]] / s[["sxx"]])}
}
noise <- bind_rows(lapply(c("norwegian_a3", "japanese_a3"), function(d) {
  f <- lapply(c(u = "u", p = "p"), function(m) {
    sd <- bundle(d, m); delta <- diffs(sprintf("comp_%s_%s_m3", d, m))
    th <- sapply(split(seq_len(sd$N), factor(sd$aa, seq_len(sd$A))), function(i) ability(sd$y[i], delta[sd$jj[i]]))
    scatter(sd$admin_to_child, log(sd$admin_age), th)
  })
  n <- bundle(d, "u")$I
  bs <- replicate(4000, {i <- sample(n, replace = TRUE); c(f$u(i), f$p(i))})
  q <- function(z) unname(quantile(z, c(.05, .95)))
  data.frame(dataset = d, u = f$u(), u_lo = q(bs[1, ])[1], u_hi = q(bs[1, ])[2], p = f$p(), p_lo = q(bs[2, ])[1], p_hi = q(bs[2, ])[2],
             diff = f$u() - f$p(), diff_lo = q(bs[1, ] - bs[2, ])[1], diff_hi = q(bs[1, ] - bs[2, ])[2])
}))
cat("\nscatter of forms around the child's own line, % of age (90% interval over children)\n")
print(mutate(noise, across(-dataset, ~ round(100 * .x, 1))), row.names = FALSE)

## ---- 5. average proportion by age, observed and fitted --------------------------------
curves <- bind_rows(lapply(c("thal", "norwegian", "japanese"), function(d) bind_rows(lapply(c("u", "p"), function(m) {
  sd <- bundle(d, m); g <- sprintf("comp_%s_%s_m", d, m); val <- function(k, v) {s <- as.data.frame(rd(paste0(g, k), "summary")); s$mean[s$variable == v]}
  lt <- log(sd$admin_age / sd$a0); xi <- read.csv(file.path(DIR, paste0(g, "2_child.csv")))$xi_median
  stopifnot(length(xi) == sd$I)
  fit <- function(th, delta) as.numeric(tapply(plogis(th[sd$aa] - delta[sd$jj]), sd$aa, mean))
  data.frame(dataset = d, measure = m, age = round(sd$admin_age), obs = as.numeric(tapply(sd$y, sd$aa, mean)),
             M2 = fit(xi[sd$admin_to_child] + sd$log_H + val(2, "kappa_pop") * lt, diffs(paste0(g, 2))),
             M0 = fit(val(0, "mu_xi") + sd$log_H + lt, diffs(paste0(g, 0)))) |>
    summarise(n = n(), across(c(obs, M2, M0), mean), .by = c(dataset, measure, age)) |> arrange(age)
}))))
print(mutate(curves, across(c(obs, M2, M0), ~ round(.x, 3))), row.names = FALSE)

size <- bind_rows(lapply(sub("_u$", "", sub("^bundle_comp_(.*)[.]rds$", "\\1", list.files(BUN, "_u[.]rds$"))), function(d) {
  sd <- bundle(d, "u"); data.frame(dataset = d, children = sd$I, forms = sd$A, items = sd$J, age_min = min(sd$admin_age), age_max = max(sd$admin_age))
}))
saveRDS(list(kappa = kap, ratio = bind_rows(ratio), noise = noise, curves = curves, size = size),
        here("paper", "cache", "si_comprehension.rds"))
cat("wrote paper/cache/si_comprehension.rds\n")
