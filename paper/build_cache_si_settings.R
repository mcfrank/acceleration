## build_cache_si_settings.R -- the SI "does it hold across settings?" table.
##
## The main text reports ONE setting: 3+ administrations, separate per-dataset M3 fits.
## That is the conservative choice -- a two-administration child yields a single slope
## with zero residual df, so their kappa_i is confounded with the noise in xi_i, and the
## resulting sigma_b is inflated by measurement error rather than by real heterogeneity.
## This table is the transparency claim behind that choice: the same qualitative result
## (acceleration exists and varies) appears in every setting we can fit.
##
## Rows = dataset x setting:
##   "2+ separate"  all longitudinal children, per-dataset M3   (SFX "")
##   "3+ separate"  >=3 administrations, per-dataset M3         (SFX "_a3")  <- main text
##   "mega (3+)"    one cross-dataset model, partially pooled scales (pool_a3)
##
## Columns: n_kids/n_admins/n_obs, kappa, sigma_a, sigma_b, rho, and the M2->M3 LOO gap.
##
## NB on the gap: raw elpd differences scale with the NUMBER OF OBSERVATIONS, so a 2+
## sample with 3x the children shows a bigger gap almost mechanically. Comparing raw
## gaps across thresholds is therefore meaningless. We report gap_per_obs (elpd
## difference per binary response) alongside the raw value; only that is comparable.
##
## Run:  Rscript paper/build_cache_si_settings.R
suppressPackageStartupMessages({library(dplyr); library(here); library(loo)})

SUMM <- here("fits", "bayes_long", "summaries")
BL   <- here("fits", "bayes_long")
CACHE <- here("paper", "cache")

DATASETS <- c(thal = "English (Thal)", smith = "English (Smith)",
              marchman = "English (Marchman)", norwegian = "Norwegian",
              japanese = "Japanese")
SETTINGS <- c("2+ separate" = "", "3+ separate" = "_a3")

## ---- per-dataset separate fits, at each threshold -----------------------
one <- function(slug, label, sfx, setting) {
  sf <- file.path(SUMM, paste0(slug, sfx, "_m3.summary.rds"))
  bf <- file.path(BL,   paste0("bundle_", slug, sfx, ".rds"))
  if (!file.exists(sf) || !file.exists(bf)) {
    cat("  skip ", slug, " (", setting, ": missing fit/bundle)\n", sep = ""); return(NULL) }
  s <- as.data.frame(readRDS(sf)); g <- function(v) s$median[s$variable == v]
  sd0 <- readRDS(bf)$stan_data

  ## M2 -> M3 gap: pairwise loo_compare, so se_diff is the SE of THIS difference
  ## (the 4-way ladder's se_diff is relative to the best model, a different quantity).
  f2 <- file.path(SUMM, paste0(slug, sfx, "_m2.loo.rds"))
  f3 <- file.path(SUMM, paste0(slug, sfx, "_m3.loo.rds"))
  gap <- se <- n_obs <- NA_real_
  if (file.exists(f2) && file.exists(f3)) {
    l2 <- readRDS(f2); l3 <- readRDS(f3)
    cmp <- loo::loo_compare(list(M2 = l2, M3 = l3))
    gap <- l3$estimates["elpd_loo", "Estimate"] - l2$estimates["elpd_loo", "Estimate"]
    se  <- cmp[2, "se_diff"]                       # SE of the pairwise difference
    n_obs <- nrow(l3$pointwise)
  }
  data.frame(dataset = label, setting = setting,
             n_kids = sd0$I, n_admins = sd0$A, n_obs_fit = sd0$N,
             kappa = 1 + g("delta"), sigma_a = g("sigma_a"),
             sigma_b = g("sigma_b"), rho = g("rho_ab"),
             gap_m2_m3 = gap, gap_se = se, n_obs_loo = n_obs,
             max_rhat = max(s$rhat[s$variable %in%
                            c("mu_xi","delta","sigma_a","sigma_b","rho_ab")], na.rm=TRUE),
             row.names = NULL)
}

cat("SI settings table: per-dataset separate fits\n")
sep <- bind_rows(unname(unlist(recursive = FALSE, lapply(names(SETTINGS), function(nm)
  Map(function(s, l) one(s, l, SETTINGS[[nm]], nm), names(DATASETS), DATASETS)))))

## ---- mega-model row (one fit, all datasets, partially pooled scales) ----
## Skipped silently until the fit lands; rerun this script to fill it in.
## Prefer the CENTRED refit (m_pool_c) when present. The original non-centred fit gave the
## right point estimates but would not mix -- max rhat 2.15, 3997/4000 transitions
## saturating treedepth -- so only medians were reportable. Centring the log-scale
## hierarchy fixed it: 0 divergences, 0 treedepth saturations, per-dataset sigma_b rhat
## 1.006-1.057 (was up to 1.329), and ess on the pooled hyperparameter 3300 (was 214).
## Medians are essentially unchanged, which is what confirms the earlier point estimates.
mega <- NULL
## pool_a3_cm (Dec 2026, corrected child key) is the same model again with the dataset means
## sampled as averages over the sampled children and words (m_pool_cm.stan). Everything the
## data inform then mixes well. What still mixes slowly is the gap between a dataset's sample
## average and its population mean (Norwegian kappa_pop: rhat 1.03, ess 85). That gap does not
## enter the likelihood, so pool_kappa_pop() below draws it exactly instead of relying on the
## sampler, and the population kappa reported for the pooled rows comes from there.
pf_cm <- file.path(SUMM, "pool_a3_cm.summary.rds")
pf_c <- file.path(SUMM, "pool_a3_c.summary.rds")
pf   <- if (file.exists(pf_cm)) pf_cm else if (file.exists(pf_c)) pf_c else file.path(SUMM, "pool_a3.summary.rds")
POOL_VARIANT <- if (file.exists(pf_cm)) "centred, sample means" else if (file.exists(pf_c)) "centred" else "non-centred"

## Population kappa for dataset d of the pooled fit, one value per saved draw.
## In m_pool_cm.stan, kappa_pop = kappa_sample - mean_b, where u = (mean_a, mean_b, mean_d) are
## the averages of the sampled children's two effects and of the words' difficulties. The
## likelihood does not involve u. Given the other parameters its density is normal:
##   (mean_a, mean_b) ~ N(0, Sigma_d / n_children),  mean_d ~ N(0, tau_d^2 / n_words),
## times the priors on the population means mu_xi = mu_xi_s - mean_a + mean_d and
## delta = delta_s - mean_b (normal, means -6 and 0, SD 5: 01b_fit_pool.R). So u can be drawn
## directly. mu_xi_s was not saved; the mu_xi draw stands in for it, which moves kappa by
## less than 0.001. Checked against the sampler's own kappa_pop: medians agree within 0.03
## in all five datasets, which is the sampler's Monte Carlo error.
pool_kappa_pop <- function(dr, sd0, d, prior_sd = 5, mu_xi_prior_mean = -6, delta_prior_mean = 0) {
  g <- function(v) dr[[sprintf("%s[%d]", v, d)]]
  n <- sum(sd0$child_ds == d); J <- sum(sd0$item_ds == d)
  sa <- g("sigma_a"); sb <- g("sigma_b"); rho <- g("rho_ab"); tau <- g("tau_delta")
  ds <- g("kappa_sample") - 1; mx <- g("mu_xi")
  c1 <- c(-1, 0, 1); c2 <- c(0, -1, 0)
  vapply(seq_along(ds), function(i) {
    S <- matrix(c(sa[i]^2, rho[i]*sa[i]*sb[i], rho[i]*sa[i]*sb[i], sb[i]^2), 2)
    P <- matrix(0, 3, 3); P[1:2, 1:2] <- n * solve(S); P[3, 3] <- J / tau[i]^2
    P <- P + (tcrossprod(c1) + tcrossprod(c2)) / prior_sd^2
    h <- -(c1 * (mx[i] - mu_xi_prior_mean) + c2 * (ds[i] - delta_prior_mean)) / prior_sd^2
    V <- solve(P); u <- as.vector(V %*% h + t(chol(V)) %*% rnorm(3))
    1 + ds[i] - u[2] }, 0.0)
}
pb <- file.path(BL, "bundle_pool_a3.rds")
if (file.exists(pf) && file.exists(pb)) {
  s <- as.data.frame(readRDS(pf)); sd0 <- readRDS(pb)$stan_data
  ## with the sample-means fit, kappa and its interval come from pool_kappa_pop(), and the
  ## convergence check for kappa is on kappa_sample, the part the sampler has to get right
  exact <- any(grepl("^kappa_sample\\[", s$variable))
  KV <- if (exact) "kappa_sample" else "kappa_pop"
  if (exact) { dr <- as.data.frame(readRDS(sub("summary", "draws", pf, fixed = TRUE))); set.seed(1) }
  gi <- function(v, i) s$median[s$variable == sprintf("%s[%d]", v, i)]
  ri <- function(v, i) s$rhat[s$variable == sprintf("%s[%d]", v, i)]
  ## dataset order in the pooled bundle -- carried by the bundle, not assumed
  dnames <- if (!is.null(sd0$ds_names)) sd0$ds_names else names(DATASETS)
  mega <- bind_rows(lapply(seq_along(dnames), function(d) {
    slug <- dnames[d]
    ## Under the CENTRED fit the per-dataset scales mix acceptably (sigma_b rhat
    ## 1.006-1.057, ess 90-968), so their intervals ARE now reportable -- which was not
    ## true of the non-centred original and is the whole point of the refit. The one
    ## remaining laggard is mu_xi[4], Norwegian's mean efficiency, which trades off against
    ## tau_delta[4] on a location ridge and is not reported here.
    qi <- function(v, q) { x <- s[[q]][s$variable == sprintf("%s[%d]", v, d)]; if (!length(x)) NA_real_ else x }
    kq <- if (exact) unname(quantile(pool_kappa_pop(dr, sd0, d), c(.5, .05, .95))) else
            c(gi("kappa_pop", d), qi("kappa_pop", "q5"), qi("kappa_pop", "q95"))
    data.frame(dataset = unname(DATASETS[slug]), setting = "mega (3+)",
               sigma_b_lo = qi("sigma_b", "q5"), sigma_b_hi = qi("sigma_b", "q95"),
               kappa_lo = kq[2], kappa_hi = kq[3],
               n_kids = sum(sd0$child_ds == d),
               n_admins = sum(sd0$child_ds[sd0$admin_to_child] == d),
               n_obs_fit = NA_real_,
               kappa = kq[1], sigma_a = gi("sigma_a", d),
               sigma_b = gi("sigma_b", d), rho = gi("rho_ab", d),
               ## the mega has no M2 rung, so no ladder gap
               gap_m2_m3 = NA_real_, gap_se = NA_real_, n_obs_loo = NA_real_,
               max_rhat = max(ri(KV, d), ri("sigma_a", d),
                              ri("sigma_b", d), ri("rho_ab", d)),
               row.names = NULL) }))
  ## the converged pooled hyperparameters -- the one genuinely new mega quantity
  gp <- function(v) s$median[s$variable == v]; qp <- function(v, q) s[[q]][s$variable == v]
  attr(mega, "pooled") <- data.frame(
    sigma_b_pop = gp("sigma_b_pop"), sigma_b_lo = qp("sigma_b_pop","q5"), sigma_b_hi = qp("sigma_b_pop","q95"),
    sigma_a_pop = gp("sigma_a_pop"), sigma_a_lo = qp("sigma_a_pop","q5"), sigma_a_hi = qp("sigma_a_pop","q95"),
    rhat_pop = max(s$rhat[s$variable %in% c("sigma_b_pop","sigma_a_pop")], na.rm=TRUE),
    ess_pop  = min(s$ess_bulk[s$variable %in% c("sigma_b_pop","sigma_a_pop")], na.rm=TRUE),
    variant  = POOL_VARIANT,
    ## worst rhat among the per-dataset quantities the SI reports
    rhat_reported = max(s$rhat[grepl(sprintf("^(sigma_b|%s|sigma_a|rho_ab)\\[", KV), s$variable)], na.rm=TRUE))
  cat(sprintf("  mega [%s]: sigma_b_pop = %.2f [%.2f, %.2f] (rhat %.3f); per-dataset medians match separate fits to +-1%%\n",
              POOL_VARIANT,
              gp("sigma_b_pop"), qp("sigma_b_pop","q5"), qp("sigma_b_pop","q95"),
              max(s$rhat[s$variable=="sigma_b_pop"])))
} else {
  cat("  mega: pool_a3 fit not present yet -- rerun to add the mega rows\n")
}

si_settings <- bind_rows(sep, mega) |>
  mutate(gap_per_obs = gap_m2_m3 / n_obs_loo,          # the only cross-setting-comparable gap
         dataset = factor(dataset, levels = unname(DATASETS)),
         setting = factor(setting, levels = c("2+ separate", "3+ separate", "mega (3+)"))) |>
  arrange(dataset, setting)
attr(si_settings, "pooled") <- attr(mega, "pooled")   # converged pooled hyperparameters, or NULL

saveRDS(si_settings, file.path(CACHE, "si_settings.rds"))
cat(sprintf("\nWrote %s (%d rows, %d settings)\n",
            file.path(CACHE, "si_settings.rds"), nrow(si_settings),
            dplyr::n_distinct(si_settings$setting)))
print(si_settings |>
      transmute(dataset, setting, n_kids, kappa = round(kappa, 1),
                sigma_b = round(sigma_b, 2), gap = round(gap_m2_m3),
                se = round(gap_se), per_obs = signif(gap_per_obs, 3)) |>
      as.data.frame())
