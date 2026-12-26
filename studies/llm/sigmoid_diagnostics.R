## sigmoid_diagnostics.R -- how good are the per-word sigmoids behind Fig 3A, and could they
## have shown acceleration if the language models had any?
##
## A reviewer asked whether the sigmoid fits the observed surprisal curves well, since kappa
## is read off its scale. Every number here is about the fits Fig 3A plots: one per seed and
## word. For the training run those are the stored fits (fits/llm/sigmoids); for the
## development ladder they are refitted with the same routine. The script stops if either
## set fails to reproduce the plotted slopes.
##
## diagnostics  R2; the share of the fitted drop that falls inside the data (the rest is
##              extrapolated); whether the midpoint does; AICc against a power law
##              c + A*D^-b, which has one parameter fewer. Points along a curve are not
##              independent, so read AICc as a ranking, not as evidence ratios.
## kappa_by     kappa when less is left to extrapolation: only fits whose drop is mostly
##              observed, and ladder fits with the upper asymptote fixed at the surprisal
##              the same word has in an untrained model (first step of the training runs).
## recovery     each fitted curve with its midpoint inside the data keeps its asymptotes,
##              midpoint and residual SD, is given a known kappa, and goes back through the
##              same fit and filter.
## selection    the subsets in kappa_by favour steep curves, because a steep curve finishes
##              inside the data and a shallow one does not. This applies the same subsets to
##              the simulated curves whose true kappa is 1, to show what selection alone gives.
##
## Usage:  Rscript studies/llm/sigmoid_diagnostics.R
## Needs:  fits/llm/{ladder_bestval_finer,surprisal_gpt2_childes_seed*}.csv, fits/llm/sigmoids/,
##         paper/cache/fig6_llm_slopes.rds
## Output: paper/cache/si_sigmoid.rds + console report

suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(here)})
source(here("studies", "llm", "sigmoid_diagnostics_functions.R"))
CACHE <- here("paper", "cache"); LLM <- here("fits", "llm"); set.seed(20261226)
AXES <- c("development", "training")
## kappa per natural-log unit = 1/(ln(10) * sc). Fig 3A rounds the constant on one axis only.
KC <- c(development = 0.434, training = 1 / log(10))
N_REC <- 1000    # fitted curves per axis used for the recovery check

## ---- curves (x, y) and the fits the paper plots ---------------------------------------
dev <- read_csv(file.path(LLM, "ladder_bestval_finer.csv"), show_col_types = FALSE) |>
  transmute(axis = "development", seed, word, x = log10(words), y = as.numeric(surprisal)) |>
  distinct(seed, word, x, .keep_all = TRUE)
SEEDS <- c(0, 42, 123)
trn <- bind_rows(lapply(SEEDS, function(s)
  read_csv(file.path(LLM, sprintf("surprisal_gpt2_childes_seed%d.csv", s)), col_types = cols(.default = "c")) |>
    filter(step != "step") |>                            # seed 0 carries a repeated header
    transmute(axis = "training", seed = s, word, x = log10(as.numeric(step)), y = as.numeric(mean_nll)))) |>
  distinct()
p_dev <- dev |> group_by(axis, seed, word) |> group_modify(~ fit4(.x$x, .x$y)) |> ungroup()
p_trn <- bind_rows(lapply(SEEDS, function(s)
  read.delim(file.path(LLM, "sigmoids", sprintf("gpt2_childes_seed%d_sigmoids.txt", s)), quote = "") |>
    transmute(axis = "training", seed = s, word = Token, up = ParamUpper, lo = ParamLower,
              mid = ParamXmid, sc = ParamScale)))
all_fits <- bind_rows(p_dev, p_trn)
fits <- all_fits[kept(all_fits), ] |> mutate(kappa = unname(KC[axis]) / sc)

plotted <- readRDS(file.path(CACHE, "fig6_llm_slopes.rds"))$slopes
for (a in AXES) {
  z <- unname(plotted$slope_natural[plotted$group == sprintf("LMs: CHILDES (%s)", a)])
  stopifnot(isTRUE(all.equal(sort(z), sort(fits$kappa[fits$axis == a]), tolerance = 1e-6)))
}

curves <- bind_rows(dev, trn)
by_curve <- split(curves[c("x", "y")], paste(curves$axis, curves$seed, curves$word))
fits <- bind_cols(fits, bind_rows(lapply(seq_len(nrow(fits)), function(i) {
  d <- by_curve[[paste(fits$axis[i], fits$seed[i], fits$word[i])]]
  diagnose(d$x, d$y, fits[i, ])
})))

q <- function(x, p) unname(quantile(x, p))
diagnostics <- fits |> group_by(axis) |>
  summarise(n_fits = n(), n_words = n_distinct(word), points = median(n),
            r2_med = median(r2), r2_q05 = q(r2, .05), r2_gt90 = mean(r2 > .9), rmse_med = median(rmse),
            seen_med = median(seen), seen_gt80 = mean(seen > .8), mid_in = mean(mid_in),
            up_over_med = median(up_over), power_better = mean(d_aicc < 0),
            power_clear = mean(d_aicc < -2), logistic_clear = mean(d_aicc > 2), .groups = "drop") |>
  left_join(count(all_fits, axis, name = "n_tried"), by = "axis")

## ---- kappa with less left to extrapolation ----------------------------------------------
untrained <- trn |> filter(x == 0) |> group_by(word) |> summarise(up = mean(y), .groups = "drop")
fixed <- dev |> inner_join(untrained, by = "word") |> group_by(axis, seed, word) |>
  group_modify(~ fit4(.x$x, .x$y, up = .x$up[1])) |> ungroup()
fixed <- fixed[kept(fixed), ] |> mutate(kappa = 0.434 / sc)
summ <- function(d, set) do.call(rbind, lapply(split(d$kappa, d$axis), function(k)
  data.frame(set = set, n = length(k), kappa = median(k), q25 = q(k, .25), q75 = q(k, .75), gt5 = mean(k > 5)))) |>
  tibble::rownames_to_column("axis")
kappa_by <- bind_rows(summ(fits, "all plotted fits"),
                      summ(filter(fits, mid_in), "midpoint inside the data"),
                      summ(filter(fits, seen > .8), "over 80% of the drop observed"),
                      summ(filter(fits, r2 > .95), "R2 above .95"),
                      summ(filter(fits, d_aicc > 2), "logistic clearly beats power law"),
                      summ(fixed, "upper asymptote fixed at untrained surprisal"))

## ---- recovery of a known kappa ------------------------------------------------------------
grid <- lapply(AXES, function(a) sort(unique(curves$x[curves$axis == a]))); names(grid) <- AXES
base <- fits |> filter(mid_in) |> group_by(axis) |> slice_sample(n = N_REC) |> ungroup()
simulate <- function(k) {
  r <- bind_rows(lapply(seq_len(nrow(base)), function(i) with(base[i, ], {
    x <- grid[[axis]]; y <- curve4(x, up, lo, mid, KC[[axis]] / k) + rnorm(length(x), 0, rmse)
    p <- fit4(x, y); cbind(axis = axis, p, diagnose(x, y, p))
  })))
  r$ok <- kept(r); r$kappa <- unname(KC[r$axis]) / r$sc; r$true <- k; r
}
sims <- bind_rows(lapply(c(1, 2, 4, 8, 12), simulate))
recovery <- sims |> group_by(axis, true) |>
  summarise(n = n(), retained = mean(ok), kappa_med = median(kappa[ok]),
            q25 = q(kappa[ok], .25), q75 = q(kappa[ok], .75), .groups = "drop")
s1 <- filter(sims, true == 1, ok)
selection <- bind_rows(summ(s1, "all plotted fits"),
                       summ(filter(s1, seen > .8), "over 80% of the drop observed"),
                       summ(filter(s1, d_aicc > 2), "logistic clearly beats power law"))
## why fits were dropped: a scale at the lower bound is a drop between two adjacent budgets
dropped <- all_fits[!kept(all_fits), ] |> group_by(axis) |>
  summarise(n = n(), too_steep = sum(sc <= 0.01, na.rm = TRUE), too_shallow = sum(sc >= 10, na.rm = TRUE),
            flat = sum(sc > 0.01 & sc < 10 & up - lo <= 1, na.rm = TRUE), error = sum(is.na(sc)), .groups = "drop")

## ---- curves to show: words nearest the 5th, 25th, 50th and 95th percentile of R2 ------------
PCT <- c(.05, .25, .5, .95)
examples <- bind_rows(lapply(AXES, function(a) { f <- filter(fits, axis == a)
  f[vapply(PCT, function(p) which.min(abs(f$r2 - q(f$r2, p))), 1L), ] |> mutate(pct = PCT) }))
example_curves <- inner_join(curves, select(examples, axis, seed, word, pct), by = c("axis", "seed", "word"))

options(width = 170)
cat("\nfit quality\n");                    print(as.data.frame(diagnostics), digits = 3, row.names = FALSE)
cat("\nkappa by how the fit is chosen\n"); print(as.data.frame(arrange(kappa_by, axis)), digits = 3, row.names = FALSE)
cat("\nrecovery of a known kappa\n");      print(as.data.frame(arrange(recovery, axis)), digits = 3, row.names = FALSE)
cat("\nsame subsets when every true kappa is 1\n"); print(as.data.frame(arrange(selection, axis)), digits = 3, row.names = FALSE)
cat("\nfits dropped by the paper's filter\n"); print(as.data.frame(dropped), row.names = FALSE)
saveRDS(list(diagnostics = diagnostics, kappa_by = kappa_by, recovery = recovery,
             selection = selection, dropped = dropped,
             fits = select(fits, axis, seed, word, kappa, r2, seen, d_aicc),
             examples = examples, example_curves = example_curves), file.path(CACHE, "si_sigmoid.rds"))
cat("\nwrote", file.path(CACHE, "si_sigmoid.rds"), "\n")
