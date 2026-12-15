## lm_acquisition.R -- the language-model half of Fig 2: how many exposures does a word
## get before a model "acquires" it, and does that number fall for later-acquired words?
##
## DEFINITIONS. For children, a word is acquired at t_50, the age at which half of them
## produce it, and exposures are R * t_50 * p_j (paper/build_cache_short.R section 2). For
## a model, a word is acquired at D, the training budget at which its surprisal in context
## (mean over seeds) first falls below 6 nats, i.e. the model first gives the word a
## probability above exp(-6) = 1/400, and exposures are D * p_j with p_j counted in the
## model's OWN training corpus. Words already below 6 nats at the smallest budget, or
## never below it, have no D and are left out. 6 nats dates the most words of the levels
## tried (4-7); the neighbouring levels are in `checks`.
##
## WHY NOT THE MIDPOINT of the four-parameter logistic the paper uses for kappa. On the
## ladder it is too noisy word by word: with the ten seeds split in half, within-class r is
## about 0.4, against about 0.97 for the fixed level. Noise in D sits on both axes of the
## figure and drags the slope toward +1, which would manufacture the contrast with
## children. `checks` therefore reports split-half r and a noise-corrected slope per row.
##
## WHAT THE SLOPE MEANS. Write b for the slope of log(acquisition point) on log(frequency)
## and e for the slope of log(exposures) on log(acquisition point), both within word class.
## Since log N = log D + log p, e = 1 + r^2/b exactly. If difficulty falls by beta per log
## unit of frequency and ability rises by kappa per log unit of input, b = -beta/kappa. So
##    e = 1 - (kappa/beta) * r^2,
## which cannot be negative when kappa = beta (r^2 <= 1). The response scale cancels from
## kappa/beta, so children (logits) and models (surprisal) can be compared on e directly.
##
## ROBUSTNESS. `checks` repeats the slopes for other levels, the logistic midpoint, a level
## relative to the word's unigram surprisal, the training-run axis (all epochs, and the
## first pass only, where data are not yet repeated), the BabyLM and ClimbMix ladders, and
## the children with the LM corpus's frequencies substituted.
##
## Usage:  Rscript studies/llm/lm_acquisition.R
## Needs:  fits/llm/{ladder_bestval_finer,register_bestval,surprisal_gpt2_childes_seed*}.csv
##         data/llm/cdi_freq_corpora.csv, paper/cache/fig2_efficiency.rds
## Output: paper/cache/fig2_lm.rds + console report

suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(here)})
source(here("studies", "llm", "lm_acquisition_functions.R"))
CACHE <- here("paper", "cache")
set.seed(20261215)

## ---- inputs --------------------------------------------------------------------
fig2  <- readRDS(file.path(CACHE, "fig2_efficiency.rds"))
kids  <- fig2$items |> mutate(w = clean_word(word))
## Homographs (chicken-animal / chicken-food) share one spelling, so a model sees one
## word; keep a spelling only if all its CDI senses agree on lexical class.
class_of <- kids |> group_by(w) |> filter(n_distinct(lexical_class) == 1) |>
  summarise(lexical_class = first(lexical_class), .groups = "drop")
freq <- read_csv(here("data", "llm", "cdi_freq_corpora.csv"), show_col_types = FALSE) |>
  transmute(word, childes = CHILDES_per_m / 1e6, babylm = BabyLM_nonCHILDES_per_m / 1e6,
            climbmix = ClimbMix_per_m / 1e6)
LLM <- here("fits", "llm")
ladder <- read_csv(file.path(LLM, "ladder_bestval_finer.csv"), show_col_types = FALSE) |>
  transmute(seed, words, word, s = as.numeric(surprisal))

## Training-run axis: cumulative words, counting repeats.
runs <- bind_rows(lapply(c(0, 42, 123), function(sd)
  read_csv(file.path(LLM, sprintf("surprisal_gpt2_childes_seed%d.csv", sd)),
           col_types = cols(.default = "c")) |>
    filter(step != "step") |>                          # seed 0 carries a repeated header
    transmute(seed = sd, words = as.numeric(epoch) * max(ladder$words), word,
              s = as.numeric(mean_nll))))
reg <- read_csv(file.path(LLM, "register_bestval.csv"), show_col_types = FALSE) |>
  transmute(corpus, seed = paste(subset, seed), words, word, s = as.numeric(surprisal))

## ---- acquisition points ------------------------------------------------------------
## Each measure is list(d = per-seed table, f = function(d) -> word, D_50), so the same f
## can be applied to all seeds and to half of them.
first_below <- function(d, C, relative = FALSE) {
  u <- transmute(freq, word, uni = if (relative) -log(childes) else 0)
  list(d = inner_join(d, u, by = "word") |> filter(is.finite(uni)),
       f = function(d) d |> group_by(word, words) |> summarise(s = mean(s - uni), .groups = "drop") |>
         group_by(word) |> summarise(D_50 = crossing(words, -s, C), .groups = "drop") |>
         filter(is.finite(D_50)))
}
midpoint <- function(d) list(
  d = d |> distinct(seed, word, words, .keep_all = TRUE) |> group_by(seed, word) |>
    group_modify(~ four_pl(log10(.x$words), .x$s)) |> ungroup() |> filter(sc > 0.01, sc < 10, rng > 1),
  f = function(d) d |> group_by(word) |> summarise(D_50 = 10^median(mid), .groups = "drop"))
with_freq <- function(a, p_col) inner_join(a, class_of, by = c("word" = "w")) |>
  inner_join(transmute(freq, word, prob = .data[[p_col]]), by = "word") |>
  filter(prob > 0) |> mutate(N_word = D_50 * prob)

first_pass <- filter(runs, words <= max(ladder$words))
babylm <- filter(reg, corpus == "babylm"); climb <- filter(reg, corpus != "babylm")
sets <- list(
  "LM ladder, below 6 nats (Fig 2B)"   = list(first_below(ladder, -6), "childes"),
  "LM ladder, below 7 nats"            = list(first_below(ladder, -7), "childes"),
  "LM ladder, below 5 nats"            = list(first_below(ladder, -5), "childes"),
  "LM ladder, 2 nats below unigram"    = list(first_below(ladder, 2, TRUE), "childes"),
  "LM ladder, curve midpoint"          = list(midpoint(ladder), "childes"),
  "LM training run, below 6 nats"      = list(first_below(runs, -6), "childes"),
  "LM training run, curve midpoint"    = list(midpoint(runs), "childes"),
  "LM first pass, curve midpoint"      = list(midpoint(first_pass), "childes"),
  "BabyLM ladder, below 6 nats"        = list(first_below(babylm, -6), "babylm"),
  "ClimbMix ladder, below 6 nats"      = list(first_below(climb, -6), "climbmix"))
lm_sets <- lapply(sets, function(x) with_freq(x[[1]]$f(x[[1]]$d), x[[2]]))
lm_items <- lm_sets[[1]]
rel <- bind_rows(lapply(names(sets), function(n) {
  x <- sets[[n]]
  cbind(set = n, split_half(x[[1]]$d, x[[1]]$f, function(a) with_freq(a, x[[2]])))
}))

child <- transmute(kids, word = w, lexical_class, prob, D_50 = t_50, N_word)
child_lmfreq <- with_freq(child |> distinct(word, .keep_all = TRUE) |> select(word, D_50), "childes")
all_sets <- c(list("Children (M3)" = child, "Children (M3), LM corpus frequencies" = child_lmfreq), lm_sets)
checks <- bind_rows(lapply(names(all_sets), function(n) cbind(set = n, boot_slopes(all_sets[[n]])))) |>
  left_join(rel, by = "set")
by_class <- bind_rows(lapply(names(all_sets), function(n) cbind(set = n, class_slopes(all_sets[[n]]))))

cat("\nwithin-class slopes, 95% bootstrap over words\n")
print(checks, digits = 2, row.names = FALSE)
cat("\nslope of log exposures on log input at acquisition, by class\n")
print(by_class |> transmute(set, lexical_class, txt = sprintf("%+.2f (%.2f) n=%d", e, se, n)) |>
        pivot_wider(names_from = lexical_class, values_from = txt) |> as.data.frame(), row.names = FALSE)

saveRDS(list(items = lm_items, checks = checks, by_class = by_class,
             budget_range = range(ladder$words), n_seeds = n_distinct(ladder$seed)),
        file.path(CACHE, "fig2_lm.rds"))
cat("\nwrote", file.path(CACHE, "fig2_lm.rds"), "\n")
