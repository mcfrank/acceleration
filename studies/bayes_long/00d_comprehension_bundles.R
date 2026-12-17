## 00d_comprehension_bundles.R -- paired samples for the comprehension analysis
## (paper/REVISION_PLAN.md, A2). Is the steep kappa about knowing words, or producing them?
##
## For each dataset, Words & Gestures (WG) forms only, the SAME children, forms and items are
## written twice: _u scores a word as understood, _p as produced. A produced word always counts
## as understood. The quality filter (clean_child in 00_prepare_bundles.R) runs on both measures,
## and a form that fails on either is removed from both.
##
## Bundles per dataset (thal, norwegian, japanese):
##   comp_<d>_{u,p}          main: children with 2+ forms
##   comp_<d>_a3_{u,p}       children with 3+ forms, for M3 (not thal, which has none)
##   comp_<d>_noqc_{u,p}     check: no quality filter
##   comp_<d>_clock6_{u,p}   check: experience counted from 6 months, so age - 6 and a0 - 6
##   comp_<d>_floor5_{u,p}   check: only items produced on at least 5% of forms
##
## Smith has no comprehension data; Marchman has 13 children with two WG forms.
##
## Forms with no word understood are kept (9 Norwegian, 7 Japanese): all have gestures or phrases
## marked, they are at the youngest ages, and only one follows a form with words. They are real
## zeros, and dropping them would cut off the start of the curve.
##
## Usage:  Rscript studies/bayes_long/00d_comprehension_bundles.R [out_dir]   (needs Wordbank access)

suppressPackageStartupMessages({library(wordbankr); library(dplyr); library(tidyr); library(here)})
OUT <- commandArgs(trailingOnly = TRUE); OUT <- if (length(OUT)) OUT[1] else here("fits", "bayes_long_comp")
src <- readLines(here("studies", "bayes_long", "00_prepare_bundles.R"))   # constants, harmonize_items, clean_child
eval(parse(text = src[1:(grep("^## ---- run:", src)[1] - 1)]))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
COMP <- filter(UNITS, slug %in% c("thal", "norwegian", "japanese"))
CLOCK <- 6; FLOOR <- 0.05

pull_wg <- function(language) {
  ad <- get_administration_data(language, include_study_internal_id = TRUE, version = WB_VERSION) |>
    filter(!grepl("Bilingual", dataset_origin_name, ignore.case = TRUE),
           !(dataset_name %in% EXCLUDE_DATASETS), form == "WG")
  get_instrument_data(language = language, form = "WG", version = WB_VERSION,
                      administration_info = FALSE, item_info = TRUE) |>
    filter(item_kind == "word") |>
    transmute(data_id, form_type, item_definition, uni_lemma,
              p = as.integer(produces %in% TRUE), u = as.integer(understands %in% TRUE | produces %in% TRUE)) |>
    harmonize_items() |>
    inner_join(ad |> transmute(data_id, age, dataset_name,
                               ckey = paste(id_space(dataset_origin_name), study_internal_id, sep = "::")), by = "data_id")
}

## children with at least k forms left
at_least <- function(df, k) semi_join(df, df |> distinct(ckey, age) |> count(ckey) |> filter(n >= k), by = "ckey")

write_pair <- function(df, tag, clock = 0) {
  df <- arrange(df, ckey, age, item)
  child <- distinct(df, ckey) |> mutate(ii = row_number())
  admin <- distinct(df, ckey, age) |> left_join(child, by = "ckey") |> mutate(aa = row_number())
  item  <- distinct(df, item) |> arrange(item) |> mutate(jj = row_number())
  obs   <- df |> left_join(select(admin, ckey, age, aa), by = c("ckey", "age")) |> left_join(item, by = "item")
  stopifnot(!anyDuplicated(obs[c("aa", "jj")]), all(obs$u >= obs$p), min(admin$age) > clock)
  for (m in c("u", "p")) {
    slug <- paste0("comp_", tag, "_", m)
    saveRDS(list(stan_data = list(N = nrow(obs), A = nrow(admin), I = nrow(child), J = nrow(item),
                                  aa = obs$aa, jj = obs$jj, y = obs[[m]],
                                  admin_to_child = admin$ii, admin_age = admin$age - clock,
                                  log_H = LOG_H, a0 = A0 - clock),
                 child_ix = child, item_ix = item, admin_ix = admin,
                 meta = list(slug = slug, measure = m, clock_start = clock)),
            file.path(OUT, paste0("bundle_", slug, ".rds")))
  }
  q <- rank(admin$age, ties.method = "first") / nrow(admin)               # youngest, oldest fifth of forms
  q <- ifelse(q <= .2, 1, ifelse(q > .8, 3, 2))
  pr <- obs |> group_by(aa) |> summarise(u = mean(u), p = mean(p)) |> arrange(aa)
  md <- function(v, k) round(100 * median(v[q == k]))
  data.frame(bundle = tag, children = nrow(child), with3 = sum(table(admin$ii) >= 3), forms = nrow(admin),
             items = nrow(item), ages = paste(range(admin$age), collapse = "-"),
             understood = sprintf("%d%% -> %d%%", md(pr$u, 1), md(pr$u, 3)),
             produced = sprintf("%d%% -> %d%%", md(pr$p, 1), md(pr$p, 3)))
}

rows <- list()
for (i in seq_len(nrow(COMP))) {
  d <- COMP$slug[i]; it <- pull_wg(COMP$language[i])
  if (!is.na(COMP$dataset[i])) it <- filter(it, dataset_name == COMP$dataset[i])
  raw <- it |> group_by(ckey, age, item) |> summarise(p = max(p), u = max(u), .groups = "drop") |> at_least(2)
  raw <- semi_join(raw, raw |> count(item) |> filter(n >= MIN_ITEM_OBS), by = "item")
  keep <- raw |> group_by(ckey, age) |> summarise(u = mean(u), p = mean(p), .groups = "drop") |> arrange(ckey, age) |>
    group_by(ckey) |> group_modify(~ mutate(.x, ku = clean_child(.x$age, .x$u), kp = clean_child(.x$age, .x$p))) |> ungroup()
  cat(sprintf("%s: forms removed by the filter: understood %d, produced %d, either %d of %d (children touched: %d, %d, %d of %d)\n", d,
              sum(!keep$ku), sum(!keep$kp), sum(!(keep$ku & keep$kp)), nrow(keep),
              n_distinct(keep$ckey[!keep$ku]), n_distinct(keep$ckey[!keep$kp]), n_distinct(keep$ckey[!(keep$ku & keep$kp)]), n_distinct(keep$ckey)))
  df <- raw |> semi_join(filter(keep, ku, kp), by = c("ckey", "age")) |> at_least(2)
  common <- df |> group_by(item) |> summarise(p = mean(p)) |> filter(p >= FLOOR)
  rows <- c(rows, list(write_pair(df, d)),
            if (d != "thal") list(write_pair(at_least(df, 3), paste0(d, "_a3"))),
            list(write_pair(raw, paste0(d, "_noqc"))),
            list(write_pair(df, paste0(d, "_clock6"), clock = CLOCK)),
            list(write_pair(semi_join(df, common, by = "item"), paste0(d, "_floor5"))))
}
print(bind_rows(rows), row.names = FALSE)
cat("wrote", length(list.files(OUT, "^bundle_comp_")), "bundles to", OUT, "\n")
