## 13_production_spaghetti_keyfix.R -- production trajectories and QC exclusions for the five
## samples, under the old child key (top row) and the corrected one (bottom row).
## Every child is drawn. Red = child excluded by the QC filter; dots = forms it removed.
## Writes nothing the paper reads. See journal/experiments.md A9.
##
## Usage:  Rscript studies/bayes_long/13_production_spaghetti_keyfix.R
## Output: studies/bayes_long/production_spaghetti_keyfix_{3plus,2plus}.png + console table
suppressPackageStartupMessages({library(wordbankr); library(dplyr); library(ggplot2); library(here)})
src <- readLines(here("studies","bayes_long","00_prepare_bundles.R"))
eval(parse(text = src[1:(grep("^## ---- run:", src)[1] - 1)]))     # functions and constants only

LAB <- c(thal="English (Thal)", smith="English (Smith)", marchman="English (Marchman)",
         norwegian="Norwegian", japanese="Japanese")
KEYS <- c(old="old key", new="corrected key")
items <- lapply(setNames(nm = unique(UNITS$language)),
                function(l) harmonize_items(pull_language(l)$items))

one <- function(i, key, min_adm) {
  u <- UNITS[i,]; it <- items[[u$language]]
  if (!is.na(u$dataset)) it <- filter(it, dataset_name == u$dataset)
  if (key == "old") it <- mutate(it, ckey = paste(dataset_name, study_internal_id, sep="::"))
  MIN_ADMINS <<- min_adm                                            # clean_child() reads this
  df <- it |> group_by(ckey, age, item) |> summarise(produces = max(produces), .groups="drop")
  df <- df |> semi_join(df |> distinct(ckey, age) |> count(ckey) |> filter(n >= min_adm), by="ckey")
  df <- df |> semi_join(df |> count(item) |> filter(n >= MIN_ITEM_OBS), by="item")
  J <- n_distinct(df$item)
  ka <- df |> group_by(ckey, age) |> summarise(v = sum(produces)/J, .groups="drop") |>
    arrange(ckey, age) |> group_by(ckey) |>
    mutate(keep = clean_child(age, v), bad = sum(keep) < min_adm) |> ungroup()
  mutate(ka, dataset = LAB[[u$slug]], key = KEYS[[key]], min_adm = min_adm)
}
g <- expand.grid(i = seq_len(nrow(UNITS)), key = names(KEYS), m = c(3L, 2L), stringsAsFactors = FALSE)
TR <- bind_rows(Map(one, g$i, g$key, g$m)) |>
  mutate(dataset = factor(dataset, LAB), key = factor(key, KEYS))

TR |> group_by(min_adm, dataset, key) |>
  summarise(kids = n_distinct(ckey), excluded = n_distinct(ckey[bad]), forms = n(),
            forms_removed = sum(!keep), .groups="drop") |>
  mutate(pct_kids = round(100*excluded/kids, 1), pct_forms = round(100*forms_removed/forms, 1)) |>
  as.data.frame() |> print()

for (m in c(3L, 2L)) {
  d <- filter(TR, min_adm == m)
  p <- ggplot(d, aes(age, v)) +
    geom_line(data = filter(d, !bad), aes(group = ckey), color="grey40", alpha=0.18, linewidth=0.25) +
    geom_line(data = filter(d, bad), aes(group = ckey), color="#d7191c", alpha=0.75, linewidth=0.4) +
    geom_point(data = filter(d, !keep), color="#d7191c", size=0.8) +
    facet_grid(key ~ dataset) + scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Age (months)", y = "Proportion of items produced",
         title = sprintf("Children with %d or more forms: red lines are excluded children, dots are removed forms", m)) +
    theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.border = element_rect(fill=NA, color="grey80"))
  ggsave(here("studies","bayes_long", sprintf("production_spaghetti_keyfix_%dplus.png", m)), p,
         width = 14, height = 6.2, dpi = 150)
}
