## 12_comprehension_spaghetti.R -- data check before any comprehension fit: one line per
## child, one column per dataset, in the format of qc_exclusion_report.R.
##
## Rows, all as a proportion of the Words & Gestures (WG) words:
##   understood (WG)            -- what the comprehension fits would use
##   produced (WG)              -- production on the same forms
##   produced, incl. later WS   -- the same children followed onto Words & Sentences, scored
##                                 on the WG words only, so a WG form whose comprehension was
##                                 keyed as production shows up as a spike that later falls
## Sample: every child with 2+ WG forms. NOTHING is removed before plotting. Red = children
## the bundle filter (clean_child in 00_prepare_bundles.R) catches in that row; dots = the
## forms it would remove.
##
## Drawn twice: with the child key in child_key.R, and with the key the current bundles use
## (dataset_name + study_internal_id), which merges different children. See child_key.R.
##
## Usage:  Rscript studies/bayes_long/12_comprehension_spaghetti.R   (needs Wordbank access)
## Output: studies/bayes_long/comprehension_spaghetti{,_oldkey}.png + console tables (aggregates)

suppressPackageStartupMessages({library(wordbankr); library(dplyr); library(tidyr); library(ggplot2); library(here)})
src <- readLines(here("studies","bayes_long","00_prepare_bundles.R"))   # constants, harmonize_items, clean_child
eval(parse(text = src[1:(grep("^## ---- run:", src)[1] - 1)]))
MIN_ADMINS <- 2L
COMP <- filter(UNITS, slug != "smith")                                  # Smith has no WG forms

pull_both <- function(language) {
  ad <- get_administration_data(language, include_study_internal_id = TRUE, version = WB_VERSION) |>
    filter(!grepl("Bilingual", dataset_origin_name, ignore.case = TRUE),
           !(dataset_name %in% EXCLUDE_DATASETS), form %in% FORM_KEEP)
  bind_rows(lapply(unique(ad$form), function(f)
    get_instrument_data(language = language, form = f, version = WB_VERSION, administration_info = FALSE, item_info = TRUE) |>
      filter(item_kind == "word") |>
      transmute(data_id, form = f, form_type, item_definition, uni_lemma,
                U = understands %in% TRUE, P = produces %in% TRUE))) |>
    harmonize_items() |>
    inner_join(ad |> transmute(data_id, age, dataset_name, 
                                 oldkey = paste(dataset_name, study_internal_id, sep = "::"),
                                 newkey = paste(id_space(dataset_origin_name), study_internal_id, sep = "::")),
               by = "data_id")
}
flag <- function(d) d |> arrange(ckey, age) |> group_by(ckey) |>
  group_modify(~ mutate(.x, keep = clean_child(.x$age, .x$v))) |> mutate(bad = any(!keep)) |> ungroup()

langs <- lapply(setNames(nm = unique(COMP$language)), pull_both)
ROWS <- c("understood (WG)", "produced (WG)", "produced, incl. later WS")
trajectories <- function(key) bind_rows(lapply(seq_len(nrow(COMP)), function(i) {
  u <- COMP[i, ]; it <- langs[[u$language]]; it$ckey <- it[[key]]
  if (!is.na(u$dataset)) it <- filter(it, dataset_name == u$dataset)
  wg <- filter(it, form == "WG"); J <- n_distinct(wg$item)
  kids <- wg |> distinct(ckey, age) |> count(ckey) |> filter(n >= 2) |> pull(ckey)
  prop <- function(d, v) d |> filter(ckey %in% kids, item %in% wg$item) |> group_by(ckey, age, item) |>
    summarise(y = any(.data[[v]]), .groups = "drop") |> group_by(ckey, age) |>
    summarise(v = sum(y) / J, .groups = "drop")
  bind_rows(flag(prop(wg, "U")) |> mutate(row = ROWS[1]),
            flag(prop(wg, "P")) |> mutate(row = ROWS[2]),
            flag(prop(it, "P")) |> mutate(row = ROWS[3])) |> mutate(dataset = u$slug)
})) |> mutate(row = factor(row, ROWS), dataset = factor(dataset, COMP$slug))

draw <- function(TR, title, file) {
  cat("\n==", title, "\n")
  TR |> group_by(dataset, row) |>
    summarise(children = n_distinct(ckey), with_3plus = sum(table(ckey) >= 3), forms = n(), forms_removed = sum(!keep),
              children_red = n_distinct(ckey[bad]), over_95pct = sum(v > .95), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
  p <- ggplot(mapping = aes(age, v, group = ckey)) +
  geom_line(data = filter(TR, !bad), colour = "grey45", alpha = 0.25, linewidth = 0.25) +
  geom_line(data = filter(TR, bad), colour = "#d7191c", alpha = 0.7, linewidth = 0.4) +
  geom_point(data = filter(TR, !keep), colour = "#d7191c", size = 0.8) +
  facet_grid(row ~ dataset, scales = "free_x", switch = "y",
             labeller = labeller(dataset = c(thal = "English (Thal)", marchman = "English (Marchman)",
                                             norwegian = "Norwegian", japanese = "Japanese"))) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Age (months)", y = NULL,
       title = title,
       subtitle = "Proportion of WG words. Red = children the current filter catches in that row; dots = forms it would remove") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold"), strip.placement = "outside",
        panel.grid.minor = element_blank(), panel.spacing = unit(0.9, "lines"),
        plot.title = element_text(size = 11, face = "bold"))
out <- here("studies", "bayes_long", file)
ggsave(out, p, width = 12, height = 8.5, dpi = 150, bg = "white"); cat("wrote", out, "\n")
}
new <- trajectories("newkey"); old <- trajectories("oldkey")
draw(new, "Children with 2+ Words & Gestures forms, nothing removed", "comprehension_spaghetti.png")
draw(old, "Same plot with the child key the current bundles use", "comprehension_spaghetti_oldkey.png")
if (nzchar(Sys.getenv("SPAG_DEBUG"))) saveRDS(list(new = new, old = old, langs = langs), Sys.getenv("SPAG_DEBUG"))
