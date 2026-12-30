## _helpers.R — thin shared utilities sourced by standard_model.qmd.
## Most plotting and data manipulation lives inline in the chunks; this
## file just holds palettes, label maps, and the Figure 1 schematic
## (kept here because the panel layout is verbose).

# ---- palettes & labels ------------------------------------------------
# By-study units (English split into Thal/Smith/Marchman) plus the legacy
# whole-language keys (kept for any non-ladder reference).
LANG_PAL <- c("thal"             = "#E69F00",
              "smith"            = "#009E73",
              "marchman"         = "#CC79A7",
              "english_american" = "#E69F00",
              "norwegian"        = "#56B4E9",
              "french_quebecois" = "#009E73",
              "japanese"         = "#D55E00",
              "finnish"          = "#CC79A7",
              "english_british"  = "#999999")

LANG_LABELS <- c("thal"             = "English (Thal)",
                 "smith"            = "English (Smith)",
                 "marchman"         = "English (Marchman)",
                 "english_american" = "English (American)",
                 "norwegian"        = "Norwegian",
                 "french_quebecois" = "French (Quebecois)",
                 "japanese"         = "Japanese",
                 "finnish"          = "Finnish",
                 "english_british"  = "English (British)")

STUDY_PAL <- c("BabyView"  = "#E69F00",
               "SEEDLingS" = "#56B4E9",
               "AM2018"    = "#009E73",
               "FMW2013"   = "#D55E00")

# Wordbank quantile palette (matches glmer_ladder/04b_plot.R) — used in
# Fig 1 schematic + Fig 2 model ladder so the 10/25/50/75/90 quantile
# fans line up visually across the manuscript.
# Okabe-Ito. The previous ramp paired green (50th) with red (90th) -- the classic
# colour-vision failure pair, and measured as the
# worst pair in the figure: under simulated deuteranopia those two sat at dE 13.8 in CIE
# Lab, where anything under ~15 starts to be confusable. This ordering keeps the same
# low-to-high blue-to-warm direction and lifts the worst case to 17.6 with no green.
# Ordered ramps that score higher (RdYlBu 28.4, viridis 18.2) all place a near-white
# colour at one end -- in RdYlBu that lands on the emphasised median.
WORDBANK_PALETTE <- c("0.1"  = "#0072B2",   # blue
                      "0.25" = "#56B4E9",   # sky blue
                      "0.5"  = "#CC79A7",   # reddish purple
                      "0.75" = "#E69F00",   # orange
                      "0.9"  = "#D55E00")   # vermillion

# The five main-text by-study units (English split into its 3 datasets)
PAPER_LANGS <- c("thal", "smith", "marchman", "norwegian", "japanese")

# ---- exposures at acquisition (main-text Fig 2, SI fig-lm-exposures) ----
# One panel per word class: exposures to a word by the time it is acquired, against when
# that is. Children (main text) and language models (SI) are drawn by the same function on
# the same y-range, so the two figures compare directly.
ACQ_NICE <- c("nouns" = "Nouns", "action words" = "Action Words",
              "descriptive words" = "Descriptive Words", "function words" = "Function Words")
# Tol muted rather than Okabe-Ito. Fig 1B's percentile bands already own the Okabe-Ito
# blue/sky/pink/orange slots, and colour there encodes an ORDERED quantity; reusing those
# same hues here for nominal word classes made the two figures read as one encoding.
# Chosen by search over colourblind-safe candidates: within-palette separability is
# unchanged (worst dE 20.6 vs 20.7 before) while the worst-case distance from the Fig 1B
# ramp goes from 0.0 -- literally the same hexes -- to 13.0. Clears black (30.8) and the
# context grey (27.8). All dE are CIE Lab, worst case over normal/deutan/protan/tritan.
ACQ_PAL <- c("nouns" = "#117733", "action words" = "#CC6677",
             "descriptive words" = "#999933", "function words" = "#882255")
ACQ_YLIM <- c(8, 1e6)                 # shared, so exposure counts compare across the two figures
acq_in_y <- function(d) dplyr::filter(d, N_word >= ACQ_YLIM[1], N_word <= ACQ_YLIM[2])
# Words to label: the k most extreme on each axis end WITHIN each class. Pooled, the budget
# went to whichever class had the extreme values. k = 1 because four panels per row are
# ~1.7in wide.
acq_extremes <- function(d, x, y, k = 1) d |> dplyr::group_by(lexical_class) |>
  dplyr::group_modify(~ dplyr::bind_rows(
    dplyr::slice_min(.x, .data[[x]], n = k, with_ties = FALSE), dplyr::slice_max(.x, .data[[x]], n = k, with_ties = FALSE),
    dplyr::slice_min(.x, .data[[y]], n = k, with_ties = FALSE), dplyr::slice_max(.x, .data[[y]], n = k, with_ties = FALSE)) |>
    dplyr::distinct(word, .keep_all = TRUE)) |> dplyr::ungroup()
# d: one row per word with lexical_class, N_word (exposures at acquisition) and the column
# named in x (when it is acquired). fit_lab: the legend name of the fitted lines.
acq_panel <- function(d, x, fit_lab) {
  d <- dplyr::mutate(d, x = .data[[x]])
  ggplot(d, aes(x, N_word)) +
    ## Every word repeated in grey behind each panel. Without it each facet looks like the
    ## whole dataset and the reader loses that function words sit ~2 orders of magnitude
    ## above nouns.
    geom_point(data = dplyr::select(d, -lexical_class), colour = "grey85", alpha = 0.6, size = 0.5) +
    geom_point(aes(colour = lexical_class), alpha = 0.55, size = 0.9) +
    ## se = TRUE: split by class, the descriptive-words slope is not resolved for children
    ## (n = 62; 95% CI contains the M0 slope). The band says so.
    geom_smooth(aes(colour = lexical_class, fill = lexical_class, linetype = fit_lab),
                method = "lm", se = TRUE, linewidth = 0.8, formula = y ~ x, alpha = 0.18) +
    ggrepel::geom_text_repel(data = acq_extremes(d, "x", "N_word"),
                             aes(label = sub("[ ]*\\(.*\\)$", "", word)), size = 2.5,
                             max.overlaps = Inf, min.segment.length = 0, seed = 1,
                             segment.size = 0.2, segment.colour = "grey50") +
    facet_wrap(~ lexical_class, nrow = 1, labeller = as_labeller(ACQ_NICE)) +
    scale_y_log10(labels = scales::label_number(big.mark = ","),
                  breaks = 10^(1:6), limits = ACQ_YLIM) +
    ## no colour key: the facet strip names the class, so a legend would only repeat it
    scale_colour_manual(values = ACQ_PAL, guide = "none") +
    scale_fill_manual(values = ACQ_PAL, guide = "none") +
    scale_linetype_manual(values = c("Accelerating (M3)" = "solid", "Language models" = "solid",
                                     "Pure accumulator (M0)" = "dashed"),
                          name = NULL) +
    guides(linetype = guide_legend(override.aes = list(colour = "black", fill = NA))) +
    theme_minimal(base_size = 9) +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          panel.grid.minor = element_blank(), plot.margin = margin(12, 6, 2, 4),
          strip.text = element_text(face = "bold", size = 9))
}

# ---- Figure 1 schematic ----------------------------------------------
# Stand-alone illustrative ggplot — no data needed; pure model display.
make_fig1_schematic <- function() {
  age <- seq(8, 30, length.out = 80)
  a0  <- 19
  L   <- log(age / a0)

  variants <- list(
    list(name = "(A) pure accumulator", xi = 0, kappa = 1,
         eq = r"($\theta = \log(r) + \log(t)$)"),
    list(name = "(B) + efficiency variance", xi = c(-1.5, 0, 1.5), kappa = 1,
         eq = r"($\theta = \log(\alpha_i) + \log(r) + \log(t)$)"),
    list(name = "(C) + acceleration", xi = c(-1.5, 0, 1.5), kappa = 2.5,
         eq = r"($\theta = \log(\alpha_i) + \log(r) + \kappa\,\log(t)$)"),
    list(name = "(D) + per-kid acceleration", xi = c(-1.5, 0, 1.5),
         kappa = c(1.5, 2.5, 3.5),
         eq = r"($\theta = \log(\alpha_i) + \log(r) + \kappa_i\,\log(t)$)"),
    list(name = "(E) + per-kid input variance", xi = c(-1.5, 0, 1.5),
         kappa = c(1.5, 2.5, 3.5), input = c(-0.6, 0, 0.6),
         eq = r"($\theta = \log(\alpha_i) + \log(r_i) + \kappa_i\,\log(t)$)")
  )

  build_panel <- function(v) {
    xi  <- if (length(v$xi)    == 1) rep(v$xi,    3) else v$xi
    kap <- if (length(v$kappa) == 1) rep(v$kappa, 3) else v$kappa
    inp <- if (is.null(v$input)) rep(0, 3) else v$input
    qd  <- bind_rows(lapply(seq_along(xi), function(i) {
      data.frame(quantile = c("25%", "50%", "75%")[i], age = age,
                 theta = xi[i] + inp[i] + kap[i] * L)
    }))
    qd$quantile <- factor(qd$quantile, levels = c("25%", "50%", "75%"))
    ggplot(qd, aes(age, theta, color = quantile, linetype = quantile)) +
      geom_line(linewidth = 0.7) +
      annotate("label", x = 8.5, y = 7.5, hjust = 0, vjust = 1, size = 2.6,
               label.size = 0, fill = scales::alpha("white", 0.7),
               label = latex2exp::TeX(v$eq, output = "character"),
               parse = TRUE) +
      scale_color_manual(values = c("25%" = "#888888", "50%" = "black",
                                    "75%" = "#888888"),
                         name = "child quantile") +
      scale_linetype_manual(values = c("25%" = "dashed", "50%" = "solid",
                                       "75%" = "dotted"),
                            name = "child quantile") +
      coord_cartesian(ylim = c(-3, 8)) +
      labs(x = "age (months)", y = expression(theta[i](t)),
           title = v$name) +
      theme_minimal(base_size = 9) +
      theme(plot.title = element_text(size = 9, face = "bold"),
            legend.position = "bottom",
            plot.margin = margin(2, 4, 2, 4))
  }

  patchwork::wrap_plots(lapply(variants, build_panel), ncol = 5) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}
