# Provenance — "Children, but not language models, show accelerating returns in vocabulary growth"

**What this is.** Every claim in the paper and supplement, traced to the cache object that
carries it, the script that produced that object, and the fits underneath. It doubles as
the **manifest for the repository split**: what moves to `acceleration` is what appears
here.

**How it was built.** Not by reading code. Every build script and a full render of all
three output targets were run under an R `trace()` on `readRDS`, `readLines`, `file`,
`gzfile`, `read.csv` and `readr::read_*`, logging every path opened. The manifest below is
what the build *actually touched* — 6,511 traced opens, reduced to 319 distinct project
paths. Grep had already proved unreliable: two scripts show no `fits/` reads under a regex
and plainly read fits.

**Last verified:** 2026-08-15, against `origin/master` of `standard_model_2`, where this
file was written at the split. Copied into this repository on 2026-09-18, when the
display-item numbering below was re-checked against the current supplement (unchanged).

**Updated 2026-12-29 (Claude Fable 5.2; not re-traced).** Sections 1 and 2 were brought up
to date for the December 2026 revision: the corrected child key and the refits that
followed, the comprehension and sigmoid-fit analyses, and the two panels that moved from
the main text to the supplement. This update was made by reading the scripts and the
supplement's chunks, not by re-running the trace, so the claim "nothing else is touched"
rests on the August trace plus the files listed as added below.

---

## 1. External inputs — the complete set

The entire manuscript build, from raw fits to rendered PDF/docx, needs exactly this:

| input | files | what it is |
|---|--:|---|
| `fits/bayes_long/` | 482 | Stan bundles (61), and in `summaries/` the posterior summaries, draws, diagnostics, LOO objects and psi/child exports (421). Assembled by `17_assemble_fits.R`; its `MANIFEST.csv` gives each file's source |
| `fits/bayes_long_comp/` | 28 | Stan bundles for the comprehension analysis (`00d_comprehension_bundles.R`) |
| `fits/bayes_long_refits/summaries/comp_*` | 186 | the comprehension fits |
| `fits/llm/ladder_bestval_finer.csv` | 1 | CHILDES developmental ladder, 10 seeds × 18 budgets |
| `fits/llm/register_bestval.csv` | 1 | BabyLM / ClimbMix composition control |
| `fits/llm/surprisal_gpt2_childes_seed{0,42,123}.csv` | 3 | per-word surprisal across checkpoints of three full training runs |
| `fits/llm/sigmoids/gpt2_childes_seed{0,42,123}_sigmoids.txt` | 3 | the stored sigmoid fits for those runs |
| `fits/english_word_freq.rds` | 1 | CHILDES unigram frequencies for the exposure axis |
| `data/harmonized/input_level.csv` | 1 | per-recording input rates (BabyView, SEEDLingS, AM2018, FMW2013) |
| `data/llm/cdi_freq_corpora.csv` | 1 | CDI word frequencies in the three language-model training corpora |
| `studies/input_estimation/validation_set.csv` | 1 | read by `build_cache_short.R` |
| `paper/cache/*.rds` | 36 | committed intermediates; the manuscript renders from these alone |

**Nothing else is touched** (August 2026 trace, plus the files added since, which are the
comprehension rows, the two `surprisal`/`sigmoids` rows and the two committed CSVs). Not
`fits/glmer_ladder`, `fits/io_anchored`, `fits/summaries`, `fits/io_pooled*`,
`studies/io_proc_glmer`, `studies/cross_sectional_demographics`, `model/`, or `data/`
beyond the two CSVs.

**The fits were corrected in December 2026.** The key that links a child's forms merged
different children in part of the Marchman and Norwegian samples (`child_key.R`). Those two datasets and the pooled
model were refitted on rebuilt samples; Thal, Smith and Japanese samples were unchanged,
and their fits were kept unless they missed the convergence criteria, in which case they
were refitted with the centred models. `fits/bayes_long/README.md` and `MANIFEST.csv`
(written by `17_assemble_fits.R`) record this file by file; `journal/experiments.md` A9
has the account.

Everything in the `fits/` rows above is archived publicly at
**<https://redivis.com/datasets/datapages.acceleration:a1c7>** (v2.0, 714 files, checked
by md5 after upload against [`fits_archive_manifest.csv`](fits_archive_manifest.csv),
which also records the folder each file belongs in). Earlier versions: v1.1 (315 files) is
the August 2026 fits with the old child key; v1.0 was the same without
`english_word_freq.rds`. `studies/bayes_long/18_archive_fits.R` stages, checks and
releases the archive.

## 2. Claim → display item → cache → script

### Main text

| claim | item | cache | produced by |
|---|---|---|---|
| The accumulator family, and what each rung predicts | Fig 1A | `fig1_fan$conceptual` | `build_cache_short.R` |
| M3 tracks five samples in three languages; M0/M1 cannot | Fig 1B | `fig1_fan` (`fan`, `ablations`, `spag_all`) | `build_cache_short.R` |
| Exposures needed per word fall with age; M0 predicts almost no decline | Fig 2 | `fig2_efficiency`, `si_fig2_m0` | `build_cache_short.R`, then `04_fig2_m0_counterfactual.R`, then `build_cache_short.R` again |
| κ ≈ 11–13 for children, ≈ 1 for LMs | Fig 3 | `fig6_llm_slopes` (`slopes`, `fig3`) | `build_cache_short.R` |
| κ for comprehension is also far above 1 | inline (`kap_comp_*`) | `si_comprehension` | `15_comprehension_compare.R` |
| Sample sizes, ages, N per dataset | inline | `si_inline`, `bayes_long_sample` | `build_cache_short.R`, `qc_exclusion_report.R` |

### Supplement

Items are named by their chunk label in `paper/supplemental.qmd`. Figure and table numbers
follow the order of the chunks in that file, and the main text's pointers are computed from
it (`si_ref()` in `paper/_setup_shared.R`), so a number written here would go stale.

| claim | chunk | cache | produced by |
|---|---|---|---|
| Cross-sectional data cannot separate level from slope | `fig-cross-sectional-confound` | *(none: self-contained simulation)* | the chunk itself |
| Dataset inventory | `tbl-datasets` | `si_datasets` | `build_cache_short.R` |
| Which children the QC filter removes | `fig-qc-removed` (not rendered: `include=FALSE`) | `qc_spaghetti_data` | `qc_exclusion_report.R` |
| Full LOO ladder, both admin thresholds | `tbl-loo` | `si_loo` | `build_cache_short.R` |
| Per-child acceleration does not forecast | `tbl-cv-depth` | `si_cv_depth` | `05_cv_depth_ladder.R` |
| Acceleration itself does forecast (M2 vs M2₀) | `tbl-cv-headline` | `si_cv_headline` | `08_cv_headline_report.R` |
| M3 matches a non-parametric GAMLSS fit | `fig-gamlss-overlay` | `si_gamlss` | `build_cache_si_gamlss.R` |
| κ robust across 2+/3+/pooled settings | `tbl-settings` | `si_settings` | `build_cache_si_settings.R` |
| κ robust to the exclusion filter | `tbl-qc-sensitivity` | `si_qc_sensitivity` | `06_qc_sensitivity_report.R` |
| Log-age beats linear age | `tbl-loglin` | `si_loglin` | `build_cache_short.R` |
| 2PL fits better; κ and AoA barely move | `tbl-2pl` | `si_2pl` | `03_compare_1pl_2pl.R` |
| κ is not an artifact of item selection | `fig-item-subset` | `si_item_subset` | `11_item_subset_report.R` |
| κ is far above 1 for words understood, too | `fig-comprehension`, `tbl-comprehension` | `si_comprehension` | `00d_comprehension_bundles.R`, the fits, then `15_comprehension_compare.R` |
| Per-child κ distributions | `fig-blup-hist`, `tbl-ranef` | `si_blups`, `si_ranef` | `build_cache_short.R` |
| Input rate is flat across development | `fig-input-age` | `si_input_stability` | `07_input_stability.R` |
| M0's implied AoA range is impossible | `fig-aoa-m0`, `tbl-aoa-m0` | `si_fig2_m0` | `04_fig2_m0_counterfactual.R` |
| For LMs, exposures needed per word do not fall with training input | `fig-lm-exposures`, `tbl-lm-acquisition` | `fig2_lm` | `studies/llm/lm_acquisition.R` (after the Fig 2 caches) |
| κ is not an artifact of the estimator | `fig-perword-4pl`, `tbl-perword-4pl` | `si_perword_4pl` | `10_perword_4pl.R` |
| The LM sigmoids fit well enough, and the estimator recovers a known κ | `fig-sigmoid`, `tbl-sigmoid` | `si_sigmoid` | `studies/llm/sigmoid_diagnostics.R` |
| The LM result is not GPT-2-specific | `fig-si-cb-arch` | `fig6_llm_slopes$slopes_cb_arch` | `build_cache_short.R` |
| Children vary in κ far more than LM seeds or data subsets do | `fig-variability` | `fig6_llm_slopes` (`vary`, `vary_cv`) | `build_cache_short.R` |

## 3. Traps — things that will bite whoever rebuilds this

**`qc_exclusion_report.R` cannot run offline.** It pulls Wordbank live and the endpoint it
uses (`https://langcog.github.io/wordbank-datapage//db_args`) currently returns 404, so it
fails outright. Its two outputs — `bayes_long_sample.rds` and `qc_spaghetti_data.rds` — are
committed, so the manuscript builds; but the sample sizes quoted in the main text and
the hidden `fig-qc-removed` cannot be re-derived from scratch until that endpoint is fixed or the script gains
a mirror fallback. `build_cache_short.R` reads its item list from a committed mirror
(`WB_MIRROR` → `paper/cache/wordbank_items_en_ws.rds`) and runs offline cleanly. Since 2026-12
it prefers the mirror even when online: the current Wordbank release renames three items, and
a live fetch drops them from Fig 2.

**`10_perword_4pl.R` silently truncates when run bare.** Its default argument is
`c("thal_a3", "marchman_a3")` — two of five datasets. Running `Rscript
studies/bayes_long/10_perword_4pl.R` with no arguments overwrites the five-dataset cache
with a two-dataset one, and nothing errors. It must be invoked with all five slugs. (This
was found the hard way while tracing.)

**Three caches have more than one producer.** `fig2_efficiency` is written by both
`build_cache_short.R` and `04_fig2_m0_counterfactual.R`; `fig6_llm_slopes` by both
`build_cache_short.R` and the input paper's `build_cache.R` (which lives in
`standard_model_2`, not here); `si_cv_headline` and
`bayes_long_sample` are read in `_setup_shared.R`. Run order matters, and the input
paper's `build_cache.R` must not be run after the split expecting the same file.

**The archive is flat; the scripts are not.** Redivis stores files by name with no folders,
and the comprehension analysis reads two folders (`fits/bayes_long_comp` for bundles,
`fits/bayes_long_refits/summaries` for fits) besides `fits/bayes_long`. Use the manifest to
put downloaded files back (the README has the code).

**Two fits have non-obvious names or origins.** `pool_a3_cm` is the pooled model the paper
uses (`pool_a3_cc` is the same model with slower sampling of the dataset means). The
Norwegian per-child file `norwegian_m3_child.csv` was computed from saved draws by
`16_child_from_saved.R`, because the job's own file reached the disk empty.

**`fig-cross-sectional-confound` depends on nothing.** It is a self-contained simulation with a fixed seed, so
it needs no fit and no data — worth knowing when checking whether the archive is complete.

## 4. What stays behind

The input paper keeps `paper/input_paper/`, `build_cache.R`, `build_input_cache.R`,
`studies/io_proc_glmer`, `studies/cross_sectional_demographics`, `studies/input_estimation`,
`studies/proc_dp`, `studies/io_pooled`, and the corresponding fits. Its `build_cache.R`
reads `fits/bayes_long` and `fits/llm` today; after the split it must either stop doing so
or vendor what it needs, since those directories move.

`journal/PROVENANCE.md` (data sources) and `journal/paper_models_provenance.md` (last
audited 2026-06-13) describe the **input paper** and stay with it. This file supersedes
them for anything concerning the acceleration paper.
