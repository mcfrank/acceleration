# Input-rate estimate

`validation_set.csv` is a copy of the file of the same name in the `standard_model_2`
repository (`studies/input_estimation/`, commit `ac4a596`, 2026-06-10), where the scripts
that build it live. It was copied here in December 2026 because
`paper/build_cache_short.R` reads it and could not run without it.

Only the row whose `source` starts with `POOLED` is used: 1,537.2 adult-to-child tokens per
waking hour over 42 children (Sperry et al. 2019 plus Hart & Risley), SD of the log rate
0.534. At 365 waking hours a month that is 561,000 tokens a month. Figs 2 and 3 both use it.
`citation_path` entries refer to PDFs in `standard_model_2`.
