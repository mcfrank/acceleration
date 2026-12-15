## child_key.R -- which Wordbank administrations belong to the same child.
##
## study_internal_id is unique only within a contributing study, and one Wordbank
## `dataset_name` can pool several studies that each number their children from 1. Keying on
## dataset_name + study_internal_id (00_prepare_bundles.R, 2026-08 to 2026-12) therefore
## merged different children. Wordbank's own child_id has the opposite fault: it never links a
## child's WG and WS forms in Norwegian or Japanese.
##
## id_space() names the set of administrations within which study_internal_id identifies one
## child. Two origin studies share a space only where linked forms agree on traits that do not
## change (sex, birth order) and on age-adjusted vocabulary. Evidence, 2026-12, for pairs of
## consecutive forms joined across studies (same sex / same birth order / vocabulary r):
##   linked:  Norwegian longitudinal WG + WS          1.00 / 1.00 / .86   n = 161
##            Marchman Norming WG + Dallas WS         1.00 / 1.00 / .69   n = 53
##            Marchman Norming WG + Wisconsin WS      1.00 / 1.00 / .67   n = 20
##            Tsuji WG + WS (Japanese)                1.00 /  --  / .45   n = 37
##            Smith paper + electronic                 --  /  --  / .78   n = 196
##   not:     Marchman Norming2 WG + WS                --  /  .43 / -.03  n = 1765
##            Marchman Norming WG + Norming2 WG        .50 /  .42 / .04   n = 98
##            Marchman Norming WG + Norming2 WS        --  /  .34 / -.21  n = 109
##            Norwegian cross-sectional + longitudinal .51 /  .29 / .01   n = 125 (WG + WS)
id_space <- function(origin) dplyr::case_when(
  grepl("^Kristoffersen_longitudinal", origin) ~ "Kristoffersen_longitudinal",
  grepl("^Marchman_Norming_.*_WG$|^Marchman_Dallas_|^Marchman_Wisconsin_", origin) ~ "Marchman_Norming1",
  grepl("^Tsuji_", origin) ~ "Tsuji",
  grepl("^Smith_", origin) ~ "Smith",
  TRUE ~ origin)
