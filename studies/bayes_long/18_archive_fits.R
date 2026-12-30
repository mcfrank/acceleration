## 18_archive_fits.R -- put the fits the paper reads on Redivis (datapages.acceleration).
##
## The archive is four tables of files: stan_fits (bundles, summaries, draws, diagnostics,
## per-child and per-word exports), loo_objects (pointwise LOO; large), lm_ladders
## (language-model curves) and word_frequencies. Redivis stores files flat, by name, so
## journal/fits_archive_manifest.csv records the folder each file belongs in, with its size
## and md5. The README's download code uses that file to put everything back.
##
## Usage, from the repository root (needs a Redivis login with edit rights on the dataset):
##   Rscript studies/bayes_long/18_archive_fits.R manifest   # list local files -> manifest
##   Rscript studies/bayes_long/18_archive_fits.R stage      # upload to the draft version
##   Rscript studies/bayes_long/18_archive_fits.R verify     # draft == manifest? (names, md5)
##   Rscript studies/bayes_long/18_archive_fits.R release "notes"   # verify, then release
##
## stage can be rerun: it skips files already in the draft with the right md5. Files go up
## one at a time: the client's parallel mode stalled for half an hour here (Dec 2026). Redivis has
## no call to remove one file, and a new version starts with the previous version's files,
## so a table holding files that are not in the manifest is deleted from the draft and made
## again. Released versions are never changed by any of this.
suppressPackageStartupMessages({library(here); library(redivis)})
DATASET  <- "acceleration:a1c7"
MANIFEST <- here("journal", "fits_archive_manifest.csv")
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c("manifest", "stage", "verify", "release"))

## ---- what goes in the archive ------------------------------------------------------
## Everything in fits/bayes_long (assembled by 17_assemble_fits.R), the comprehension fits
## (15_comprehension_compare.R reads them from two folders), and the language-model files
## the build reads. LM_FILES is a list, not a pattern: fits/llm also holds training
## manifests that no script here reads.
LM_FILES <- c("ladder_bestval_finer.csv", "ladder_bestval.csv", "disjoint_bestval.csv",
              "register_bestval.csv", "ladder_kappa_summary.csv", "pilot_slope_summary.csv",
              "cdi_coverage.csv", "pilot_cdi_coverage.csv", "smoke_surprisal.csv",
              sprintf("surprisal_gpt2_childes_%s.csv", c("seed0", "seed42", "seed123", "chunkA_seed42", "chunkB_seed42")),
              sprintf("sigmoids/gpt2_childes_seed%d_sigmoids.txt", c(0, 42, 123)))

local_files <- function() {
  one <- function(folder, pattern = NULL, files = NULL) {
    f <- if (is.null(files)) list.files(here(folder), pattern) else files
    f <- f[!dir.exists(here(folder, f))]
    data.frame(folder = dirname(file.path(folder, f)), file = basename(f))
  }
  m <- rbind(one("fits/bayes_long", "^bundle_"), one("fits/bayes_long/summaries"),
             one("fits/bayes_long_comp", "^bundle_"), one("fits/bayes_long_refits/summaries", "^comp_"),
             one("fits/llm", files = LM_FILES), one("fits", files = "english_word_freq.rds"))
  path <- here(m$folder, m$file); stopifnot(file.exists(path), !duplicated(m$file))
  m$table <- ifelse(m$folder == "fits", "word_frequencies", ifelse(grepl("^fits/llm", m$folder), "lm_ladders",
             ifelse(grepl("[.]loo[.]rds$", m$file), "loo_objects", "stan_fits")))
  m$size <- file.size(path); m$md5 <- unname(tools::md5sum(path))
  ## where each fits/bayes_long file came from (original fit, or which refit)
  src <- read.csv(here("fits", "bayes_long", "MANIFEST.csv"))
  m$source <- src$source[match(sub("^fits/bayes_long/", "", file.path(m$folder, m$file)), src$file)]
  m$source[is.na(m$source)] <- ifelse(grepl("^(bundle_)?comp_", m$file[is.na(m$source)]), "comprehension", "")
  m[order(m$table, m$folder, m$file), c("table", "file", "folder", "size", "md5", "source")]
}

if (mode == "manifest") {
  m <- local_files(); write.csv(m, MANIFEST, row.names = FALSE)
  print(aggregate(cbind(files = 1, MB = size / 1e6) ~ table, m, function(x) round(sum(x))))
  quit(save = "no")
}

## ---- the draft version -------------------------------------------------------------
m <- read.csv(MANIFEST); m$source[is.na(m$source)] <- ""
now <- local_files()
stopifnot("local files differ from the manifest: rerun 'manifest'" = identical(m$md5, now$md5) && identical(m$file, now$file))
org <- redivis$organization("datapages")
draft <- org$dataset(DATASET, version = "next")
if (!draft$exists()) { stopifnot(mode == "stage"); org$dataset(DATASET)$create_next_version() }
hex <- function(v) vapply(v, function(x) paste(sprintf("%02x", as.integer(openssl::base64_decode(x))), collapse = ""), "")
index <- function(tb) {             # the files a table holds now; empty tables cannot be read
  tb$get(); if (tb$properties$numRows == 0) return(data.frame(file = character(), md5 = character()))
  d <- as.data.frame(tb$to_data_frame(max_results = 1e6)); data.frame(file = d$file_name, md5 = hex(d$md5_hash))
}
check <- function() {               # one row per table: does the draft hold exactly the manifest?
  do.call(rbind, lapply(unique(m$table), function(t) {
    want <- m[m$table == t, ]; tb <- draft$table(t); have <- if (tb$exists()) index(tb) else index0
    data.frame(table = t, manifest = nrow(want), draft = nrow(have), missing = sum(!want$file %in% have$file),
               extra = sum(!have$file %in% want$file), wrong_md5 = sum(want$md5 != have$md5[match(want$file, have$file)], na.rm = TRUE))
  }))
}
index0 <- data.frame(file = character(), md5 = character())

if (mode == "stage") for (t in unique(m$table)) {
  want <- m[m$table == t, ]; tb <- draft$table(t)
  have <- if (tb$exists()) index(tb) else index0
  if (any(!have$file %in% want$file)) {          # stale files: start the table again
    message(t, ": ", sum(!have$file %in% want$file), " files not in the manifest; recreating the table")
    desc <- tb$properties$description; tb$delete(); tb <- draft$table(t)
    tb$create(description = desc, is_file_index = TRUE); have <- index0
  } else if (!tb$exists()) tb$create(is_file_index = TRUE)
  for (try in 1:6) {
    todo <- want[!(want$file %in% have$file & want$md5 == have$md5[match(want$file, have$file)]), ]
    if (!nrow(todo)) break
    message(t, ": ", nrow(todo), " files to upload (", round(sum(todo$size) / 1e6), " MB), pass ", try)
    for (i in split(seq_len(nrow(todo)), cumsum(todo$size) %/% 1e8 * 1000 + (seq_len(nrow(todo)) - 1) %/% 200)) {
      tryCatch(tb$add_files(files = lapply(i, function(k) list(path = here(todo$folder[k], todo$file[k]), name = todo$file[k])), progress = FALSE, max_parallelization = 1),
               error = function(e) message("  upload error (will retry): ", substr(conditionMessage(e), 1, 120)))
      message("  ", t, ": batch of ", length(i), " sent")
    }
    Sys.sleep(20); tb <- draft$table(t); have <- index(tb)
  }
}

res <- check(); print(res)
ok <- all(res$missing == 0, res$extra == 0, res$wrong_md5 == 0, res$manifest == res$draft)
cat(if (ok) "PASS: the draft holds exactly the files in the manifest\n" else "FAIL: the draft does not match the manifest\n")
if (mode == "release") {
  notes <- commandArgs(trailingOnly = TRUE)[2]; stopifnot(ok, !is.na(notes), nzchar(notes))
  draft$release(release_notes = notes); ds <- org$dataset(DATASET); ds$get()
  cat("released as", ds$properties$version$tag, "\n")
}
if (!ok) quit(save = "no", status = 1)
