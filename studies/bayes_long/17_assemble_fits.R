## 17_assemble_fits.R -- put every fit the paper reads into ONE folder, after the child-key
## correction of Dec 2026 (journal/experiments.md A9). The build scripts all read
## fits/bayes_long; before this, the corrected fits were spread over three folders.
##
## Rules, applied per fit (all of a fit's files come from one source, never mixed):
##   1. the Dec 2026 refits (corrected samples, and the centred refits of unchanged samples);
##   2. else the first corrected fits (Marchman and Norwegian 3+, M0-M3);
##   3. else, for Thal, Smith and Japanese ONLY, the original fits. Their data did not change
##      (checked below against bundles rebuilt with the corrected key).
## No Marchman, Norwegian or pooled-model file is ever taken from the original folder.
## Filter variants whose sample equals the main one reuse the main M3 fit (checked below).
##
## Usage: Rscript studies/bayes_long/17_assemble_fits.R <original dir> <output dir>
##   with fits/bayes_long_keyfix and fits/bayes_long_refits beside them. Writes MANIFEST.csv.
suppressPackageStartupMessages(library(here))
a <- commandArgs(trailingOnly = TRUE); OLD <- a[1]; OUT <- a[2]
KEY <- here("fits", "bayes_long_keyfix"); REF <- here("fits", "bayes_long_refits")
stopifnot(dir.exists(OLD), dir.exists(KEY), dir.exists(REF), !dir.exists(OUT))
dir.create(file.path(OUT, "summaries"), recursive = TRUE)
SAME <- c("thal", "smith", "japanese")                       # samples the correction left alone
man <- data.frame(file = character(), source = character(), note = character())
put <- function(from, to, src, note = "") { stopifnot(file.copy(from, to, copy.date = TRUE))
  man[nrow(man) + 1, ] <<- list(sub(paste0(OUT, "/"), "", to, fixed = TRUE), src, note) }
sdat <- function(f) readRDS(f)$stan_data
same_data <- function(f, g) { x <- sdat(f); y <- sdat(g)
  all(vapply(c("y", "aa", "jj", "admin_age", "admin_to_child"), function(v) identical(x[[v]], y[[v]]), NA)) }

## ---- bundles -----------------------------------------------------------------------
for (s in SAME) for (sfx in c("", "_a3")) { f <- sprintf("bundle_%s%s.rds", s, sfx)
  if (!same_data(file.path(OLD, f), file.path(KEY, f))) stop(f, ": data differ between original and corrected key") }
for (f in list.files(KEY, "^bundle_")) put(file.path(KEY, f), file.path(OUT, f), "bayes_long_keyfix")
for (f in list.files(OLD, sprintf("^bundle_(%s)", paste(SAME, collapse = "|"))))
  if (!file.exists(file.path(OUT, f)) && !grepl("_fcv", f)) put(file.path(OLD, f), file.path(OUT, f), "original", "sample unchanged")

## ---- fits ---------------------------------------------------------------------------
SUF <- "(\\.summary\\.rds|\\.diag\\.rds|\\.draws\\.rds|\\.loo\\.rds|_child\\.csv|_psi\\.csv|_child\\.rds|\\.rds)$"
tags <- function(d) { f <- list.files(d); unique(sub(SUF, "", f[grepl("\\.summary\\.rds$|_fcv[0-9a-z]*_m[0-9a-z]+\\.rds$", f)])) }
files_of <- function(d, t) { f <- list.files(d); f[sub(SUF, "", f) == t] }
done <- character()
take <- function(d, src, keep, note = "") for (t in setdiff(tags(d), done)) if (keep(t)) {
  for (f in files_of(d, t)) { stopifnot(file.size(file.path(d, f)) > 0)
    put(file.path(d, f), file.path(OUT, "summaries", f), src, note) }
  done <<- c(done, t) }
take(file.path(REF, "summaries"), "bayes_long_refits", function(t) !grepl("^comp_|_orig$", t))
take(file.path(KEY, "summaries"), "bayes_long_keyfix", function(t) TRUE)
take(file.path(OLD, "summaries"), "original",
     function(t) grepl(sprintf("^(%s)_", paste(SAME, collapse = "|")), t) && !grepl("_fcv|_c2$", t), "sample unchanged")

## ---- filter variants with the main sample: reuse the main M3 fit -------------------------
for (s in c(SAME, "marchman", "norwegian")) for (q in c("qcnone", "qcloose", "qctight")) {
  t <- sprintf("%s_a3_%s_m3", s, q); b <- file.path(OUT, sprintf("bundle_%s_a3_%s.rds", s, q))
  main <- file.path(OUT, sprintf("bundle_%s_a3.rds", s))
  if (!file.exists(b)) next
  if (same_data(b, main)) {
    if (t %in% done) { file.remove(file.path(OUT, "summaries", files_of(file.path(OUT, "summaries"), t)))
      man <- man[!grepl(paste0("summaries/", t, "[._]"), man$file), ] }
    for (f in files_of(file.path(OUT, "summaries"), sprintf("%s_a3_m3", s)))
      put(file.path(OUT, "summaries", f), file.path(OUT, "summaries", sub(sprintf("%s_a3_m3", s), t, f, fixed = TRUE)),
          man$source[man$file == file.path("summaries", f)], "same sample as main: main M3 fit reused")
  } else if (!(t %in% done)) stop(t, ": sample differs from main and no fit found")
}
man <- man[order(man$file), ]; write.csv(man, file.path(OUT, "MANIFEST.csv"), row.names = FALSE)
bad <- man$file[grepl("^(summaries/)?(bundle_)?(marchman|norwegian|pool)", man$file) & man$source == "original"]
stopifnot(length(bad) == 0)
cat(sprintf("%d files: %s\n", nrow(man), paste(names(table(man$source)), table(man$source), collapse = ", ")))
print(table(man$note[man$note != ""]))
