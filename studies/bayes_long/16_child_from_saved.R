## 16_child_from_saved.R -- rebuild a lost <tag>_m3_child.csv from the outputs that were saved.
## Given the population parameters and word difficulties (posterior medians), each child's
## (xi_i, kappa_i) has a two-dimensional posterior that can be computed on a grid, with no
## sampling. It leaves out uncertainty in the population parameters and difficulties, which is
## tiny here next to a child's own. Needed once: the Norwegian 2+ M3 job (56093479, 17 Dec 2026)
## finished normally but its per-child file reached the disk empty.
##
## Usage: Rscript 16_child_from_saved.R <bundle.rds> <summary dir> <tag, e.g. norwegian_m3> <out.csv> [check]
##   check: also compare with the sampler's own <tag>_child.csv in <summary dir>.
a <- commandArgs(trailingOnly = TRUE); b <- readRDS(a[1]); DIR <- a[2]; tag <- a[3]; out <- a[4]
sd0 <- b$stan_data
s <- as.data.frame(readRDS(file.path(DIR, paste0(tag, ".summary.rds")))); g <- function(v) s$median[s$variable == v]
psi <- read.csv(file.path(DIR, paste0(tag, "_psi.csv"))); dj <- psi$delta_j[order(psi$jj)]
stopifnot(length(dj) == sd0$J)
mu <- c(g("mu_xi"), g("kappa_pop")); sa <- g("sigma_a"); sb <- g("sigma_b")
P <- solve(matrix(c(sa^2, g("rho_ab")*sa*sb, g("rho_ab")*sa*sb, sb^2), 2))

## A form's log likelihood depends on the child only through theta: score*theta - G(theta), with
## G(theta) = sum over that form's words of log(1 + exp(theta - delta_j)). Tabulate G per word set.
items <- split(sd0$jj, sd0$aa); score <- as.vector(rowsum(sd0$y, sd0$aa))
sets <- vapply(items, function(j) paste(sort(j), collapse = ","), ""); u <- unique(sets)
TH <- seq(min(dj) - 45, max(dj) + 45, length.out = 20001)
G <- lapply(u, function(k) { d <- dj[as.integer(strsplit(k, ",")[[1]])]
  v <- rowSums(vapply(d, function(x) pmax(TH - x, 0) + log1p(exp(-abs(TH - x))), TH)); splinefun(TH, v) })
set_of <- match(sets, u); lt <- log(sd0$admin_age / sd0$a0)
forms <- split(seq_len(sd0$A), sd0$admin_to_child)

lp <- function(x, k, f) { v <- -0.5*(P[1,1]*(x-mu[1])^2 + 2*P[1,2]*(x-mu[1])*(k-mu[2]) + P[2,2]*(k-mu[2])^2)
  for (i in f) { th <- x + sd0$log_H + k*lt[i]; v <- v + score[i]*th - G[[set_of[i]]](th) }; v }
wq <- function(x, w) { cw <- cumsum(w)/sum(w); approx(cw - w/sum(w)/2, x, c(.5, .05, .95), rule = 2, ties = "ordered")$y }
one <- function(f) {
  nl <- function(p) -lp(p[1], p[2], f)
  o <- optim(optim(mu, nl, control = list(maxit = 2000))$par, nl, method = "BFGS", hessian = TRUE)
  V <- solve(o$hessian); z <- seq(-5.5, 5.5, length.out = 61)
  ## grid along the correlated axes, so narrow posteriors are still covered
  L <- t(chol(V)); gr <- expand.grid(z1 = z, z2 = z)
  x <- o$par[1] + L[1,1]*gr$z1; k <- o$par[2] + L[2,1]*gr$z1 + L[2,2]*gr$z2
  w <- exp((l <- lp(x, k, f)) - max(l)); h <- order(k)
  wx <- rowsum(w, gr$z1)[, 1]; c(wq(o$par[1] + L[1,1]*z, wx), wq(k[h], w[h])) }
R <- t(vapply(forms, one, numeric(6)))
ch <- b$child_ix[order(b$child_ix$ii), ]
child <- data.frame(ckey = ch$ckey, ii = ch$ii, n_admins = tabulate(sd0$admin_to_child, nbins = sd0$I),
  xi_median = R[,1], xi_q5 = R[,2], xi_q95 = R[,3], kappa_median = R[,4], kappa_q5 = R[,5], kappa_q95 = R[,6])
write.csv(child, out, row.names = FALSE)
cat(sprintf("%s: %d children, %d word sets, mean xi %.3f, mean kappa %.3f (kappa_pop %.3f), SD of kappa %.3f\n",
            tag, nrow(child), length(u), mean(child$xi_median), mean(child$kappa_median), mu[2], sd(child$kappa_median)))
if (length(a) > 4 && a[5] == "check") {
  t0 <- read.csv(file.path(DIR, paste0(tag, "_child.csv"))); t0 <- t0[match(child$ii, t0$ii), ]
  stopifnot(identical(as.character(t0$ckey), as.character(child$ckey)))
  for (v in names(child)[4:9]) { d <- child[[v]] - t0[[v]]
    cat(sprintf("  %-12s r %.6f  mean diff %+.3f  SD of diff %.3f  largest %.3f  (SD across children %.2f)\n",
                v, cor(child[[v]], t0[[v]]), mean(d), sd(d), max(abs(d)), sd(t0[[v]]))) }
}
