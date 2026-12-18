## 14_centred_density_check.R -- does each centred model (<name>_c.stan; m_pool_cc.stan for the
## pooled model) define the same posterior as its original? Also checks m_pool_cm.stan, which moves
## the pooled model's dataset means to sample averages, against m_pool_cc.stan.
##
## At any point the two log densities must differ only by the log Jacobian of the change of
## variables (standardized offsets -> effects) plus a constant:
##   lp_centred - lp_original + log|d effects / d offsets| = const
## Evaluated with CmdStan's log_prob method at random points. Stops with an error if any
## pair fails.
##
## Usage: Rscript studies/bayes_long/14_centred_density_check.R <slug> [original model]   (in a Slurm job)
suppressPackageStartupMessages(library(cmdstanr))
slug <- commandArgs(trailingOnly = TRUE)[1]
sd0  <- readRDS(file.path("fits", "bayes_long", sprintf("bundle_%s.rds", slug)))$stan_data
I <- sd0$I; J <- sd0$J
## The pooled model needs a dataset label per child and word; two arbitrary halves will do.
child_ds <- rep(1:2, length.out = I); item_ds <- rep(1:2, length.out = J)
## One data list for every model: Stan ignores entries a model does not declare.
dat  <- c(sd0[c("N","A","I","J","aa","jj","y","admin_to_child","admin_age","log_H","a0")],
          list(grainsize = sd0$N, mu_xi_prior_mean = -6, mu_xi_prior_sd = 5, delta_prior_mean = 0,
               delta_prior_sd = 5, sigma_a_prior_sd = 3, sigma_b_prior_sd = 5, tau_delta_prior_sd = 5,
               sigma_lambda_prior_sd = 0.5, D = 2, child_ds = child_ds, item_ds = item_ds,
               log_sa_prior_mean = log(1.5), log_sa_prior_sd = 1, log_sb_prior_mean = log(5),
               log_sb_prior_sd = 1, s_scale_prior_sd = 0.5))
dir  <- tempfile("lp"); dir.create(dir)
datf <- file.path(dir, "data.json"); write_stan_json(dat, datf)

log_prob <- function(exe, pars) {
  parf <- file.path(dir, "pars.json"); out <- file.path(dir, "lp.csv")
  write_stan_json(pars, parf)
  status <- system2(exe, c("log_prob", paste0("constrained_params=", parf), "jacobian=0",
                           "data", paste0("file=", datf), "output", paste0("file=", out), "sig_figs=15"),
                    stdout = FALSE)
  stopifnot(status == 0)
  x <- read.csv(out, comment.char = "#", check.names = FALSE)
  x[[grep("^lp", names(x))[1]]]
}
chol2 <- function(rho) matrix(c(1, rho, 0, sqrt(1 - rho^2)), 2)

## Each returns list(shared, original-only, centred-only, log Jacobian) at a random point.
word <- function() { tau <- runif(1, 0.5, 3); raw <- rnorm(J)
  list(list(tau_delta = tau), list(delta_j_raw = raw), list(delta_j_c = tau * raw), J * log(tau)) }
child1 <- function() { s <- runif(1, 0.5, 4); z <- rnorm(I)
  list(list(sigma_a = s), list(a_raw = z), list(a_c = s * z), I * log(s)) }
child2 <- function() { s <- c(runif(1, 0.5, 4), runif(1, 1, 8)); L <- chol2(runif(1, -0.8, 0.8)); z <- matrix(rnorm(2*I), 2)
  list(list(sigma_child = s, L_child = L), list(z_child = z), list(child_c = t(diag(s) %*% L %*% z)),
       I * (sum(log(s)) + log(L[2, 2]))) }
lam <- function() { s <- runif(1, 0.1, 0.6); raw <- rnorm(J)
  list(list(sigma_lambda = s), list(log_lambda_raw = raw), list(log_lambda_c = s * raw), J * log(s)) }
pop <- function(d = TRUE) list(c(list(mu_xi = rnorm(1, -9, 1)), if (d) list(delta = rnorm(1, 10, 2))), list(), list(), 0)
pool <- function() {
  ls <- cbind(log(runif(2, 0.5, 4)), log(runif(2, 1, 8))); L <- lapply(runif(2, -0.8, 0.8), chol2)
  tau <- runif(2, 0.5, 3); z <- matrix(rnorm(2*I), 2); raw <- rnorm(J)
  cc <- t(sapply(1:I, function(i) { d <- child_ds[i]; drop(diag(exp(ls[d, ])) %*% L[[d]] %*% z[, i]) }))
  Larr <- array(NA_real_, c(2, 2, 2)); for (d in 1:2) Larr[d, , ] <- L[[d]]
  list(list(mu_xi = rnorm(2, -9, 1), delta = rnorm(2, 10, 2), m_a = 0.5, s_a = 0.4, log_sigma_a = ls[, 1],
            m_b = 1.5, s_b = 0.4, log_sigma_b = ls[, 2], L_child = Larr, tau_delta = tau),
       list(z_child = z, delta_j_raw = raw), list(child_c = cc, delta_j = tau[item_ds] * raw),
       sum(sapply(1:I, function(i) { d <- child_ds[i]; sum(ls[d, ]) + log(L[[d]][2, 2]) })) + sum(log(tau[item_ds])))
}
## m_pool_cc -> m_pool_cm: the dataset means shift by the sample averages (Jacobian 1).
pool_means <- function() {
  p <- pool(); cc <- p[[3]]$child_c; dj <- p[[3]]$delta_j; keep <- setdiff(names(p[[1]]), c("mu_xi", "delta"))
  avg <- function(x, g) as.vector(tapply(x, g, mean))
  list(c(p[[1]][keep], p[[3]]), p[[1]][c("mu_xi", "delta")],
       list(mu_xi_s = p[[1]]$mu_xi + avg(cc[, 1], child_ds) - avg(dj, item_ds),
            delta_s = p[[1]]$delta + avg(cc[, 2], child_ds)), 0)
}
MODELS <- list(
  m0_accumulator   = function() list(pop(FALSE), word()),
  m1_acceleration  = function() list(pop(), word()),
  m2_efficiency    = function() list(pop(), word(), child1()),
  m2_efficiency_k1 = function() list(pop(FALSE), word(), child1()),
  m3_full          = function() list(pop(), word(), child2()),
  m3_full_lin      = function() list(pop(), word(), child2()),
  m3_2pl           = function() list(pop(), word(), child2(), lam()),
  m_pool_c         = function() list(pool()),
  m_pool_cc        = function() list(pool_means()))
only <- commandArgs(trailingOnly = TRUE)[2]
if (!is.na(only)) { stopifnot(only %in% names(MODELS)); MODELS <- MODELS[only] }
CENTRED <- sub("m_pool_cc_c", "m_pool_cm", sub("m_pool_c_c$", "m_pool_cc", paste0(names(MODELS), "_c")))
exe <- function(m) cmdstan_model(file.path("studies", "bayes_long", "stan", paste0(m, ".stan")),
                                 cpp_options = list(stan_threads = TRUE))$exe_file()

set.seed(1)
ok <- mapply(function(m, mc) {
  e <- exe(m); ec <- exe(mc)
  r <- replicate(6, {
    p <- MODELS[[m]](); part <- function(k) do.call(c, lapply(p, `[[`, k))
    lp <- log_prob(e, c(part(1), part(2))); lpc <- log_prob(ec, c(part(1), part(3)))
    c(lp, lpc - lp + sum(part(4)))
  })
  spread <- diff(range(r[2, ]))
  cat(sprintf("%-17s vs %-19s spread of the constant %.2g (log densities range over %.3g)  %s\n",
              m, mc, spread, diff(range(r[1, ])), if (spread < 1e-4) "PASS" else "FAIL"))
  spread < 1e-4
}, names(MODELS), CENTRED)
stopifnot(all(ok))
cat("PASS: all models checked define the same posterior as their originals\n")
