// CENTRED version of m3_2pl.stan -- the same model, priors and data (documented there), sampled in
// a different parameterization: child effects and word difficulties (and discriminations) are parameters
// themselves, not standardized offsets times their SDs. Each child and word has many responses,
// so the non-centred form mixes slowly and this one does not.
// 14_centred_density_check.R verifies that the two files define the same posterior.

functions {
  // eta = lambda_j * (admin_base_a - delta_j)
  //     = lambda_j * admin_base_a + item_neg_j,   item_neg_j = -lambda_j * delta_j
  // Keeping the per-item scale and offset precomputed preserves the O(A + J) then O(N)
  // structure of the 1PL models: one multiply and two lookups per observation.
  real partial_sum_lpmf(array[] int y_slice, int start, int end,
                        array[] int aa, array[] int jj,
                        vector admin_base, vector lambda, vector item_neg) {
    int ns = end - start + 1;
    vector[ns] eta;
    for (i in 1:ns) { int o = start + i - 1;
      eta[i] = lambda[jj[o]] * admin_base[aa[o]] + item_neg[jj[o]]; }
    return bernoulli_logit_lpmf(y_slice | eta);
  }
}

data {
  int<lower=1> N;
  int<lower=1> grainsize;
  int<lower=1> A;
  int<lower=1> I;
  int<lower=1> J;
  array[N] int<lower=1, upper=A> aa;
  array[N] int<lower=1, upper=J> jj;
  array[A] int<lower=1, upper=I> admin_to_child;
  array[N] int<lower=0, upper=1> y;
  vector[A] admin_age;
  real log_H;
  real<lower=0> a0;
  real mu_xi_prior_mean;
  real<lower=0> mu_xi_prior_sd;
  real delta_prior_mean;
  real<lower=0> delta_prior_sd;
  real<lower=0> sigma_a_prior_sd;
  real<lower=0> sigma_b_prior_sd;
  real<lower=0> tau_delta_prior_sd;
  real<lower=0> sigma_lambda_prior_sd;   // half-normal sd for the SD of log discrimination
}

parameters {
  array[I] vector[2] child_c;                  // centred (intercept, slope)
  vector<lower=0>[2] sigma_child;
  cholesky_factor_corr[2] L_child;
  real mu_xi;
  real delta;
  vector[J] delta_j_c;                         // centred word difficulty
  real<lower=0> tau_delta;
  vector[J] log_lambda_c;                // centred log discrimination
  real<lower=0> sigma_lambda;            // spread of log discrimination (0 => 1PL)
}

transformed parameters {
  vector[I] a_i = to_vector(child_c[, 1]) - mean(child_c[, 1]);
  vector[I] b_i = to_vector(child_c[, 2]) - mean(child_c[, 2]);
  vector[I] xi    = mu_xi + a_i;
  vector[I] kappa = 1 + delta + b_i;

  vector[J] delta_j = delta_j_c - mean(delta_j_c);

  // geometric mean of lambda fixed to 1 -- see the identification note above
  vector[J] log_lambda = log_lambda_c - mean(log_lambda_c);
  vector[J] lambda = exp(log_lambda);

  vector[A] admin_base;
  for (a in 1:A) {
    int ch = admin_to_child[a];
    admin_base[a] = xi[ch] + log_H + kappa[ch] * log(fmax(admin_age[a], 0.01) / a0);
  }
  vector[J] item_neg = -lambda .* delta_j;
}

model {
  child_c ~ multi_normal_cholesky(rep_vector(0, 2), diag_pre_multiply(sigma_child, L_child));
  sigma_child[1] ~ normal(0, sigma_a_prior_sd);
  sigma_child[2] ~ normal(0, sigma_b_prior_sd);
  L_child ~ lkj_corr_cholesky(2);
  mu_xi          ~ normal(mu_xi_prior_mean, mu_xi_prior_sd);
  delta          ~ normal(delta_prior_mean, delta_prior_sd);
  delta_j_c ~ normal(0, tau_delta);
  tau_delta      ~ normal(0, tau_delta_prior_sd);
  log_lambda_c   ~ normal(0, sigma_lambda);
  sigma_lambda   ~ normal(0, sigma_lambda_prior_sd);
  target += reduce_sum(partial_sum_lpmf, y, grainsize, aa, jj, admin_base, lambda, item_neg);
}

generated quantities {
  real sigma_a   = sigma_child[1];
  real sigma_b   = sigma_child[2];
  real rho_ab    = multiply_lower_tri_self_transpose(L_child)[2, 1];
  real kappa_pop = 1 + delta;
  // spread of discrimination on the natural scale; ~1 for all items means the 1PL is fine
  real lambda_sd = sd(lambda);
  real lambda_p10 = quantile(lambda, 0.10);
  real lambda_p90 = quantile(lambda, 0.90);
  // does discrimination covary with difficulty? If late/hard words discriminate more,
  // that is exactly the pattern a 1PL would have to absorb into kappa.
  real cor_lambda_delta = (mean(log_lambda .* delta_j) - mean(log_lambda) * mean(delta_j))
                          / (sd(log_lambda) * sd(delta_j));
}
