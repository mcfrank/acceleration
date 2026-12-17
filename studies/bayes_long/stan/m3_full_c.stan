// CENTRED version of m3_full.stan -- the same model, priors and data (documented there), sampled in
// a different parameterization: child effects and word difficulties are parameters
// themselves, not standardized offsets times their SDs. Each child and word has many responses,
// so the non-centred form mixes slowly and this one does not.
// 14_centred_density_check.R verifies that the two files define the same posterior.

functions {
  real partial_sum_lpmf(array[] int y_slice, int start, int end,
                        array[] int aa, array[] int jj,
                        vector admin_base, vector item_offset) {
    int ns = end - start + 1;
    vector[ns] eta;
    for (i in 1:ns) { int o = start + i - 1; eta[i] = admin_base[aa[o]] + item_offset[jj[o]]; }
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
}

parameters {
  array[I] vector[2] child_c;                  // centred (intercept, slope)
  vector<lower=0>[2] sigma_child;              // (sigma_a, sigma_b)
  cholesky_factor_corr[2] L_child;
  real mu_xi;
  real delta;
  vector[J] delta_j_c;                         // centred word difficulty
  real<lower=0> tau_delta;
}

transformed parameters {
  vector[I] a_i = to_vector(child_c[, 1]) - mean(child_c[, 1]);   // mu_xi carries intercept mean
  vector[I] b_i = to_vector(child_c[, 2]) - mean(child_c[, 2]);   // delta carries slope mean
  vector[I] xi    = mu_xi + a_i;
  vector[I] kappa = 1 + delta + b_i;

  vector[J] delta_j = delta_j_c - mean(delta_j_c);

  vector[A] admin_base;
  for (a in 1:A) {
    int ch = admin_to_child[a];
    admin_base[a] = xi[ch] + log_H + kappa[ch] * log(fmax(admin_age[a], 0.01) / a0);
  }
  vector[J] item_offset = -delta_j;
}

model {
  child_c ~ multi_normal_cholesky(rep_vector(0, 2), diag_pre_multiply(sigma_child, L_child));
  sigma_child[1] ~ normal(0, sigma_a_prior_sd);
  sigma_child[2] ~ normal(0, sigma_b_prior_sd);
  L_child ~ lkj_corr_cholesky(2);
  mu_xi       ~ normal(mu_xi_prior_mean, mu_xi_prior_sd);
  delta       ~ normal(delta_prior_mean, delta_prior_sd);
  delta_j_c ~ normal(0, tau_delta);
  tau_delta   ~ normal(0, tau_delta_prior_sd);
  target += reduce_sum(partial_sum_lpmf, y, grainsize, aa, jj, admin_base, item_offset);
}

generated quantities {
  real sigma_a   = sigma_child[1];
  real sigma_b   = sigma_child[2];
  real rho_ab    = multiply_lower_tri_self_transpose(L_child)[2, 1];
  real kappa_pop = 1 + delta;
}
