// CENTRED version of m_pool_c.stan -- the same model, priors and data (documented there), sampled in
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
  int<lower=1> N;                          // observations (child x age x item)
  int<lower=1> grainsize;
  int<lower=1> A;                          // administrations (child x age)
  int<lower=1> I;                          // children (pooled across datasets)
  int<lower=1> J;                          // items (pooled; each belongs to one dataset)
  int<lower=1> D;                          // datasets (5)
  array[N] int<lower=1, upper=A> aa;
  array[N] int<lower=1, upper=J> jj;
  array[N] int<lower=0, upper=1> y;
  array[A] int<lower=1, upper=I> admin_to_child;
  vector[A] admin_age;
  array[I] int<lower=1, upper=D> child_ds; // dataset of each child
  array[J] int<lower=1, upper=D> item_ds;  // dataset of each item
  real log_H;
  real<lower=0> a0;
  // priors (dataset means)
  real mu_xi_prior_mean;   real<lower=0> mu_xi_prior_sd;
  real delta_prior_mean;   real<lower=0> delta_prior_sd;
  // hyperpriors on the pooled log-scales (mean level + how much datasets vary)
  real log_sa_prior_mean;  real<lower=0> log_sa_prior_sd;   // m_a, prior on it
  real log_sb_prior_mean;  real<lower=0> log_sb_prior_sd;   // m_b, prior on it
  real<lower=0> s_scale_prior_sd;                            // half-N sd for s_a, s_b
  real<lower=0> tau_delta_prior_sd;
}

parameters {
  // dataset-level means
  vector[D] mu_xi;
  vector[D] delta;
  // Partial-pooled child scales, CENTERED in log space.
  // m_pool.stan declared these non-centred (sigma = exp(m + s*z), z ~ std_normal).
  // That is the right choice when each group is weakly informed, but here every dataset
  // contributes 96-792 children, so the likelihood pins each sigma[d] tightly and the
  // non-centred form induces a funnel between s and z: rhat reached 2.15 with ess ~5 and
  // 3997 of 4000 transitions saturating treedepth. With strongly-informed groups the
  // centred parameterisation is the better-conditioned one.
  real m_a; real<lower=0> s_a; vector[D] log_sigma_a;
  real m_b; real<lower=0> s_b; vector[D] log_sigma_b;
  // per-dataset intercept-slope correlation
  array[D] cholesky_factor_corr[2] L_child;
  // per-child deviations (centred)
  array[I] vector[2] child_c;
  // item difficulties (centred), per-dataset spread
  vector[J] delta_j;
  vector<lower=0>[D] tau_delta;
}

transformed parameters {
  vector<lower=0>[D] sigma_a = exp(log_sigma_a);   // pooled scales (centred)
  vector<lower=0>[D] sigma_b = exp(log_sigma_b);

  vector[I] xi;
  vector[I] kappa;
  {
    for (i in 1:I) {
      int d = child_ds[i];
      xi[i]    = mu_xi[d] + child_c[i][1];
      kappa[i] = 1 + delta[d] + child_c[i][2];
    }
  }

  vector[A] admin_base;
  for (a in 1:A) {
    int ch = admin_to_child[a];
    admin_base[a] = xi[ch] + log_H + kappa[ch] * log(fmax(admin_age[a], 0.01) / a0);
  }
  vector[J] item_offset = -delta_j;
}

model {
  mu_xi ~ normal(mu_xi_prior_mean, mu_xi_prior_sd);
  delta ~ normal(delta_prior_mean, delta_prior_sd);
  m_a ~ normal(log_sa_prior_mean, log_sa_prior_sd);
  m_b ~ normal(log_sb_prior_mean, log_sb_prior_sd);
  s_a ~ normal(0, s_scale_prior_sd);
  s_b ~ normal(0, s_scale_prior_sd);
  // log-scale hierarchy, centred: the prior IS on the declared parameter, so no Jacobian
  log_sigma_a ~ normal(m_a, s_a);
  log_sigma_b ~ normal(m_b, s_b);
  for (d in 1:D) L_child[d] ~ lkj_corr_cholesky(2);
  {
    array[D] matrix[2, 2] L_Sigma;
    for (d in 1:D) L_Sigma[d] = diag_pre_multiply([sigma_a[d], sigma_b[d]]', L_child[d]);
    for (i in 1:I) child_c[i] ~ multi_normal_cholesky(rep_vector(0, 2), L_Sigma[child_ds[i]]);
  }
  delta_j ~ normal(0, tau_delta[item_ds]);
  tau_delta ~ normal(0, tau_delta_prior_sd);

  target += reduce_sum(partial_sum_lpmf, y, grainsize, aa, jj, admin_base, item_offset);
}

generated quantities {
  // per-dataset acceleration mean + scales, and the pooled (population) hyper-means
  vector[D] kappa_pop;
  vector[D] rho_ab;
  for (d in 1:D) {
    kappa_pop[d] = 1 + delta[d];
    rho_ab[d] = multiply_lower_tri_self_transpose(L_child[d])[2, 1];
  }
  real sigma_b_pop = exp(m_b);   // pooled (typical) acceleration SD
  real sigma_a_pop = exp(m_a);
}
