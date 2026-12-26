#!/usr/bin/env bash
#SBATCH --job-name=blong_compile
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --partition=mcfrank
# Compile the Stan models once, so that parallel fits do not race to build the same file,
# then run a very short fit end to end. Submit the real fits with --dependency=afterok.
# Usage: sbatch --export=ALL,RUN_DIR=<dir> studies/bayes_long/compile_smoke.slurm <slug> <model>
set -euo pipefail
cd "${RUN_DIR:?set RUN_DIR}"
ml R
export TMPDIR="${L_SCRATCH_JOB:-${TMPDIR:-/tmp}}"
Rscript -e 'for (f in list.files("studies/bayes_long/stan", "[.]stan$", full.names = TRUE)) { cat(f, "\n"); cmdstanr::cmdstan_model(f, cpp_options = list(stan_threads = TRUE)) }'
STAN_CHAINS=4 STAN_THREADS=1 STAN_WARMUP=150 STAN_ITER=150 STAN_TAG_SFX=_smoke \
  Rscript studies/bayes_long/01_fit.R "$1" "$2"
test -s "fits/bayes_long/summaries/$1_$2_smoke.summary.rds"
