#!/bin/bash
# Submit all six Jang validation jobs. Run from ~/W1.
# Seeds 1-3 at R1 (10 K/ps) and R2 (1 K/ps).
#
# Quota note: 4 mediumq jobs per account. Split across your three accounts,
# or submit R1 first (13 h each) and R2 when those clear.
# SLURM opens the --output file before the script body runs, so these
# directories must exist at submission time, not be created inside the job.
mkdir -p runs_jang configs_jang

for RATE in 1 2; do
  for SEED in 1 2 3; do
    sbatch --export=ALL,SEED=${SEED},RATE=${RATE} \
           --job-name=jang_R${RATE}_s${SEED} jang/submit_jang.sh
  done
done
