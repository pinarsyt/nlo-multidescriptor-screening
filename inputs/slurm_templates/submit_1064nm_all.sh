#!/bin/bash
set -euo pipefail
for input in inputs/gaussian/dynamic_shg/1064nm/M*_1064nm.gjf; do
  sbatch inputs/slurm_templates/gaussian_single_job.slurm "$input"
done
