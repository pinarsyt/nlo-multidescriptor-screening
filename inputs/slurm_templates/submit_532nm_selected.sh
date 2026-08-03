#!/bin/bash
set -euo pipefail
for input in inputs/gaussian/dynamic_shg/532nm_selected/M*_532nm.gjf; do
  sbatch inputs/slurm_templates/gaussian_single_job.slurm "$input"
done
