#!/bin/bash
# measure.slurm: measure_sweep.py on one sweep root, on an Arrhenius CPU node (partition fat).
#   cd examples/psi_cdi/sweep; sbatch measure.slurm <root>
# Needs a Python with numpy, scipy, matplotlib, mpi4py and pysemtools: $WORK/apps/venv-neko-post.
#SBATCH --job-name=cdi-measure
#SBATCH --account=naiss2026-1-32-cpu
#SBATCH --partition=fat
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=measure-%j.out
set -euo pipefail
source "$WORK/apps/venv-neko-post/bin/activate"
python3 "$SLURM_SUBMIT_DIR/measure_sweep.py" "$1"
