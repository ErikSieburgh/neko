#!/bin/bash
# measure.slurm: measure_sweep.py on one sweep root, on an Arrhenius CPU node (partition fat).
#   cd examples/psi_cdi/sweep; sbatch measure.slurm <root>
# Needs a Python with numpy, scipy, matplotlib, mpi4py and pysemtools: $WORK/apps/venv-neko-post.
# It then draws the maps if kthviz is on KTHVIZ_PATH; otherwise it prints the command (or: run_sweep.sh maps <root>).
#SBATCH --job-name=cdi-measure
#SBATCH --account=naiss2026-1-32-cpu
#SBATCH --partition=fat
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=measure-%j.out
set -euo pipefail
# The venv takes numpy, scipy, matplotlib and mpi4py from these modules.
module purge > /dev/null 2>&1 || true
module load buildtool-easybuild/5.2.1-hpca3ef7d197 GCC/14.3.0 > /dev/null 2>&1
module load OpenMPI/5.0.8 SciPy-bundle/2025.07 mpi4py/4.1.0 matplotlib/3.10.5 > /dev/null 2>&1
source "$WORK/apps/venv-neko-post/bin/activate"
python3 "$SLURM_SUBMIT_DIR/measure_sweep.py" "$1"
