#!/bin/bash
# arrhenius.slurm: one sweep root (one N) on Arrhenius GPU nodes, 4 cells per array task, one per GH200.
#   cd examples/psi_cdi/sweep
#   sbatch --array=0-27 --time=<limit> arrhenius.slurm <root>      # 112 cells / 4 = 28 tasks
#   an edge root has 70 cells: --array=0-17; an hcheck root 10: --array=0-2
# Task t runs manifest rows 4t+1 .. 4t+4 at once, each as its own srun step on one GPU. The manifest lists Zalesak
# rows then drop rows (56 each), so the four cells of a task are one case at one N and take about the same time.
# Before: run_sweep.sh build <root> on a GPU node (makeneko builds for aarch64). After: run_sweep.sh manifest <root>,
# then sbatch measure.slurm <root>.
# A failed cell does not stop the other three; the task then exits 1, so Slurm shows it as FAILED (the cell's name is
# in <root>/timing.txt). 72 CPUs per task: GPU i is on socket i, and a socket has 72 cores.
#
# UNTESTED: written from the machine notes (Rostam/ARRHENIUS.md), like ../env/arrhenius-cuda.sh. Check it on one task
# (--array=0) before the rest.
#SBATCH --job-name=cdi-sweep
#SBATCH --account=naiss2026-1-32-gpu
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --gpus-per-task=1
#SBATCH --cpus-per-task=72
#SBATCH --output=sweep-%A_%a.out
set -euo pipefail
root=$(cd "$1" && pwd)
source "$SLURM_SUBMIT_DIR/../env/arrhenius-cuda.sh"
n=$(( $(wc -l < "$root/manifest.csv") - 1 ))
export LAUNCH="srun --exact --mpi=pmix -n 1 --gpus-per-task=1 --cpus-per-task=$SLURM_CPUS_PER_TASK"
pids=()
for k in $(seq $(( 4 * SLURM_ARRAY_TASK_ID + 1 )) $(( 4 * SLURM_ARRAY_TASK_ID + 4 ))); do
  [ "$k" -le "$n" ] || break
  "$SLURM_SUBMIT_DIR/run_sweep.sh" cell "$root" "$k" &
  pids+=($!)
done
bad=0
for p in "${pids[@]}"; do wait "$p" || bad=1; done
exit "$bad"
