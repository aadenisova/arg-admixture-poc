#!/bin/bash
#SBATCH -J argpoc
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o logs/argpoc_%j.out
set -euo pipefail
export PATH=$HOME/programs/mm/root/envs/argpoc/bin:$PATH FLARE_JAR=$HOME/programs/flare/flare.jar
cd "$SLURM_SUBMIT_DIR"
bash scripts/run_all.sh
