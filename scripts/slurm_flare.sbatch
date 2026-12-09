#!/bin/bash
#SBATCH -J argflare
#SBATCH -p compute
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 03:00:00
#SBATCH -o logs/flare_%j.out
set -euo pipefail
export PATH=$HOME/programs/mm/root/envs/argpoc/bin:$PATH FLARE_JAR=$HOME/programs/flare/flare.jar
cd "$SLURM_SUBMIT_DIR"
bash scripts/03b_flare_admixture.sh
for f in results/sim/*_rep[0-9].npz; do b=${f%.npz}; T=$(echo $b | grep -o 'T[0-9]*' | tr -d T); python scripts/02c_arg_hmm.py $b $T; done
python scripts/04_metrics.py results/sim results
