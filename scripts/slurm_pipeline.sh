#!/usr/bin/env bash
# Submit full pipeline for a config: usage scripts/slurm_pipeline.sh <config.yaml> <RES_DIR> [partition]
# sim+prep (1 job) -> array over datasets -> metrics+figures (1 job)
set -euo pipefail; CFG=$1; RES=$2; PART=${3:-compute}; SIM=$RES/sim; mkdir -p logs $SIM
COMMON="-p $PART --exclude=deigo011028 -o logs/%x_%j.out"
ENVV="export PATH=\$HOME/programs/mm/root/envs/argpoc/bin:\$PATH FLARE_JAR=\$HOME/programs/flare/flare.jar ARGPOC_CFG=$CFG; cd $PWD"
J1=$(sbatch --parsable $COMMON -J sim -c 2 --mem=16G -t 01:00:00 --wrap "$ENVV; python3 scripts/01_simulate_admixed.py \$(python3 -c \"from scripts.common import *;print(load_cfg()['panel'])\") $SIM && bash scripts/prep_ref.sh $SIM")
NAMES=$(python3 -c "from scripts.common import *;c=load_cfg();print(' '.join(f\"{s['name']}_rep{r}\" for s in c['scenarios'] for r in range(c['n_replicates'])))")
N=$(echo $NAMES | wc -w)
J2=$(sbatch --parsable $COMMON -J run --dependency=afterok:$J1 --array=0-$((N-1)) -c 4 --mem=24G -t 02:00:00 --wrap "$ENVV; A=($NAMES); bash scripts/run_one.sh $SIM \${A[\$SLURM_ARRAY_TASK_ID]}")
J3=$(sbatch --parsable $COMMON -J report --dependency=afterok:$J2 -c 1 --mem=8G -t 00:30:00 --wrap "$ENVV; python3 scripts/04_metrics.py $SIM $RES && python3 scripts/05_figures.py $RES $RES/figures $SIM")
echo "jobs: sim=$J1 array=$J2 report=$J3"
