#!/usr/bin/env bash
# usage: scripts/slurm_heldout.sh <config.yaml> <RES_DIR> <val|test>
#  val : simulate -> window sweep per dataset
#  test: simulate -> (all methods + FLARE + window sweep) per dataset -> metrics/figures
set -euo pipefail; CFG=$1; RES=$2; MODE=$3; SIM=$RES/sim; mkdir -p logs $SIM
COMMON="-p compute --exclude=deigo011028 -o logs/%x_%j.out"
ENVV="export PATH=\$HOME/programs/mm/root/envs/argpoc/bin:\$PATH FLARE_JAR=\$HOME/programs/flare/flare.jar ARGPOC_CFG=$CFG; cd $PWD"
J1=$(sbatch --parsable $COMMON -J sim_$MODE -c 2 --mem=16G -t 01:00:00 --wrap "$ENVV; python3 scripts/01_simulate_admixed.py \$(python3 -c \"from scripts.common import *;print(load_cfg()['panel'])\") $SIM && bash scripts/prep_ref.sh $SIM")
NAMES=$(ARGPOC_CFG=$CFG python3 -c "from scripts.common import *;c=load_cfg();print(' '.join(f\"{s['name']}_rep{r}\" for s in c['scenarios'] for r in range(c['n_replicates'])))")
N=$(echo $NAMES | wc -w)
RUN=""; [ "$MODE" = test ] && RUN="bash scripts/run_one.sh $SIM \$n;"
J2=$(sbatch --parsable $COMMON -J run_$MODE --dependency=afterok:$J1 --array=0-$((N-1)) -c 4 --mem=24G -t 02:00:00 --wrap "$ENVV; A=($NAMES); n=\${A[\$SLURM_ARRAY_TASK_ID]}; T=\$(echo \$n | grep -oE 'T[0-9]+' | tr -d T); $RUN python3 scripts/02d_window_sweep.py $SIM/\$n.npz $SIM/reference.npz $SIM/\$n \$T")
if [ "$MODE" = test ]; then
J3=$(sbatch --parsable $COMMON -J report_$MODE --dependency=afterok:$J2 -c 1 --mem=8G -t 00:30:00 --wrap "$ENVV; python3 scripts/04_metrics.py $SIM $RES")
fi
echo "jobs: $J1 $J2 ${J3:-}"
