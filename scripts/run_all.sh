#!/usr/bin/env bash
# usage: scripts/run_all.sh [config.yaml]   (real data: run scripts/00_get_data.sh first)
set -euo pipefail; export ARGPOC_CFG=${1:-config.yaml}
PANEL=$(python3 -c "from scripts.common import *;print(load_cfg()['panel'])"); SIM=results/sim; mkdir -p $SIM
python3 scripts/01_simulate_admixed.py $PANEL $SIM
for f in $SIM/*_rep*.npz; do b=${f%.npz}
  [[ $b == *reference* ]] && continue
  python3 scripts/02_arg_lai.py $f $SIM/reference.npz $b --date
  python3 scripts/03_baselines.py $f $SIM/reference.npz $b
done
python3 scripts/04_metrics.py $SIM results
python3 scripts/05_figures.py results figures
