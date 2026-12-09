#!/usr/bin/env bash
# One simulated dataset through every method.  usage: run_one.sh <SIM_DIR> <name_repN>   (needs ARGPOC_CFG, FLARE_JAR, PATH with env)
set -euo pipefail; SIM=$1; N=$2; b=$SIM/$N; REF=$SIM/reference.npz
T=$(echo $N | grep -oE 'T[0-9]+' | tr -d T)
python3 scripts/02_arg_lai.py $b.npz $REF $b --date
python3 scripts/03_baselines.py $b.npz $REF $b
python3 scripts/02c_arg_hmm.py $b $T
python3 scripts/npz_to_vcf.py $b.npz $b.vcf adm; bgzip -f $b.vcf; bcftools index -f $b.vcf.gz
python3 - <<P
import numpy as np; d=np.load("$b.npz",allow_pickle=True); p=d["pos"]; r=$(python3 -c "from scripts.common import *;print(load_cfg()['recomb_cM_per_Mb'])")
open("$b.map","w").write("".join(f"1\t.\t{(x-p[0])/1e6*r:.6f}\t{x}\n" for x in p[::50]))
P
T0=$(date +%s.%N)
java -Xmx6g -jar $FLARE_JAR ref=$SIM/ref.vcf.gz ref-panel=$SIM/ref.map gt=$b.vcf.gz map=$b.map out=${b}_flare nthreads=2 gen=$T probs=true > ${b}_flare.log
SECS=$(echo "$(date +%s.%N) - $T0" | bc)
python3 scripts/flare_to_npz.py ${b}_flare.anc.vcf.gz $b.npz ${b}_flare.npz $SECS
