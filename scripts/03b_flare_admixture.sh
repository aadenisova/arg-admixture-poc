#!/usr/bin/env bash
# SERVER STEP: FLARE (Browning lab, java) + ADMIXTURE (supervised) + optional RFMix2 on every simulated scenario.
# usage: scripts/03b_flare_admixture.sh   (needs: java, bcftools, plink2, admixture, flare.jar in $FLARE_JAR; rfmix optional)
set -euo pipefail; SIM=results/sim; FLARE_JAR=${FLARE_JAR:-flare.jar}; export ARGPOC_CFG=${ARGPOC_CFG:-config.yaml}
python3 scripts/npz_to_vcf.py $SIM/reference.npz $SIM/ref.vcf; bgzip -f $SIM/ref.vcf; bcftools index -f $SIM/ref.vcf.gz
python3 - <<'P'
import numpy as np; d=np.load("results/sim/reference.npz",allow_pickle=True)
ind=d["ind"][::2]; pop=d["pop"][::2]
open("results/sim/ref.map","w").write("\n".join(f"{i}\t{p}" for i,p in zip(ind,pop))+"\n")
P
for f in $SIM/*_rep[0-9].npz $SIM/*_rep[0-9][0-9].npz; do [ -e $f ] || continue; b=${f%.npz}
  python3 scripts/npz_to_vcf.py $f $b.vcf adm; bgzip -f $b.vcf; bcftools index -f $b.vcf.gz
  # genetic map for FLARE (PLINK format: chr id cM bp), uniform rate by default
  python3 - <<P
import numpy as np; d=np.load("$f",allow_pickle=True); p=d["pos"]; r=$(python3 -c "from scripts.common import *;print(load_cfg()['recomb_cM_per_Mb'])")
open("$b.map","w").write("".join(f"1\t.\t{(x-p[0])/1e6*r:.6f}\t{x}\n" for x in p[::50]))
P
  T0=$(date +%s.%N)
  [ -s ${b}_flare.anc.vcf.gz ] || java -Xmx6g -jar $FLARE_JAR ref=$SIM/ref.vcf.gz ref-panel=$SIM/ref.map gt=$b.vcf.gz map=$b.map out=${b}_flare nthreads=2 gen=$(echo $b | grep -o 'T[0-9]*' | tr -d T) probs=true
  SECS=$(echo "$(date +%s.%N) - $T0" | bc)
  python3 scripts/flare_to_npz.py ${b}_flare.anc.vcf.gz $f ${b}_flare.npz $SECS
done
# ADMIXTURE supervised: see README ("Global ancestry") - implement with plink2 --make-bed + admixture --supervised
