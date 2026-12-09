#!/usr/bin/env bash
# reference VCF + population map for FLARE.  usage: prep_ref.sh <SIM_DIR>
set -euo pipefail; SIM=$1
python3 scripts/npz_to_vcf.py $SIM/reference.npz $SIM/ref.vcf; bgzip -f $SIM/ref.vcf; bcftools index -f $SIM/ref.vcf.gz
python3 - <<P
import numpy as np; d=np.load("$SIM/reference.npz",allow_pickle=True)
open("$SIM/ref.map","w").write("\n".join(f"{i}\t{p}" for i,p in zip(d["ind"][::2],d["pop"][::2]))+"\n")
P
