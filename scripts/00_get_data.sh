#!/usr/bin/env bash
# Real data: 1000 Genomes phase3 (GRCh37), phased, YRI/CEU/CHB, one small chromosome region -> data/panel.npz
# Requires: bcftools, tabix, python (numpy). Network access to the 1000G FTP/S3 mirror.
set -euo pipefail; OUT=${OUT:-data}; CHR=${CHR:-21}; REG=${REG:-21:20000000-40000000}; mkdir -p $OUT; cd $OUT
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502   # or s3://1000genomes/release/20130502/
curl -sO $BASE/integrated_call_samples_v3.20130502.ALL.panel
awk -v P="${POPS:-YRI,CEU,CHB}" 'BEGIN{n=split(P,a,",");for(i=1;i<=n;i++)m[a[i]]=1} ($2 in m){print $1}' integrated_call_samples_v3.20130502.ALL.panel > samples.txt
# bcftools can stream-region from remote tabix-indexed VCF (no full download)
bcftools view -r $REG -S samples.txt -m2 -M2 -v snps \
  $BASE/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  -Ou | bcftools +fill-tags -Ou -- -t AF | bcftools view -i 'AF>0.01 && AF<0.99 && INFO/AA!="."' -Oz -o sub.vcf.gz
tabix -p vcf sub.vcf.gz
cd ..; python3 scripts/vcf_to_panel.py $OUT/sub.vcf.gz $OUT/integrated_call_samples_v3.20130502.ALL.panel $OUT/panel.npz
