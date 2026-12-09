# ARG-based local ancestry for admixed genomes — proof of concept

Question: can ancestral recombination graphs (ARGs) improve ancestry estimation in **admixed individuals** relative to traditional approaches?

**Design:** build realistic admixed chromosomes as mosaics of *real* 1000G haplotypes (YRI/CEU/CHB) with known local ancestry → infer ARG (tsinfer+tsdate; Relate planned) → call local ancestry from genealogical nearest neighbours (GNN) → compare with FLARE, window PCA-kNN, and a global-ancestry EM (ADMIXTURE-like) → metrics against the truth.

![design](figures/fig1_design.png)
*Fig 1. Experiment scheme. Reference and founder individuals are disjoint; truth is used only for scoring.*

## Scenarios (config.yaml)
Single-pulse admixture, T = 10 or 50 generations ago; 2-way YRI/CEU (50/50, 80/20) and 3-way YRI/CEU/CHB (50/30/20); 20 diploid admixed individuals × 3 replicate chromosomes each.

## Metrics
per-site accuracy; per-population recall; ancestry-switch ratio (inferred/true) and mean tract length; global-ancestry RMSE; runtime.

## Status
Real-data run **completed** on 1000 Genomes phase 3 (chr21:20–40 Mb, 93,139 SNPs; YRI/CEU/CHB). 5 scenarios × 3 replicate chromosomes × 20 admixed individuals. Methods: ARG-GNN (tsinfer+tsdate), **ARG+HMM** (this repo's addition), FLARE 0.5, window PCA-kNN, global EM. Relate and the real ADMIXTURE binary were **not** run.

## Run
```
conda env create -f environment.yml && conda activate argpoc
bash scripts/00_get_data.sh          # real 1000G panel
bash scripts/run_all.sh              # simulate, ARG, baselines, metrics, figures (see scripts/slurm_*.sbatch)
bash scripts/03b_flare_admixture.sh  # FLARE (then rerun scripts/04_metrics.py, 05_figures.py)
```
Figures appear in `figures/` (each with a caption embedded in the image), table in `results/metrics.csv`.

## Results (mean over 15 simulated datasets; `results/metrics.csv`)

| method | per-site accuracy | recall YRI / CEU / CHB | switch ratio (inferred/true) | global RMSE |
|---|---|---|---|---|
| ARG-GNN (raw) | 0.903 | 0.93 / 0.87 / 0.86 | 29.1 | 0.051 |
| **ARG + admixture HMM** | **0.987** | 0.99 / 0.98 / 0.98 | 1.18 | 0.010 |
| FLARE | 0.989 | 0.99 / 0.98 / 0.98 | 0.93 | 0.009 |
| Window PCA-kNN | 0.741 | 0.84 / 0.66 / 0.48 | 208.8 | 0.119 |
| Global EM (ADMIXTURE-like) | – | – | – | 0.050 |

Per scenario accuracy (ARG+HMM vs FLARE): 2-way 50/50 T10 0.989 vs 0.994; T50 0.983 vs 0.985; 80/20 T10 0.996 vs 0.997; 3-way T10 0.990 vs 0.993; 3-way T50 0.978 vs 0.974.

![acc](figures/fig2_accuracy.png)
![switches](figures/fig3_switches.png)
![global](figures/fig4_global.png)
![runtime](figures/fig5_runtime.png)
![karyogram](figures/fig6_karyogram.png)

**Take-aways**
- Raw GNN calls from the ARG already beat window PCA-kNN, but are strongly fragmented (spurious short tracts, including spurious CHB in 2-way scenarios).
- Smoothing the GNN probabilities with an admixture-aware HMM (transition rate from T and estimated proportions) removes the fragmentation and brings ARG to **FLARE-level accuracy (0.987 vs 0.989)**. It does **not** outperform FLARE in this setting; differences are within replicate noise (3 replicates/scenario). Only 3-way T50 is marginally in favour of ARG+HMM.
- ARG inference is ~10× slower than FLARE here (see Fig 5; timings were taken on a shared, loaded cluster, so treat as order of magnitude).

## Caveats (read before interpreting)
- Easy regime: YRI/CEU/CHB are strongly diverged, and a 20 Mb chromosome at 1 cM/Mb has only a few ancestry tracts per haplotype, so a strong HMM prior is very informative. Results do not transfer to closely related populations.
- Admixed haplotypes are simulated with Ne=500 on one chromosome; realised ancestry proportions differ from nominal (truth uses realised values). Uniform recombination map, perfectly phased haplotypes, no genotype error.
- ARG-HMM is given the true admixture time T (as FLARE is, via `gen=`); proportions are estimated from the data.
- GNN is computed in 50 kb windows, not per tree; FLARE calls only ~25.6k of the 93k sites (MAF/MAC filter) and the remaining sites are filled from the nearest called marker.
- tsinfer is run on reference+admixed haplotypes jointly. Relate not run. 3 replicates only.

## Next steps
Closely related populations (CEU/FIN/TSI/IBS, CHB/JPT), realistic recombination map and larger Ne, phasing/genotype error, per-tree GNN and ARG-derived features (coalescence times, tsdate ages), Relate, more replicates.
