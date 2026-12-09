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
**Code complete and smoke-tested on a synthetic stand-in only. Real-data results: PENDING** (the sandbox could not download 1000G). See `CLAUDE.md` for the exact steps and open TODOs. Do not interpret any numbers produced with `panel_DEV.npz`.

## Run
```
conda env create -f environment.yml && conda activate argpoc
bash scripts/00_get_data.sh          # real 1000G panel
bash scripts/run_all.sh              # simulate, ARG, baselines, metrics, figures
bash scripts/03b_flare_admixture.sh  # FLARE (then rerun scripts/04_metrics.py, 05_figures.py)
```
Figures appear in `figures/` (each with a caption embedded in the image), table in `results/metrics.csv`.

## Results
_To be filled after the real-data run._
