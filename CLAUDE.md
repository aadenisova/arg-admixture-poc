# CLAUDE.md — handoff context (read this first)

**Owner:** Aleksandra (HHMI). **Language:** she writes in Russian; reply in Russian, keep code/comments in English.
**Goal:** improve ancestry (local ancestry inference, LAI) for **admixed individuals (metisy)** using inferred ARGs, and benchmark against traditional tools.
**Stage:** proof of concept — few ancestries, few chromosome variants, small chromosome, fast runtime.

## Why this repo exists / what was decided
Started in a cloud sandbox whose egress proxy blocks 1000G (EBI/AWS), gnomAD (GCS), Zenodo, UCSC and flare/relate downloads. So **no real data was processed there**; only code was written and smoke-tested on an msprime stand-in (`scripts/dev_stub_data.py`, DEV ONLY — never report numbers from it).
Decisions made with the user:
- Real genomes: **1000 Genomes phase 3, YRI / CEU / CHB**, one small region of chr21 (`REG=21:20000000-40000000`; change if needed).
- ARG methods: **tsinfer + tsdate** (implemented) and **Relate** (to do, `scripts/02b_relate.sh` is a sketch).
- Baselines: **FLARE** (script written, untested), **windowed PCA+kNN** (done), **ADMIXTURE / global ancestry** (numpy supervised EM done; real ADMIXTURE binary step still TODO).
- GitHub: private repo `aadenisova/arg-admixture-poc`. Results (metrics CSV + figures with captions + design scheme) go into the repo.

## Related literature (in the claude.ai project "ARG")
Nat Rev Genet 2024 ARG review (s41576-024-00772-4); Nielsen/Song SINGER-style paper (s41588-025-02317-9); link-ancestors/tspop for true local ancestry from tree sequences (Tsambos 2023, vbad163); ancient+Relate neural LAI (bioRxiv 2023.03.06.529121); ARGformer vs FLARE (btag438); Nat Commun 2025 (s41467-025-59936-3) — SLiM-simulated admixed genomes from reference panel + tsinfer GNN. Our design mirrors the last: simulate metis from real pure haplotypes, truth known.

## Pipeline (all scripts take config.yaml; `ARGPOC_CFG=file` overrides)
0. `scripts/00_get_data.sh` → `data/panel.npz` (needs bcftools, tabix, network to 1000G; polarises by INFO/AA, drops sites without AA).
1. `scripts/01_simulate_admixed.py` → `results/sim/*.npz` (haplotype-level mosaic of REAL founder haplotypes, single pulse T gens ago, Ne=500, uniform 1 cM/Mb unless `map_file`; reference and founders are **disjoint individuals**; truth per site stored).
2. `scripts/02_arg_lai.py sim ref out --date` → tsinfer(+tsdate) on ref+admixed, GNN per 50 kb window → calls.
3. `scripts/03_baselines.py` → window PCA-kNN and global EM. `scripts/03b_flare_admixture.sh` → FLARE (+ TODO ADMIXTURE/RFMix).
4. `scripts/04_metrics.py` → `results/metrics.csv` (site accuracy, per-pop recall, switch ratio, tract length, global RMSE, secs).
5. `scripts/05_figures.py` + `scripts/make_scheme.py` → `figures/` (fig1 design, fig2–6 with captions).
`scripts/run_all.sh` chains 1,2,3,4,5 (FLARE step 3b must be run separately, before 04).

## First actions on the server
1. `conda env create -f environment.yml`; get `flare.jar` (Browning lab GitHub) → `export FLARE_JAR=...`.
2. `bash scripts/00_get_data.sh`; check `data/panel.npz` shape (~hundreds of thousands SNPs expected for 20 Mb region MAF>1%; consider thinning if tsinfer is slow).
3. `bash scripts/run_all.sh`, then `bash scripts/03b_flare_admixture.sh`, rerun `04_metrics.py` + `05_figures.py`.
4. Verify FLARE conversion (`flare_to_npz.py` parses `##ANCESTRY=<YRI=0,...>`, AN1/AN2) on one scenario by comparing accuracy to expectation (>0.9 for 2-way T10).
5. Commit results/metrics.csv and figures/, update README "Results" section with real numbers.

## Known limitations / TODO (be honest in the README)
- GNN is computed over 50 kb windows (not per tree): tune `arg_window_kb`; also try per-tree and tract-length-aware smoothing (HMM/Viterbi over GNN probs) — **the actual "improvement" of the algorithm to explore**: ARG-derived features (GNN probs, coalescence times to reference clades, tsdate ages) + smoothing with an admixture-time-aware HMM; test whether it beats FLARE for old admixture (T=50) and 3-way.
- Admixed pop simulated at haplotype level with Ne=500 → realized ancestry deviates from nominal props (truth `global_true` is realized values; use that).
- Phasing: truth-phased haplotypes are given to all methods (no phasing error). Add a phasing-error scenario later (e.g. unphase + Beagle/SHAPEIT).
- Ancestral allele polarisation for tsinfer is from 1000G AA; sites without AA dropped.
- tsinfer on reference+admixed in one run lets admixed haplotypes influence ancestors; alternative: infer on reference, then match admixed (tsinfer `match_samples`) — compare.
- Only 3 pops, one chromosome; scale up (more chr, closer pops like CEU/TSI, Native American PEL/MXL) after PoC.
- Relate not done; ADMIXTURE real binary not done; RFMix optional.
