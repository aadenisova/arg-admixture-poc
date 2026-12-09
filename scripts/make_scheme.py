"""Experiment schematic -> figures/fig1_design.png"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import sys; out = sys.argv[1] if len(sys.argv) > 1 else "figures/fig1_design.png"
f, ax = plt.subplots(figsize=(13, 6.2)); ax.axis("off"); ax.set_xlim(0, 13); ax.set_ylim(0, 6.2)
def box(x, y, w, h, t, c, fs=8.5): ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04", fc=c, ec="#444", lw=1)); ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=fs)
def arr(a, b): ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12, color="#444"))
box(0.1, 4.4, 2.6, 1.4, "1000G phase 3 (real)\nphased chr21 region\nYRI | CEU | CHB", "#FDE9C9")
box(0.1, 2.5, 1.25, 1.2, "REFERENCE\nindividuals\n(40 / pop)", "#D6EAF8"); box(1.45, 2.5, 1.25, 1.2, "FOUNDER\nindividuals\n(disjoint)", "#D5F5E3")
arr((1.4, 4.4), (0.7, 3.7)); arr((1.4, 4.4), (2.1, 3.7))
box(3.3, 2.3, 3.0, 2.0, "Simulated admixed haplotypes\nmosaic of real founder haplotypes\nT = 10, 50 generations\n2-way / 3-way, various proportions\nrecombination map (cM)\n→ TRUE local ancestry per site", "#D5F5E3")
arr((2.8, 3.1), (3.3, 3.3))
box(7.0, 4.6, 2.7, 1.2, "ARG inference\ntsinfer + tsdate\n(Relate: not run)", "#D6EAF8"); box(7.0, 3.1, 2.7, 1.2, "ARG-LAI\nGNN to reference pop sets\n+ admixture-aware HMM\n(T, proportions)", "#D6EAF8")
box(7.0, 1.4, 2.7, 1.2, "Traditional baselines\nFLARE | window PCA-kNN\nADMIXTURE / global EM", "#FADBD8")
arr((8.35, 4.6), (8.35, 4.3)); arr((6.3, 3.0), (6.65, 3.0)); ax.plot([6.65, 6.65], [3.0, 2.0], color='#444', lw=1.2); arr((6.65, 2.0), (7.0, 2.0)); arr((6.65, 3.7), (7.0, 3.7)); ax.plot([0.72, 0.72, 6.65, 6.65], [2.5, 1.0, 1.0, 5.1], color="#444", lw=1.2); ax.plot([6.65, 8.35, 8.35], [1.0, 1.0, 1.4], color="#444", lw=1.2)
arr((6.65, 5.1), (7.0, 5.1)); arr((8.35, 1.05), (8.35, 1.4)); ax.text(3.6, 1.12, "reference panel (labelled haplotypes) given to every method", fontsize=8, ha="center", color="#444")
box(10.4, 2.3, 2.5, 2.0, "Metrics vs truth\nper-site accuracy\nswitch ratio / tract lengths\nglobal-ancestry RMSE\nruntime", "#E8DAEF")
arr((9.7, 3.7), (10.4, 3.5)); arr((9.7, 2.0), (10.4, 2.9))
ax.text(6.5, 0.6, "Leakage control: reference and founder individuals are disjoint. Methods see only genotypes (+ reference labels); truth is used only for scoring.", ha="center", fontsize=9, style="italic")
f.savefig(out, dpi=200, bbox_inches="tight")
