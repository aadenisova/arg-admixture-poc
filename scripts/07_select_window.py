"""Select the GNN window on a VALIDATION simulation set, then score the selected rules on an independent TEST set (new seed, new
reference/founder split, new replicates), next to FLARE run on the same test data.
usage: 07_select_window.py val_dir test_dir out_dir      (dirs contain *_sweep.csv; test_dir also metrics.csv, sim/*.npz)"""
import pandas as pd, numpy as np, glob, re, sys, os, textwrap, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
val, test, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
def load(d):
    r = []
    for f in sorted(glob.glob(f"{d}/sim/*_sweep.csv")):
        n = os.path.basename(f)[:-10]; x = pd.read_csv(f, dtype={"window_kb": str}); x["name"] = n; x["scenario"] = re.sub(r"_rep\d+$", "", n)
        x["T"] = int(re.search(r"_T(\d+)", n).group(1)); r.append(x)
    return pd.concat(r)
V, Te = load(val), load(test); cand = [w for w in V.window_kb.unique() if w != "50"]
# ---- selection on validation only
vm = V[V.window_kb.isin(cand)]
glob_w = vm.groupby("window_kb").acc_hmm.mean().idxmax()
perT = {int(t): vm[vm["T"] == t].groupby("window_kb").acc_hmm.mean().idxmax() for t in sorted(vm["T"].unique())}
tract = {int(t): str(int(round(100.0 / t / 10 * 1000))) for t in perT}   # pre-specified rule: window = (mean tract length, Mb) / 10 -> kb
print("VALIDATION: global best", glob_w, "| per-T best", perT, "| tract-length rule", tract)
print(vm.pivot_table(index="window_kb", columns="T", values="acc_hmm").round(3))
# ---- score on test
def acc(row_w, T, rows):  # rows: Te subset for one dataset
    return rows.loc[rows.window_kb == row_w, "acc_hmm"].iloc[0]
M = pd.read_csv(f"{test}/metrics.csv"); fl = M[M.method == "FLARE"].set_index(["scenario", "rep"]).site_acc
maj = {}
for f in glob.glob(f"{test}/sim/*_rep[0-9]*.npz"):
    if "reference" in f or not re.search(r"_rep\d+\.npz$", f): continue
    Tt = np.load(f, allow_pickle=True)["truth"]; maj[os.path.basename(f)[:-4]] = np.bincount(Tt.ravel()).max() / Tt.size
rows = []
for n, g in Te.groupby("name"):
    sc, rep = n.rsplit("_rep", 1); t = g["T"].iloc[0]
    rows.append(dict(name=n, scenario=sc, rep=int(rep), T=t, FLARE=fl[(sc, int(rep))], majority=maj[n],
        **{"ARG+HMM 50 kb (old)": acc("50", t, g), f"ARG+HMM global-val window ({glob_w} kb)": acc(glob_w, t, g),
           "ARG+HMM per-T val window": acc(perT[t], t, g), "ARG+HMM tract-length rule": acc(tract[t], t, g), "ARG+HMM multi-scale": acc("multi", t, g)}))
R = pd.DataFrame(rows); R.to_csv(f"{out}/heldout_test_scores.csv", index=False)
meths = [c for c in R.columns if c.startswith("ARG")] + ["FLARE", "majority"]
S = pd.DataFrame({m: [R[m].mean(), R[m].std() / np.sqrt(len(R))] for m in meths}, index=["mean", "se"]).T
for m in meths:
    if m.startswith("ARG"): d = R[m] - R.FLARE; S.loc[m, "diff_vs_FLARE"] = d.mean(); S.loc[m, "diff_se"] = d.std() / np.sqrt(len(d)); S.loc[m, "wins/n"] = f"{(d > 0).sum()}/{len(d)}"
print(f"TEST (n={len(R)} datasets)"); print(S.round(3).to_string()); S.round(4).to_csv(f"{out}/heldout_test_summary.csv")
print(R.groupby("scenario")[meths].mean().round(3).to_string())
R.groupby("scenario")[meths].mean().round(4).to_csv(f"{out}/heldout_test_by_scenario.csv")
# ---- figure
scs = list(dict.fromkeys(R.scenario)); show = [m for m in meths if m in ("ARG+HMM 50 kb (old)", "ARG+HMM per-T val window", "ARG+HMM multi-scale") or "global-val" in m] + ["FLARE"]
cols = ["#B3CDE3", "#0072B2", "#5E4FA2", "#56B4E9", "#009E73"]; fig, ax = plt.subplots(figsize=(11, 4)); w = 0.8 / len(show)
for i, m in enumerate(show):
    g = R.groupby("scenario")[m]; ax.bar(np.arange(len(scs)) + i * w, g.mean().reindex(scs), w, yerr=g.std().reindex(scs), color=cols[i % len(cols)], capsize=2, label=m)
mj = R.groupby("scenario").majority.mean().reindex(scs)
for k, s in enumerate(scs): ax.plot([k - 0.05, k + 0.8], [mj[s]] * 2, ":", color="#555", lw=1.5, label="majority-class (oracle)" if k == 0 else None)
ax.set_xticks(np.arange(len(scs)) + 0.4 - w / 2); ax.set_xticklabels([s.replace("_", "\n") for s in scs], fontsize=7); ax.set_ylim(0.3, 0.95); ax.set_ylabel("per-site accuracy")
ax.legend(fontsize=7, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0)); [ax.spines[s].set_visible(False) for s in ("top", "right")]
pert_txt = ", ".join("T%d: %s kb" % (t, w) for t, w in perT.items())
fig.text(0.01, -0.08, "\n".join(textwrap.wrap(f"Fig 8. Held-out TEST set (new seed, new reference/founder split, {len(R)} datasets, CEU/FIN/TSI). The GNN window was chosen on a separate VALIDATION set (global best = {glob_w} kb; per-T best = {pert_txt}); the multi-scale ensemble and the tract-length rule were fixed beforehand. Bars: mean ± SD over replicates. FLARE was run on the same test data. Dotted: majority-class level (uses truth).", 190)), fontsize=7.5, va="top", color="#333")
fig.savefig(f"{out}/fig8_heldout_window.png", dpi=200, bbox_inches="tight")
