"""ARG-based local ancestry. tsinfer(+tsdate) on [reference + admixed] haplotypes -> per-tree genealogical nearest neighbours (GNN)
of each admixed haplotype w.r.t. reference populations -> argmax label per tree -> per-site call.
Optional: --relate  (needs Relate binaries; see scripts/02b_relate.sh).
usage: 02_arg_lai.py sim.npz reference.npz out_prefix [--date]"""
import numpy as np, tsinfer, tskit, sys, os, time, warnings
sys.path.insert(0, os.path.dirname(__file__)); from common import *
warnings.filterwarnings("ignore")
sim, ref, out = sys.argv[1:4]; do_date = "--date" in sys.argv
cfg = load_cfg(); pops = cfg["pops"]
S = np.load(sim, allow_pickle=True); R = np.load(ref, allow_pickle=True)
pos = S["pos"]; X = np.vstack([R["hap"], S["hap"]]); nref = len(R["hap"]); nadm = len(S["hap"])
# NOTE ancestral state: DEV stub is already polarised (0=ancestral). For real 1000G use AA from INFO (see 00_get_data.sh); sites w/o AA are dropped there.
t0 = time.time()
with tsinfer.SampleData(sequence_length=int(pos[-1]) + 1) as sd:
    pid = {p: sd.add_population(metadata={"name": p}) for p in pops}
    admix_pop = sd.add_population(metadata={"name": "admixed"})
    for p in R["pop"]: sd.add_individual(ploidy=1, population=pid[str(p)])      # haploid individuals: 1 sample = 1 haplotype
    for _ in range(nadm): sd.add_individual(ploidy=1, population=admix_pop)
    for j in range(len(pos)):
        sd.add_site(float(pos[j]), X[:, j].tolist(), ["0", "1"])
ts = tsinfer.infer(sd, recombination_rate=cfg["recomb_cM_per_Mb"] * 1e-8, num_threads=2).simplify()
t_infer = time.time() - t0
if do_date:
    import tsdate; t1 = time.time(); ts = tsdate.date(ts, mutation_rate=1.25e-8); t_infer += time.time() - t1
# GNN of each admixed haplotype vs reference pop sets, in genomic windows (windowed to keep it fast; window = cfg arg_window_kb)
smp = ts.samples()
ref_sets = [[int(smp[i]) for i in np.where(R["pop"] == p)[0]] for p in pops]
adm = [int(u) for u in smp[nref:]]
W = int(cfg.get("arg_window_kb", 50) * 1000); L = ts.sequence_length
probs = np.zeros((nadm, len(pos), len(pops)), np.float32)
for lo in range(0, int(L), W):
    hi = min(lo + W, L); idx = np.where((pos >= lo) & (pos < hi))[0]
    if len(idx) == 0: continue
    sub = ts.keep_intervals([[lo, hi]], simplify=False)
    probs[:, idx, :] = sub.genealogical_nearest_neighbours(adm, ref_sets)[:, None, :]
calls = probs.argmax(-1).astype(np.int8)
np.savez_compressed(out + "_arg.npz", calls=calls, probs=probs, n_trees=ts.num_trees, secs=t_infer)
print("trees", ts.num_trees, "secs", round(t_infer, 1))
