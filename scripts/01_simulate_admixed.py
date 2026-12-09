"""Build admixed chromosomes by haplotype-level mosaic of REAL founder haplotypes.
Founder gen (T generations ago): each of Ne haplotypes is a whole chromosome from one source pop (props).
Each later generation: every haplotype = recombinant of two random haplotypes of previous gen (Poisson crossovers, cM map).
Truth: per-site source pop (int index into cfg pops) and per-site founder haplotype.
Outputs per scenario/replicate: truth + genotypes for admixed individuals + the reference panel used by all methods."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from common import *
cfg = load_cfg(); hap, pos, pop, ind = load_panel(sys.argv[1] if len(sys.argv) > 1 else cfg["panel"])
outdir = sys.argv[2] if len(sys.argv) > 2 else "results/sim"; os.makedirs(outdir, exist_ok=True)
pops = cfg["pops"]; pidx = {p: i for i, p in enumerate(pops)}
cm = cm_map(pos, cfg["recomb_cM_per_Mb"], cfg["map_file"]); L_cM = cm[-1]
rng = np.random.default_rng(cfg["seed"])
# split individuals per pop into disjoint reference vs founders
inds = {p: np.unique(ind[pop == p]) for p in pops}
ref_h, fnd_h = [], {}
for p in pops:
    s = rng.permutation(inds[p]); r, f = s[:cfg["n_ref_per_pop"]], s[cfg["n_ref_per_pop"]:cfg["n_ref_per_pop"] + cfg["n_founders_per_pop"]]
    assert len(f) >= 10, f"not enough individuals in {p}"
    ref_h += list(np.where(np.isin(ind, r))[0]); fnd_h[p] = np.where(np.isin(ind, f))[0]
ref_h = np.array(ref_h); np.savez_compressed(f"{outdir}/reference.npz", hap=hap[ref_h], pos=pos, pop=pop[ref_h], ind=ind[ref_h])

def evolve(sc, rng):
    """returns list of per-haplotype segment lists [(start_cM_idx_site, founder_hap_row, pop_idx)] -> dense arrays"""
    Ne = cfg["Ne_admixed"]; n = 2 * cfg["n_admixed_ind"]
    names = list(sc["props"]); pr = np.array([sc["props"][k] for k in names]); pr /= pr.sum()
    # haplotypes represented as breakpoints (site idx) + founder id; founder id -> (hap row, pop idx)
    src_pop = rng.choice(len(names), size=Ne, p=pr); fid = []
    for k in src_pop: fid.append(rng.choice(fnd_h[names[k]]))
    fid = np.array(fid); popi = np.array([pidx[names[k]] for k in src_pop])
    H = [([0], [i]) for i in range(Ne)]  # (breakpoints sites, founder idx into fid)
    for g in range(sc["T"]):
        newH = []
        for _ in range(Ne if g < sc["T"] - 1 else n):
            a, b = rng.choice(Ne, 2, replace=False)
            nx = rng.poisson(L_cM / 100.0)  # 1 Morgan = 1 expected crossover
            xs = np.sort(np.searchsorted(cm, rng.uniform(0, L_cM, nx)))
            bps, fs, cur = [], [], rng.integers(2)
            parents = (H[a], H[b]); last = 0
            cuts = list(xs) + [len(pos)]
            for c in cuts:
                P = parents[cur]; lo = last; hi = c
                if hi > lo:
                    # slice parent's segments to [lo,hi)
                    ib = np.searchsorted(P[0], [lo], side="right")[0] - 1
                    cur_s = lo
                    for j in range(ib, len(P[0])):
                        s = max(P[0][j], lo); e = P[0][j + 1] if j + 1 < len(P[0]) else len(pos); e = min(e, hi)
                        if e > s: bps.append(s); fs.append(P[1][j])
                last = c; cur = 1 - cur
            newH.append((bps, fs))
        H = newH
    G = np.zeros((n, len(pos)), np.uint8); T = np.zeros((n, len(pos)), np.int8)
    for i, (bps, fs) in enumerate(H):
        ends = list(bps[1:]) + [len(pos)]
        for s, e, f in zip(bps, ends, fs):
            G[i, s:e] = hap[fid[f], s:e]; T[i, s:e] = popi[f]
    return G, T

for sc in cfg["scenarios"]:
    for r in range(cfg["n_replicates"]):
        G, T = evolve(sc, rng)
        np.savez_compressed(f"{outdir}/{sc['name']}_rep{r}.npz", hap=G, truth=T, pos=pos, pops=np.array(pops),
                            global_true=np.array([[ (T[2*i:2*i+2]==k).mean() for k in range(len(pops))] for i in range(len(G)//2)]))
        print(sc["name"], r, "mean true ancestry", [(T==k).mean().round(3) for k in range(len(pops))])
