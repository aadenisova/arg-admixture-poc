"""DEV ONLY: msprime stand-in for 1000G panel so the pipeline can be debugged offline. NEVER report results from this."""
import msprime, numpy as np, sys
L = float(sys.argv[1]) if len(sys.argv) > 1 else 10e6
out = sys.argv[2] if len(sys.argv) > 2 else "data/panel_DEV.npz"
dem = msprime.Demography()
for n in ["YRI", "CEU", "CHB"]: dem.add_population(name=n, initial_size=10000)
dem.add_population(name="EA", initial_size=10000); dem.add_population(name="OOA", initial_size=10000); dem.add_population(name="ANC", initial_size=10000)
dem.add_population_split(time=1000, derived=["CEU", "CHB"], ancestral="EA")   # ~25-30 ky
dem.add_population_split(time=2500, derived=["EA", "YRI"], ancestral="ANC")
ns = 100  # diploids per pop
ts = msprime.sim_ancestry({"YRI": ns, "CEU": ns, "CHB": ns}, demography=dem, sequence_length=L, recombination_rate=1e-8, random_seed=7, ploidy=2)
ts = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=7, model="binary")
G = ts.genotype_matrix().T.astype(np.uint8)  # haps x sites
pos = ts.tables.sites.position.astype(int)
keep = (G.mean(0) > 0.01) & (G.mean(0) < 0.99); G, pos = G[:, keep], pos[keep]
popnames = {p.id: p.metadata["name"] for p in ts.populations()}
pop = np.array([popnames[ts.node(i).population] for i in range(ts.num_samples)])
ind = np.array([f"{p}_{i//2}" for i, p in enumerate(pop)])
# keep unique positions
_, u = np.unique(pos, return_index=True); G, pos = G[:, u], pos[u]
np.savez_compressed(out, hap=G, pos=pos, pop=pop, ind=ind); print("DEV panel", G.shape)
