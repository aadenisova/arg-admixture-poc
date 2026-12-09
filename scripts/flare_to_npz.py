"""FLARE .anc.vcf.gz -> calls npz aligned to truth sites. usage: flare_to_npz.py anc.vcf.gz sim.npz out.npz secs
Ancestry ids come from the '##ANCESTRY=<YRI=0,CEU=1,...>' header line (AN1/AN2 FORMAT fields)."""
import sys, re, numpy as np
from cyvcf2 import VCF
anc, simf, out, secs = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else np.nan
S = np.load(simf, allow_pickle=True); pos = S["pos"]; pops = [str(p) for p in S["pops"]]
v = VCF(anc); m = re.search(r"##ANCESTRY=<([^>]*)>", v.raw_header)
lut = {int(i): pops.index(n) for n, i in (kv.split("=") for kv in m.group(1).split(","))}
idx = {int(p): i for i, p in enumerate(pos)}; C = np.full((2 * len(v.samples), len(pos)), -1, np.int8)
for r in v:
    j = idx.get(r.POS)
    if j is None: continue
    for h, k in enumerate(("AN1", "AN2")):
        C[h::2, j] = [lut[int(x)] for x in r.format(k).ravel()]
# FLARE only calls markers passing its internal MAF/MAC filters: carry ancestry to dropped sites from the nearest called marker
called = np.where(C[0] >= 0)[0]; assert len(called) > 0, "no FLARE calls"
miss = np.where(C[0] < 0)[0]
if len(miss):
    j = np.searchsorted(pos[called], pos[miss]); j = np.clip(j, 1, len(called) - 1)
    near = np.where(np.abs(pos[called[j]] - pos[miss]) < np.abs(pos[called[j - 1]] - pos[miss]), called[j], called[j - 1])
    C[:, miss] = C[:, near]
print("FLARE called", len(called), "of", len(pos), "sites; filled", len(miss))
assert (C >= 0).all()
np.savez_compressed(out, calls=C, secs=secs)
