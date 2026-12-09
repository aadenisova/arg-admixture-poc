"""phased VCF -> panel.npz. Polarises alleles to ancestral using INFO/AA (1000G: AA=ancestral|...; upper-case = high confidence). Sites with unknown AA are skipped."""
import sys, numpy as np
from cyvcf2 import VCF
vcf, panel, out = sys.argv[1:4]
pp = dict(l.split()[:2] for l in open(panel) if not l.startswith("sample"))
v = VCF(vcf); samples = v.samples; H, P = [], []
for r in v:
    aa = (r.INFO.get("AA") or "").split("|")[0]
    if aa.upper() not in (r.REF, r.ALT[0]) or aa not in "ACGT": continue          # require confident (upper-case) AA
    g = r.genotypes; a = np.array([[x[0], x[1]] for x in g], np.uint8)            # n x 2
    if aa == r.ALT[0]: a = 1 - a                                                  # flip so 1 = derived
    H.append(a.reshape(-1)); P.append(r.POS)
H = np.array(H, np.uint8).T
ind = np.repeat(samples, 2); pop = np.array([pp[s] for s in ind])
_, u = np.unique(P, return_index=True)
np.savez_compressed(out, hap=H[:, u], pos=np.array(P)[u], pop=pop, ind=ind); print(H.shape)
