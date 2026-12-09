"""Export panel/sim npz to phased VCF (for FLARE/RFMix/ADMIXTURE). usage: npz_to_vcf.py in.npz out.vcf [prefix] """
import numpy as np, sys
d = np.load(sys.argv[1], allow_pickle=True); H, pos = d["hap"], d["pos"]; pre = sys.argv[3] if len(sys.argv) > 3 else "S"
n = H.shape[0] // 2; names = [str(x) for x in d["ind"][::2]] if "ind" in d else [f"{pre}{i}" for i in range(n)]
with open(sys.argv[2], "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
    for j, p in enumerate(pos):
        f.write(f"1\t{p}\t.\tA\tC\t.\t.\t.\tGT\t" + "\t".join(f"{H[2*i,j]}|{H[2*i+1,j]}" for i in range(n)) + "\n")
