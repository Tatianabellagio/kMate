"""PanGenie input for the Chr5 test: the pangenome VCF (135 haploid assemblies) with every ALT allele whose sequence
contains N removed, the haplotypes that carried it set to missing, then diploidized (X -> X|X) as
build_pangenie_index.sh does. The bubble keeps every other allele, so PanGenie genotypes it instead of skipping it.
Usage: bcftools view -r Chr5 pang_1001gplus_all.vcf.gz | python mask_n_alleles.py > chr5.masked.dipl.vcf"""
import sys

n_ref_n = 0
n_rec = n_masked = n_alts_dropped = n_hap_missing = n_rec_dropped = 0
for line in sys.stdin:
    if line.startswith("#"):
        sys.stdout.write(line); continue
    f = line.rstrip("\n").split("\t")
    n_rec += 1
    alts = f[4].split(",")
    # REF with N: the reference itself is unknown there, nothing to rescue; passed through (PanGenie skips it as before)
    bad = set() if "N" in f[3].upper() else {i + 1 for i, a in enumerate(alts) if "N" in a.upper()}
    n_ref_n += "N" in f[3].upper()
    if bad:
        keep = [i for i in range(1, len(alts) + 1) if i not in bad]
        if not keep:
            n_rec_dropped += 1; continue
        new = {0: 0, **{old: j + 1 for j, old in enumerate(keep)}}
        gts = []
        for g in f[9:]:
            if g == ".":
                gts.append(".")
            elif int(g) in bad:
                gts.append("."); n_hap_missing += 1
            else:
                gts.append(str(new[int(g)]))
        info = []
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            if k == "AT":                                                   # Number=R
                v = ",".join(x for i, x in enumerate(v.split(",")) if i == 0 or i in new and i not in bad)
            if k in ("AC", "AF", "AN", "NS"):
                continue                                                    # recomputed below
            info.append(f"{k}={v}" if v else k)
        called = [int(g) for g in gts if g != "."]
        ac = [sum(c == j for c in called) for j in range(1, len(keep) + 1)]
        an = len(called)
        info += [f"AC={','.join(map(str, ac))}", f"AF={','.join(f'{a / an:.6g}' if an else '0' for a in ac)}",
                 f"NS={an}", f"AN={an}"]
        f[4] = ",".join(alts[i - 1] for i in keep); f[7] = ";".join(info); f[9:] = gts
        n_masked += 1; n_alts_dropped += len(bad)
    f[9:] = [f"{g}|{g}" for g in f[9:]]
    sys.stdout.write("\t".join(f) + "\n")
sys.stderr.write(f"records {n_rec:,}; with N alleles {n_masked:,} (ALTs dropped {n_alts_dropped:,}, haplotypes set missing "
                 f"{n_hap_missing:,}); records dropped (every ALT had N) {n_rec_dropped:,}; REF with N (left as is) {n_ref_n:,}\n")
