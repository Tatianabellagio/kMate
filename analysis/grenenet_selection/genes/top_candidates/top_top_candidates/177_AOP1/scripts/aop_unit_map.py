#!/usr/bin/env python
"""The three GS-AOP configurations' panel units (aop_configurations.py CONF, arch3 unit ids 1628240 / 1628241 / 1628228),
mapped to the panel version in use (KMATE_PANEL) by ALLELE SEQUENCE, never by chrom:pos or the length key.

For each arch3 unit: its member records' (pos, REF, ALT) sequences, read from the arch3 files (sv_adaptive/
nonsnp_event_units.npz -> af_store/index_nonsnp.npz -> panel/arch3 meta, the same chain as v2/units.py). The new unit is the
one unit of the current panel that contains the arch3 representative allele's exact (pos, REF, ALT) sequence; asserted to
be exactly one. Also reported: how many of the arch3 member alleles the new unit holds (sequence identity) and its size.
Writes scripts/out{lib.VSUF}/aop_unit_map.csv. env kmate, compute node (a few GB, ~1 min).
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
sys.path.insert(0, GS)
import lib                                                       # noqa: E402

OUT = f"{HERE}/out{lib.VSUF}"
ARCH3 = dict(units=f"{GS}/r1_sv_negative_selection/results/sv_adaptive/nonsnp_event_units.npz",
             index=f"{GS}/common/results/af_store/index_nonsnp.npz",
             meta=f"{lib.PROJ}/panel/arch3/chr4/var_pa_231_arch3_chr4.meta.npz")        # the arch3 side, read only here
CUR = dict(units=f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz", index=f"{lib.AF_STORE}/index_nonsnp.npz",
           meta=f"{lib.var_pa_prefix('Chr4')}.meta.npz")
CONF = {"22 kb event": 1628240, "+23.6 kb allele": 1628241, "Caspian rearrangement": 1628228}   # arch3 unit ids
CH = "Chr4"


class Panel:
    """unit <-> member records <-> (pos, REF, ALT) sequences on Chr4, for one panel version's files"""
    def __init__(self, f):
        self.U = np.load(f["units"], allow_pickle=True)
        I = np.load(f["index"], allow_pickle=True); ch = I["chrom"].astype(str)
        m = np.load(f["meta"], allow_pickle=True)
        rl, al = m["ref_len"].astype(np.int64), m["alt_len"].astype(np.int64)
        cols = np.where(~((rl == 1) & (al == 1)))[0]                 # the panel's non-SNP columns, in store order
        rows = np.flatnonzero(ch == CH); self.off = rows[0]
        assert len(rows) == cols.size and rows[-1] - rows[0] + 1 == len(rows), "store/panel order differs"
        assert np.array_equal(I["ref_len"][rows].astype(np.int64), rl[cols]), "store/panel order differs"
        self.cols, self.ref, self.alt, self.pos = cols, m["ref"], m["alt"], m["pos"].astype(np.int64)
        ip, ix = self.U["indptr"], self.U["indices"]
        self.unit_of = np.full(int(ix.max()) + 1, -1, np.int64); self.unit_of[ix] = np.repeat(np.arange(len(ip) - 1), np.diff(ip))

    def allele(self, row):
        k = self.cols[row - self.off]
        return int(self.pos[k]), str(self.ref[k]), str(self.alt[k])

    def members(self, u):
        return self.U["indices"][self.U["indptr"][u]:self.U["indptr"][u + 1]]


def main():
    A, B = Panel(ARCH3), Panel(CUR)
    lo, hi = B.off, B.off + B.cols.size                               # current-panel Chr4 store rows
    seq_rows = {}
    for r in range(lo, hi):                                           # only near the locus: the GS-AOP region
        k = B.cols[r - lo]
        if 1_330_000 <= B.pos[k] <= 1_370_000:
            seq_rows.setdefault(B.allele(r), []).append(r)
    out = []
    for name, u in CONF.items():
        rep = int(A.U["rep"][u]); key = A.allele(rep)
        mem = {A.allele(int(r)) for r in A.members(u)}
        hit = seq_rows.get(key, [])
        units = sorted({int(B.unit_of[r]) for r in hit})
        assert len(units) == 1, f"{name}: arch3 unit {u} representative {key[0]} {len(key[1])}/{len(key[2])} matches {len(units)} units {units}"
        v = units[0]; vmem = {B.allele(int(r)) for r in B.members(v)}
        out.append(dict(configuration=name, unit_arch3=u, unit=v, panel=lib.PANEL, rep_pos=key[0], rep_ref_len=len(key[1]),
                        rep_alt_len=len(key[2]), n_members_arch3=len(mem), n_members=len(vmem), n_shared_alleles=len(mem & vmem)))
        print(f"{name}: arch3 unit {u} -> {lib.PANEL} unit {v}  ({len(mem & vmem)}/{len(mem)} arch3 member alleles by sequence, "
              f"{len(vmem)} members now)", flush=True)
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(out).to_csv(f"{OUT}/aop_unit_map.csv", index=False)
    print(f"wrote {OUT}/aop_unit_map.csv")


if __name__ == "__main__":
    main()
