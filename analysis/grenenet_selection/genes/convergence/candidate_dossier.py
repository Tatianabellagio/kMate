#!/usr/bin/env python
"""GPX6-style candidate dossier for any gene: resolve the lead variant, draw every figure,
run the audit, link it all into genes/top_candidates/<rank>_<SYM>/.

Normally driven by submit_candidate_dossier.sh (an sbatch array + one serial job). The
subcommands can also be run by hand on a compute node:

  python candidate_dossier.py resolve ERD7 [--pos P] [--store-row R] [--axis A] [--label L]
        resolve only: print the chosen variant and write results/candidates/<SYM>.json
  python candidate_dossier.py gene TOKEN --run DIR [overrides] [--tag T] [--auditdir D]
        PER-GENE, parallel-safe: resolve, locus / locus_nocall / locus_zoom / grid / ribbon,
        audit + neighbour expression. Writes only <SYM>-named files.
  python candidate_dossier.py shared --run DIR [--tag T] [--figdir F] [--date YYYY-MM-DD]
        SERIAL: every step that rewrites a shared table (registration, cis-eQTL matrix and
        cis_eqtl_all.csv, tfbs turnover_summary.csv, carrier_expression_test.csv), the figures
        that read them (expr, atac, atac_slide), then backs up and hard-links into <figdir>/<SYM>/.

TOKEN is a symbol or an AGI. --run DIR is the run folder made by the submit wrapper
(genes.txt, one status file per gene, the summary).

HOW THE VARIANT IS CHOSEN (every table below is the v2 list, results/candidate_list_v2_events_cr50/)
  gene       v2_candidate_list.csv, matched on `symbol` (case-insensitive) or `gene`; a token not
             on the list fails for that gene only, unless it is an AGI given with --pos (then its
             row comes from the TAIR10 gene models: a variant the list sets aside, e.g. an MNP).
  lead       the list's `best_unit`; store_row = that unit's representative af_store record
             (v2/units.py). With --pos: the strongest gea_pool.csv unit at that position (else the
             af_store key at it); with --store-row: that record.
  store_row  (--pos only) af_store index_nonsnp rows with the chosen key. One row -> it. Several
             (split records / Truvari event members with one key) -> the unit's representative
             record if it is one of them, else unresolved (pass --store-row).
  unit       nonsnp_event_units.npz. An SV unit with >1 member record is an EVENT: grid and
             ribbon plot the event sum (`unit`), as the GEA did (project rule: SVs are
             analysed as Truvari events).
  axis       the unit's best axis in gea_pool.csv (tile_cr50 GEA); a unit outside the pool
             needs --axis.
  label      "<size> bp <region> insertion|deletion|MNP"; region from v2_variants_classified.csv
             (every pool unit), else genic / promoter / intergenic by TSS distance.
  Overrides: --pos, --store-row, --axis, --label (single-gene runs).

WHAT IS SKIPPED, ALWAYS WITH A LOGGED REASON
  audit      SNP leads (the audit is non-SNP); an SV event whose resolved record carries
             < 90% of the event's founding frequency (ERD7: 38%) -- a per-record audit would
             describe a different quantity than the GEA tested. An event above 90% (EARLI1)
             is audited on that record and the log says so.
  eQTL       genes silent in 1001T rosettes (0 CPM in every accession) or < 50 genotyped accessions.
  expr       gene absent from the 1001T matrix (`lib.expression`). A silent gene still gets a figure.
  atac       never skipped: no ATAC peak is a result (panel D empty), logged as such.

Outputs: genes/top_candidates/<rank>_<SYM>/{locus,locus_nocall,locus_zoom,grid,ribbon,ribbon_width,garden_change,expr,atac,atac_slide}
.{png,pdf} (hard links to the raw renders), results/audit/<SYM>_{audit.txt,rivals.csv,
neighbours.csv}, results/candidates/<SYM>.json. Files about to be replaced in the figure
folder are first copied to <SYM>/old_<date>/. --tag T appends T to every raw render name so a
validation run leaves the real renders alone (pair it with --figdir / --auditdir scratch dirs).

PANEL VERSION (KMATE_PANEL, lib.py): every path above is the panel version's. With arch3v2 (the default) the list is
results_arch3v2/candidate_list_v2_events_cr50/, outputs go to results_arch3v2/ (candidates/, audit/, tfbs/, plots/, the
registries functional_track_candidates.csv / expression_test_variants.csv / carrier_expression_test.csv, started empty),
raw renders to dissection/{loci,results/plots}_arch3v2-style dirs (lib.DISSECTION_LOCI / DISSECTION_PLOTS), and the
folders to genes/top_candidates/ + genes/candidates/INDEX.csv (dossier_paths). With KMATE_PANEL=arch3
every path is the unsuffixed arch3 one. Shared and panel-independent: results/eqtl/ (an arch3v2 run reuses a gene's
existing cis-eQTL rows) and data/eqtl/ (expression exports).

env: kmate (+ meme for fimo, r_env for the expression export). Compute node.
"""
from __future__ import annotations
import os, sys, re, json, argparse, subprocess, shutil, datetime, filecmp
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GENES = os.path.dirname(HERE)
DISS = f"{GENES}/dissection"
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, HERE)
import lib                                                       # noqa: E402
import dossier_paths as DP                                       # noqa: E402  where each gene's folder lives
RES = lib.CONV_RESULTS               # results{lib.VSUF}: every panel-dependent output of the dossier (KMATE_PANEL)
CAND_DIR = f"{RES}/candidates"

PY = sys.executable
RSCRIPT = "/global/home/users/tbellg/miniforge3/envs/r_env/bin/Rscript"
MEME_BIN = "/global/home/users/tbellg/miniforge3/envs/meme/bin"
EQ = f"{lib.PROJ}/data/eqtl"
V2 = lib.V2_LIST                     # the live (cr50, Truvari-event) candidate list of the panel version
UNITS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"
EVENT_AUDIT_MIN_SHARE = 0.90
KINDS = ["locus", "locus_nocall", "locus_zoom", "grid", "ribbon", "ribbon_width", "garden_change", "expr", "atac",
         "atac_slide"]


class Unresolved(Exception):
    pass


# ---------------------------------------------------------------------------------- resolve
def _unit_index():
    I = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    U = np.load(UNITS_NPZ, allow_pickle=True)
    ip = U["indptr"]
    unit_of = np.empty(len(I["pos"]), np.int64)
    unit_of[U["indices"]] = np.repeat(np.arange(len(ip) - 1), np.diff(ip))
    return I, U, unit_of


def vclass(rl, al):
    d = abs(al - rl)
    if rl == 1 and al == 1:
        return "snp"
    return "mnp" if d == 0 else ("sv" if d >= 50 else "smallindel")


def _region(gene, unit, pos, rl):
    """The unit's region in v2_variants_classified.csv (every pool unit; the same value as
    v2_functional_units.csv where both have it; CDS where the unit's CDS handle on this gene is its content), else genic /
    promoter (lib.PROM_BP) / intergenic by TSS distance."""
    if unit is not None:
        # a unit whose CDS handle on THIS gene is its content (v2 step 3 `cds_by_content`: e.g. a deletion of the whole gene,
        # located by its flanks outside it) is a CDS variant of this gene, whatever its location
        U = pd.read_csv(f"{V2}/v2_functional_units.csv", usecols=["unit", "target_gene", "cds_by_content"])
        u = U[(U.unit == unit) & (U.target_gene == gene["gene"]) & U.cds_by_content.astype(bool)]
        if len(u):
            return "CDS", "v2 content (the coding layer finds this gene's protein changed; location by flanks is outside it)"
        F = pd.read_csv(f"{V2}/v2_variants_classified.csv", usecols=["unit", "region", "gene"])
        f = F[F.unit == unit]
        if len(f) and isinstance(f.region.iloc[0], str):
            if f.region.iloc[0] in ("CDS", "5'UTR", "3'UTR", "non-coding exon", "intron", "promoter") and f.gene.iloc[0] != gene["gene"]:
                ft = pd.read_csv(f"{V2}/v2_functional_units.csv", usecols=["unit", "target_gene", "ftier"])
                ft = ft[(ft.unit == unit) & (ft.target_gene == gene["gene"])].ftier
                lab = {"F5_downstream": "downstream", "F7_proximal": "intergenic"}.get(ft.iloc[0] if len(ft) else "", "intergenic")
                return lab, f"v2 handle on this gene ({f.region.iloc[0]} of {f.gene.iloc[0]})"
            return f.region.iloc[0], "v2_variants_classified"
    s, e_, strand = gene["start"], gene["end"], gene["strand"]
    if s <= pos <= e_:
        return "genic", "gene span"
    up = (s - (pos + rl - 1)) if strand == "+" else (pos - e_)
    return ("promoter" if 0 < up <= lib.PROM_BP else "intergenic"), "TSS distance"


def _units_info(unit):
    from v2 import units as V2U
    return V2U.info([unit])


def resolve(token, pos=None, store_row=None, axis=None, label=None, verbose=True):
    """token -> the per-gene config dict (see the module docstring for the rule)."""
    t = str(token).strip()
    v2 = pos is None and store_row is None          # the list's own lead (best_unit)
    M = pd.read_csv(f"{V2}/v2_candidate_list.csv", low_memory=False)
    src_name = "v2_candidate_list.csv"
    m = M[(M.symbol.astype(str).str.upper() == t.upper()) | (M.gene.str.upper() == t.upper())]
    if not len(m) and pos is not None and re.fullmatch(r"AT[1-5]G\d{5}", t.upper()):
        # a gene outside every candidate list (e.g. an MNP the v2 list sets aside): with an explicit --pos and an AGI,
        # build its row from the TAIR10 gene models and resolve the variant at that position like any --pos override
        Gx = lib.load_genes(); gx = Gx[Gx.gene == t.upper()]
        if not len(gx):
            raise Unresolved(f"{t}: not in {src_name} and not in the TAIR10 gene table. Nothing rendered for it.")
        m = pd.DataFrame([dict(gene=t.upper(), symbol=t.upper(), chrom=gx.chrom.iloc[0],
                               found_by="GEA (manual: outside the candidate list, --pos)")])
        src_name = "TAIR10 gene table (outside the candidate list)"
    if not len(m):
        raise Unresolved(f"{t}: not in {src_name} (the candidate list). Nothing rendered for it.")
    if len(m) > 1:
        raise Unresolved(f"{t}: ambiguous, matches {m.gene.tolist()}; pass the AGI")
    r = m.iloc[0].copy()
    if "found_by" not in r.index or not isinstance(r.found_by, str):
        r["found_by"] = "GEA (v2 list)"
    if v2:
        # the list's own lead = best_unit (a Truvari event for SVs): its representative af_store record
        unit0 = int(r.best_unit)
        U0 = _units_info(unit0)
        store_row = int(U0.rep_row.iloc[0])
        lead_note = f"v2 best_unit {unit0}"
    gene = r.gene
    sym = r.symbol if isinstance(r.symbol, str) and r.symbol.strip() else gene
    sym = sym.replace("/", "_").replace(" ", "_")
    chrom = r.chrom
    notes = []
    I, U, unit_of = _unit_index()
    CH = I["chrom"].astype(str)
    G = pd.read_csv(f"{V2}/gea_pool.csv")           # the v2 (tile_cr50) GEA pool, keyed on unit

    if store_row is not None:
        store_row = int(store_row)
        key = (str(CH[store_row]), int(I["pos"][store_row]), int(I["ref_len"][store_row]),
               int(I["alt_len"][store_row]))
        src = lead_note if v2 else "--store-row override"
    else:
        lpos, src = int(pos), "--pos override"
        pool = G[(G.chrom == chrom) & (G.pos == lpos)]
        if len(pool):
            p = pool.sort_values("best_nlp", ascending=False).iloc[0]
            key = (chrom, lpos, int(p.ref_len), int(p.alt_len))
            if len(pool) > 1:
                notes.append(f"{len(pool)} pool records at {chrom}:{lpos}; took the "
                             f"strongest (best_nlp {p.best_nlp:.2f})")
        else:
            rows = np.where((CH == chrom) & (I["pos"] == lpos))[0]
            keys = {(int(I["ref_len"][i]), int(I["alt_len"][i])) for i in rows}
            if len(keys) != 1:
                raise Unresolved(f"{sym}: {chrom}:{lpos} matches {len(keys)} allele keys "
                                 f"{sorted(keys)} and none in the pool; pass --store-row")
            k = keys.pop()
            key = (chrom, lpos, k[0], k[1])
            notes.append("lead not in the pool table; key taken from the af_store index")

    chrom, vpos, rl, al = key
    cls = vclass(rl, al)
    rows = np.where((CH == chrom) & (I["pos"] == vpos) & (I["ref_len"] == rl)
                    & (I["alt_len"] == al))[0]
    unit = n_mem = share = None
    if cls != "snp":
        if store_row is None:
            if len(rows) == 1:
                store_row, rrule = int(rows[0]), "unique key"
            elif not len(rows):
                raise Unresolved(f"{sym}: {chrom}:{vpos} {rl}/{al} not in the nonsnp af_store")
            else:
                reps = {int(U["rep"][unit_of[i]]) for i in rows} & set(int(i) for i in rows)
                if len(reps) == 1:
                    store_row, rrule = reps.pop(), "event representative record"
                else:
                    raise Unresolved(f"{sym}: key {chrom}:{vpos} {rl}/{al} names records "
                                     f"{list(rows)} and no rule picks one; pass --store-row")
                notes.append(f"{len(rows)} af_store records share the key; store_row by "
                             f"{rrule}")
        else:
            rrule = "v2 best_unit representative record" if v2 else "override"
        unit = int(unit_of[store_row])
        ip = U["indptr"]
        mem = U["indices"][ip[unit]:ip[unit + 1]]
        n_mem = int(len(mem))
        p0 = np.load(f"{lib.AF_STORE}/p0_nonsnp.npy")
        tot = float(np.nansum(p0[mem]))
        share = float(p0[store_row] / tot) if tot > 0 else np.nan
    else:
        rrule = "SNP (no af_store nonsnp row)"
        store_row = None

    if axis:
        ax, axsrc = axis, "--axis override"
    else:
        g = G[G.unit == unit]
        if not len(g):
            raise Unresolved(f"{sym}: unit {unit} is not in the v2 gea_pool.csv, so it has no GEA axis; pass --axis")
        ax, axsrc = g.sort_values("best_nlp").best_axis.iloc[-1], "gea_pool best_axis (v2)"

    Gn = lib.load_genes()
    gg = Gn[Gn.gene == gene]
    if not len(gg):
        raise Unresolved(f"{sym}: {gene} not in the TAIR10 gene table (lib.load_genes)")
    gg = gg.iloc[0]
    region, regsrc = _region(dict(gene=gene, start=int(gg.start), end=int(gg.end), strand=gg.strand), unit, vpos, rl)
    size = al - rl
    if label:
        lab, lab_short = label, label
    else:
        kind = "MNP" if size == 0 and cls != "snp" else ("SNP" if cls == "snp" else
                                                         ("insertion" if size > 0 else "deletion"))
        n = f"{rl} bp" if size == 0 else f"{abs(size)} bp"
        lab, lab_short = f"{n} {region} {kind}", f"{n} {kind}"
    event = cls == "sv" and n_mem is not None and n_mem > 1
    if cls == "snp":
        audit, why = False, "lead is a SNP; audit_candidate.py audits non-SNP records only"
    elif event:
        # audit_candidate.py audits a multi-record SV event as the event the GEA tested (summed frequency,
        # unioned carriers, event-level background and rivals); allele / effect checks use this record
        audit, why = True, (f"event audit ({n_mem} records); record {store_row} carries {share:.0%} of the "
                            f"event's founding frequency and is used for the allele / effect checks")
    else:
        audit, why = True, ""
    c = dict(sym=sym, gene=gene, input=t, chrom=chrom, pos=int(vpos), ref_len=int(rl),
             alt_len=int(al), size=int(size), vclass=cls, store_row=store_row,
             store_row_rule=rrule, unit=unit, event=bool(event), n_event_records=n_mem,
             record_share_of_event_p0=None if share is None else round(share, 3),
             axis=ax, axis_source=axsrc, scan="gea",
             found_by=str(r.found_by), region=region, region_source=regsrc, label=lab,
             label_short=lab_short, mode=region, gstart=int(gg.start), gend=int(gg.end),
             strand=gg.strand, lead_source=src, audit=audit, audit_note=why, notes=notes, panel=lib.PANEL,
             resolved_at=datetime.datetime.now().isoformat(timespec="seconds"))
    os.makedirs(CAND_DIR, exist_ok=True)
    json.dump(c, open(f"{CAND_DIR}/{sym}.json", "w"), indent=1)
    if verbose:
        print(f"RESOLVED {t} -> {sym} ({gene})  {chrom}:{vpos:,} {rl}/{al} [{cls}] "
              f"store_row {store_row} ({rrule}) unit {unit}"
              + (f" EVENT of {n_mem} records, this record {share:.0%} of p0" if event else "")
              + f"\n  axis {ax} ({axsrc}); scan {c['scan']}; region {region} ({regsrc}); "
                f"label '{lab}'; lead from {src}"
              + "".join(f"\n  note: {x}" for x in notes)
              + (f"\n  audit: {why}" if why else "")
              + f"\n  wrote {CAND_DIR}/{sym}.json")
    return c


# ---------------------------------------------------------------------------------- running
def step(msg):
    print(f"\n##### {datetime.datetime.now():%H:%M:%S} {msg}", flush=True)


def run(cmd, cwd, env=None):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=env)
    for line in (p.stdout + p.stderr).splitlines():
        if "Warning" in line or line.strip().startswith(("X = iraw", "R = logit")):
            continue
        print("   ", line, flush=True)
    if p.returncode:
        print(f"!!!!! exit {p.returncode}: {' '.join(cmd[:3])}", flush=True)
    return p.returncode


def raw_paths(c, tag):
    s = c["sym"]
    LO, PL = lib.DISSECTION_LOCI, lib.DISSECTION_PLOTS      # dissection/loci{VSUF}, dissection/results{VSUF}/plots
    R = {"locus": f"{LO}/{s}_combined{tag}",
         "locus_nocall": f"{LO}/{s}_combined_nocall{tag}",
         "locus_zoom": f"{LO}/{s}_combined_zoom{tag}",
         "grid": f"{PL}/{s}_garden_trajectories{tag}",
         "ribbon": f"{PL}/{s}__gridline{tag}",
         "ribbon_width": f"{PL}/{s}__gridline_width{tag}",
         "garden_change": f"{PL}/{s}__gardenchange{tag}",
         "expr": f"{RES}/plots/expr/expr_{s}{tag}",
         "atac": f"{RES}/plots/atac/atac_locus_{s}{tag}",
         "atac_slide": f"{RES}/plots/atac/atac_locus_{s}_slide{tag}"}
    return R


def locus_cfgs(c, tag):
    base = dict(gene=c["gene"], sym=c["sym"], chrom=c["chrom"], gstart=c["gstart"],
                gend=c["gend"], vpos=c["pos"], ref_len=c["ref_len"], alt_len=c["alt_len"],
                axis=c["axis"], scan=c["scan"], region=c["region"])
    if c["store_row"] is not None:
        base["store_row"] = c["store_row"]
    # locus = the GPX6 dossier render (no per-record no-call marks, which postdate it);
    # locus_nocall = the same with them; locus_zoom = the slide render (render_slide_figures)
    return {"locus": dict(base, pad=8000, show_nocall=False, suffix=tag),
            "locus_nocall": dict(base, pad=8000, suffix="_nocall" + tag),
            "locus_zoom": dict(base, pad=2500, compact=True, inset=False, suffix="_zoom" + tag)}


def grid_cfgs(c, tag):
    g = dict(chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"], alt_len=c["alt_len"],
             sym=c["sym"], climate=c["axis"])
    if c["event"]:
        g["unit"] = c["unit"]                     # event frequency = sum of member records
    elif c["store_row"] is not None:
        g["store_row"] = c["store_row"]
    R = raw_paths(c, tag)
    return {"grid": dict(g, label=c["label"], out=R["grid"]),
            "ribbon": dict(g, label=c["label_short"], bins=5, out=R["ribbon"]),
            # equal-width climate bins (an extreme tail stays apart) and the unbinned per-garden change
            "ribbon_width": dict(g, label=c["label_short"], bins=5, bin_mode="width", out=R["ribbon_width"]),
            "garden_change": dict(g, label=c["label_short"], out=R["garden_change"])}


def status_write(run_dir, token, text):
    if run_dir:
        os.makedirs(run_dir, exist_ok=True)
        open(f"{run_dir}/status_{token}.txt", "w").write(text + "\n")


def cmd_gene(a):
    """Per-gene, parallel-safe part."""
    try:
        c = resolve(a.token, a.pos, a.store_row, a.axis, a.label)
    except Unresolved as e:
        print(f"FAILED {e}")
        status_write(a.run, a.token, f"FAIL\t{e}")
        sys.exit(2)
    status_write(a.run, a.token, f"OK\t{c['sym']}")
    tag = a.tag
    for k, cfg in locus_cfgs(c, tag).items():
        step(f"plot_locus_combined ({k}) {json.dumps(cfg)}")
        run([PY, "-u", "plot_locus_combined.py", json.dumps(cfg)], DISS)
    for k, cfg in grid_cfgs(c, tag).items():
        script = {"grid": "plot_variant_garden_grid.py",
                  "garden_change": "plot_variant_garden_change.py"}.get(k, "plot_variant_garden_ribbon.py")
        step(f"{script} {json.dumps(cfg)}")
        run([PY, "-u", script, json.dumps(cfg)], DISS)
    if c["audit"]:
        if c["audit_note"]:
            step(f"audit NOTE: {c['audit_note']}")
        env = dict(os.environ, PATH=f"{MEME_BIN}:{os.environ.get('PATH', '')}")
        step("audit_candidate")
        run([PY, "-u", "audit_candidate.py", c["sym"], "--outdir", a.auditdir], HERE, env)
        step("neighbour_expression")
        run([PY, "-u", "neighbour_expression.py", c["sym"], "--outdir", a.auditdir], HERE)
    else:
        step(f"audit SKIPPED: {c['audit_note']}")
    step("done (per-gene part)")


def _replace_rows(df, keycol, key, new):
    """Replace the rows of `key` in place (same position), or append: keeps file order."""
    hit = np.where(df[keycol].astype(str) == str(key))[0]
    if not len(hit):
        return pd.concat([df, new], ignore_index=True)
    i = hit[0]
    rest = df.drop(df.index[hit])
    return pd.concat([rest.iloc[:i], new, rest.iloc[i:]], ignore_index=True)


def _registry(f, cols):
    """A registry table of RES; a panel version's first dossier run starts it empty (header only)."""
    if not os.path.exists(f):
        os.makedirs(os.path.dirname(f), exist_ok=True)
        pd.DataFrame(columns=cols).to_csv(f, index=False)
    return pd.read_csv(f)


REG_FT = ["symbol", "gene", "chrom", "pos", "ref_len", "alt_len", "axis"]
REG_EX = ["chrom", "pos", "ref_len", "alt_len", "gene", "sym", "src", "mode"]


def register(c):
    f = f"{RES}/functional_track_candidates.csv"
    F = _registry(f, REG_FT)
    row = dict(symbol=c["sym"], gene=c["gene"], chrom=c["chrom"], pos=c["pos"],
               ref_len=c["ref_len"], alt_len=c["alt_len"], axis=c["axis"])
    old = F[F.symbol == c["sym"]]
    same = len(old) == 1 and all(str(old.iloc[0][k]) == str(v) for k, v in row.items())
    if not same:
        if len(old):
            print(f"  functional_track_candidates: {c['sym']} REPLACED "
                  f"{old.iloc[0].to_dict()} -> {row}")
        F = _replace_rows(F, "symbol", c["sym"], pd.DataFrame([row]))
        F.to_csv(f, index=False)
        print(f"  registered {c['sym']} in functional_track_candidates.csv")
    f = f"{RES}/expression_test_variants.csv"
    V = _registry(f, REG_EX)
    hit = V[(V.sym == c["sym"]) & (V.pos == c["pos"]) & (V.ref_len == c["ref_len"])
            & (V.alt_len == c["alt_len"])]
    if not len(hit):
        row = dict(chrom=c["chrom"], pos=c["pos"], ref_len=c["ref_len"], alt_len=c["alt_len"],
                   gene=c["gene"], sym=c["sym"], src="candidate_dossier", mode=c["mode"])
        V = _replace_rows(V, "sym", c["sym"],
                          pd.DataFrame([{k: v for k, v in row.items() if k in V.columns}]))
        V.to_csv(f, index=False)
        print(f"  registered {c['sym']} in expression_test_variants.csv")


def eqtl(c):
    import run_eqtl_cis as R
    f = f"{R.OUT}/cis_eqtl_all.csv"
    if lib.PANEL != "arch3":
        # the cis-eQTL scan (1001G SNPs x 1001T expression) does not depend on the panel: results/eqtl/ is shared, and an
        # arch3v2 run reuses a gene's existing rows instead of rewriting the arch3-era table; a gene not yet scanned is added
        Q0 = pd.read_csv(f, usecols=["gene", "nlp", "ps"])
        q = Q0[Q0.gene == c["gene"]]
        if len(q):
            return (f"reused (shared, panel-independent) {len(q):,} SNP tests, peak -log10p {q.nlp.max():.2f} at "
                    f"{int(q.loc[q.nlp.idxmax(), 'ps']):,}")
    P = R.phenotypes()
    fam = pd.read_csv(f"{R.BFILE}.fam", sep=r"\s+", header=None, usecols=[0, 1],
                      names=["fid", "iid"], dtype=str)
    A = R.run_gene(c["gene"], c["sym"], lib.load_genes(), P, fam)
    if A is None:
        return "skipped (see the reason above: silent in 1001T rosettes or too few accessions)"
    Q = pd.read_csv(f)
    _replace_rows(Q, "symbol", c["sym"], A).to_csv(f, index=False)
    return f"{len(A):,} SNP tests, peak -log10p {A.nlp.max():.2f} at {int(A.loc[A.nlp.idxmax(), 'ps']):,}"


def tfbs(c):
    import pysam, tfbs_turnover as TF
    x = TF.run_one(TF.candidate_row(c), 400, 1e-4, TF.FIMO, pysam.FastaFile(TF.REF_FA))
    if x is None:
        return "skipped (run_one returned nothing: allele not readable from the panel)"
    f = f"{TF.OUT}/turnover_summary.csv"
    S = pd.read_csv(f) if os.path.exists(f) else pd.DataFrame(columns=["symbol"])
    _replace_rows(S, "symbol", c["sym"], pd.DataFrame([x])).to_csv(f, index=False)
    return f"lost {x['n_lost']} / gained {x['n_gained']} ({x.get('families_lost', '')})"


def gene_dir(figdir, sym, gene=None):
    """The gene's folder: its existing dossier folder wherever it is (`dossier_paths`, hand-arranged folders included);
    for a new dossier <figdir>/<rank>_<SYM> from the catalog INDEX.csv, or <figdir>/_unlisted_<SYM> off the list."""
    D = DP.dossier_folders()
    d = D.get(sym) or (D.get(gene) if gene else None)      # by AGI too: a dossier whose symbol changed (SIG5 -> SIGE)
    if d:
        return d
    ix = f"{DP.CATALOG}/INDEX.csv"      # naming comes from the catalog; dossier folders live in top_candidates{VSUF}
    if os.path.exists(ix):
        I = pd.read_csv(ix)
        hit = I[(I.symbol == sym) | (I.gene == sym)]
        if len(hit):
            return f"{figdir}/{hit.folder.iloc[0]}"
    return f"{figdir}/_unlisted_{sym}"


def promote(sym, figdir, gene=None):
    """A first full run-down promotes the gene: move its catalog folder candidates/ -> figdir and record the new location
    in candidates/INDEX.csv. A gene that already has a dossier folder (anywhere) is left where it is."""
    D = DP.dossier_folders()
    if D.get(sym) or (gene and D.get(gene)):
        return
    d = gene_dir(figdir, sym, gene)
    src = f"{DP.CATALOG}/{os.path.basename(d)}"
    if os.path.isdir(src) and not os.path.exists(d):
        os.makedirs(figdir, exist_ok=True)
        shutil.move(src, d)
        print(f"  promoted {os.path.basename(d)} -> {figdir}")
    ix = f"{DP.CATALOG}/INDEX.csv"
    if os.path.exists(ix):
        I = pd.read_csv(ix)
        if "location" in I.columns:
            I.loc[(I.symbol == sym) | (I.gene == sym), "location"] = os.path.relpath(figdir, GENES)   # as the index stores it
            I.to_csv(ix, index=False)


def link_all(c, tag, figdir, date, auditdir=None):
    """Back up what is about to be replaced, then hard-link the raw renders in."""
    R = raw_paths(c, tag)
    promote(c["sym"], figdir, c["gene"])
    d = gene_dir(figdir, c["sym"], c["gene"])
    os.makedirs(d, exist_ok=True)
    got, miss = [], []
    for k in KINDS:
        for ext in ("png", "pdf"):
            src, dst = f"{R[k]}.{ext}", f"{d}/{k}.{ext}"
            if not os.path.exists(src):
                miss.append(f"{k}.{ext}")
                continue
            if os.path.exists(dst) and not os.path.samefile(src, dst):
                # DOSSIER_OLD_DIR (env): keep the replaced files outside the folder, mirroring genes/ (a full backup run)
                ob = os.environ.get("DOSSIER_OLD_DIR")
                bk = f"{ob}/{os.path.relpath(d, GENES)}/old_{date}" if ob else f"{d}/old_{date}"
                os.makedirs(bk, exist_ok=True)
                if not os.path.exists(f"{bk}/{k}.{ext}"):   # keep the FIRST backup of the day
                    shutil.copy2(dst, f"{bk}/{k}.{ext}")
                os.remove(dst)
            if not os.path.exists(dst):
                try:
                    os.link(src, dst)
                except OSError:
                    shutil.copy2(src, dst)
            got.append(f"{k}.{ext}")
    # audit + candidate json beside the figures, so one folder holds everything for the gene
    for src in [f"{auditdir}/{c['sym']}_{x}" for x in ("audit.txt", "rivals.csv", "neighbours.csv")] \
            + [f"{CAND_DIR}/{c['sym']}.json"]:
        if auditdir and os.path.exists(src):
            dst = f"{d}/candidate.json" if src.endswith(".json") else f"{d}/{os.path.basename(src).replace(c['sym'] + '_', '')}"
            if os.path.exists(dst):
                os.remove(dst)
            try:
                os.link(src, dst)
            except OSError:
                shutil.copy2(src, dst)
    if os.path.exists(f"{d}/candidate.json"):        # resolve() wrote the plan; the json records what the folder holds
        c["audit"] = DP.sync_audit_flag(d)
    return got, miss


def cmd_shared(a):
    toks = [x.strip() for x in open(f"{a.run}/genes.txt") if x.strip()]
    C, summary = [], []
    for t in toks:
        st = f"{a.run}/status_{t}.txt"
        s = open(st).read().strip().split("\t") if os.path.exists(st) else ["MISSING", ""]
        if s[0] != "OK":
            print(f"skip {t}: per-gene task {s[0]} {s[1] if len(s) > 1 else ''}")
            summary.append(dict(input=t, sym="", status=s[0], detail=s[1] if len(s) > 1 else
                                "per-gene task did not run"))
            continue
        C.append(json.load(open(f"{CAND_DIR}/{s[1]}.json")))
    if not C:
        print("nothing to do"); return
    tag = a.tag
    step("register (functional_track_candidates.csv, expression_test_variants.csv)")
    for c in C:
        register(c)
    step("isoform export for the splicing test (export_expression_long.R: existing genes + new)")
    old_l = pd.read_csv(f"{EQ}/expr_isoforms.csv", usecols=["id"]).id.str.replace(r"\.\d+$", "", regex=True).unique().tolist()
    new_l = [c["gene"] for c in C if c["gene"] not in set(old_l)]
    if new_l:                                     # the script rewrites the files, so pass old + new; same seed -> same control set
        nctl = pd.read_csv(f"{EQ}/expr_control.csv", usecols=["id"]).id.nunique()
        for f in ("expr_isoforms.csv", "expr_control.csv"):
            shutil.copy2(f"{EQ}/{f}", f"{a.run}/{f}.backup")
        run([RSCRIPT, "export_expression_long.R", str(nctl), *old_l, *new_l], HERE)
    else:
        print("  all genes already in expr_isoforms.csv")
    res = {c["sym"]: {} for c in C}
    for c in C:
        step(f"eqtl {c['sym']}")
        res[c["sym"]]["eqtl"] = eqtl(c)
        print(f"  eQTL {c['sym']}: {res[c['sym']]['eqtl']}")
    for c in C:
        step(f"tfbs {c['sym']}")
        res[c["sym"]]["tfbs"] = tfbs(c)
        print(f"  TFBS {c['sym']}: {res[c['sym']]['tfbs']}")
    step("carrier_expression_test.py (whole table)")
    run([PY, "-u", "carrier_expression_test.py"], HERE)
    T = pd.read_csv(f"{RES}/carrier_expression_test.csv")
    import carrier_expression_test as CT
    have = set(CT.expression([c["gene"] for c in C]).columns)      # genes in the 1001T matrix (`lib.expression`)
    ex = []
    for c in C:
        t = T[(T.sym == c["sym"]) & (T.pos == c["pos"]) & (T.alt_len == c["alt_len"])]
        stt = t.status.iloc[0] if len(t) else "no row"
        if c["gene"] not in have:
            res[c["sym"]]["expr"] = f"SKIPPED: {c['gene']} not in the 1001T matrix"
            print(f"  expr {c['sym']}: {res[c['sym']]['expr']}")
        else:
            ex.append(c["sym"])
            if stt == "gene not in 1001T":
                stt = "not in the 1001T matrix"
            res[c["sym"]]["expr"] = f"carrier test: {stt}"
    if ex:
        step(f"plot_expression {' '.join(ex)}")
        run([PY, "-u", "plot_expression.py", *ex, "--suffix", tag] if tag else
            [PY, "-u", "plot_expression.py", *ex], HERE)
    for c in C:
        step(f"plot_atac {c['sym']}")
        run([PY, "-u", "plot_atac.py", c["sym"], "--no-enrichment", "--suffix", tag], HERE)
        step(f"plot_atac (slide) {c['sym']}")
        run([PY, "-u", "plot_atac.py", c["sym"], "--no-expr", "--compact", "--pad", "3000",
             "--no-vartag", "--suffix", "_slide" + tag, "--no-enrichment"], HERE)
        import atac_overlap as AO
        ov = AO.peak_overlap(AO.load_peaks(), [c["chrom"]], np.array([c["pos"]]),
                             np.array([c["ref_len"]]))
        res[c["sym"]]["atac"] = ("lead overlaps an ATAC peak" if bool(ov.in_atac.iloc[0]) else
                                 "no ATAC peak at the lead (figure drawn, panel D empty there)")
    step(f"backup + link into {a.figdir}")
    for c in C:
        got, miss = link_all(c, tag, a.figdir, a.date, a.auditdir)
        print(f"  {c['sym']}: linked {len(got)}; missing {miss or 'none'}")
        summary.append(dict(input=c["input"], sym=c["sym"], status="OK" if not miss else
                            "PARTIAL", detail=f"missing {miss}" if miss else "",
                            variant=f"{c['chrom']}:{c['pos']} {c['ref_len']}/{c['alt_len']} "
                                    f"{c['vclass']}" + (" EVENT" if c["event"] else ""),
                            store_row=c["store_row"], axis=c["axis"],
                            audit="run" if c["audit"] else f"skipped: {c['audit_note']}",
                            **res[c["sym"]]))
    S = pd.DataFrame(summary)
    S.to_csv(f"{a.run}/summary.tsv", sep="\t", index=False)
    step(f"summary -> {a.run}/summary.tsv")
    print(S.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name in ("resolve", "gene"):
        p = sp.add_parser(name)
        p.add_argument("token")
        p.add_argument("--pos", type=int)
        p.add_argument("--store-row", type=int)
        p.add_argument("--axis")
        p.add_argument("--label")
        if name == "gene":
            p.add_argument("--run", required=True)
            p.add_argument("--tag", default="")
            p.add_argument("--auditdir", default=f"{RES}/audit")
    p = sp.add_parser("promote", help="move the genes' catalog folders candidates/ -> top_candidates/ (run at submit time)")
    p.add_argument("tokens", nargs="+")
    p.add_argument("--figdir", default=lib.DOSSIER_TOP)
    p = sp.add_parser("shared")
    p.add_argument("--run", required=True)
    p.add_argument("--tag", default="")
    p.add_argument("--figdir", default=lib.DOSSIER_TOP)
    p.add_argument("--auditdir", default=f"{RES}/audit")
    p.add_argument("--date", default=f"{datetime.date.today():%Y-%m-%d}")
    a = ap.parse_args()
    if a.cmd == "promote":
        M = pd.read_csv(f"{V2}/v2_candidate_list.csv", usecols=["gene", "symbol"], low_memory=False)
        for t in a.tokens:
            h = M[(M.symbol.astype(str).str.upper() == t.upper()) | (M.gene.str.upper() == t.upper())]
            if not len(h):
                print(f"  not on the v2 list, not promoted: {t}")
                continue
            promote(h.symbol.iloc[0] if isinstance(h.symbol.iloc[0], str) else h.gene.iloc[0], a.figdir, h.gene.iloc[0])
        return
    if a.cmd == "resolve":
        try:
            resolve(a.token, a.pos, a.store_row, a.axis, a.label)
        except Unresolved as e:
            sys.exit(f"FAILED {e}")
    elif a.cmd == "gene":
        cmd_gene(a)
    else:
        cmd_shared(a)


if __name__ == "__main__":
    main()
