"""BURDEN_MODE=count builds of the burden notebooks (2026-10-09).

Each builder keeps its rate notebook as the default. With BURDEN_MODE=count it calls `apply()`, which
  - flips every code cell's `MODE="rate"` to `MODE="count"` (the cells build their fit suffixes from MODE: `_count`
    before `_int`/CRTAG, as `_sv_burden_pooled_models.R` BURDEN_MODE=count writes them),
  - drops the cells named in `drop` (permutation / shuffle sections that were not rerun, sections that do not depend on
    the burden, and the Reading),
  - puts a note first, and writes `<name>_count.ipynb`.
The rate build (default) is written to `notebooks/burden_rate/<name>.ipynb`: on 2026-10-09 counts became the reported
burden and the rate notebooks were moved there so the two are not confused.
The fits are `_submit_count_notebooks.sh` (and `_submit_minor_refit.sh` / `_submit_refit_callrate.sh` with
BURDEN_MODE=count for the six-context arms).
"""
import os

from _main_fig_common import new_markdown_cell

MODE = os.environ.get("BURDEN_MODE", "rate")
assert MODE in ("rate", "count")


def note(rate_nb, dropped="", own_text=False):
    if own_text:
        return f"""# COUNT burdens (the reported version of `{rate_nb}`)

Burdens are counts: a founder's burden in each class is the **number** of passing events whose minor allele it carries,
z-scored across founders (since 2026-10-09 the reported measure; the rate version, carried / called, is
`burden_rate/{rate_nb}`). "% per carried event" is the coefficient divided by the SD of the count. Events: called in
≥ 90% of founders with ≥ 2 minor-allele carriers (18,397). Fits: `_sv_burden_pooled_models.R` BURDEN_MODE=count (tagged
`_count`); built by this notebook's builder with `BURDEN_MODE=count` (`_count_mode.py`). Interaction p-values: the
garden-temperature permutation null where this notebook shows one (1,000 replicates, `_submit_perm_count.sh`),
otherwise the likelihood-ratio test. Text and numbers below are the count fits'.{dropped}"""
    return f"""# COUNT burdens — `{rate_nb}` refitted

**This is `{rate_nb}` with count burdens.** Every model below is the one fitted there, with one change: a founder's
burden in each class is the **number** of passing events whose minor allele it carries, z-scored across founders, instead
of that number divided by the events it is called at (the rate). "% per carried event" is the coefficient divided by the
SD of the count. Fits: `_sv_burden_pooled_models.R` with BURDEN_MODE=count (tagged `_count`); built by this notebook's
builder with `BURDEN_MODE=count` (`_count_mode.py`).

⚠ **The text cells are the rate notebook's.** Where they quote numbers, those are the rate fits'; every printed output
and figure is from the count fits.{dropped}"""


def apply(name, cells, rate_nb, drop=(), dropped="", text=None):
    """rate: (name, cells) unchanged. count: the count notebook's name and cells. `text` = {rate cell source: count
    cell source}: markdown written for the count fits replaces the rate text cell by cell (a source mapped to None is
    dropped); with `text` given, the header no longer warns that the text is the rate notebook's."""
    if MODE == "rate":                     # the rate (carried / called) notebooks are retired (2026-10-14, archived as rendered)
        raise SystemExit("rate builds are retired (archive/burden_five_location_retired_2026-10-14/notebooks/burden_rate/); "
                         "build with BURDEN_MODE=count")
    drop = set(drop); text = text or {}
    out = [new_markdown_cell(note(rate_nb, dropped, own_text=bool(text)))]
    n = 0
    for c in cells:
        if c.source in drop:
            continue
        if c.source in text:
            if text[c.source] is None: continue
            c = new_markdown_cell(text[c.source]) if c.cell_type == "markdown" else c
            if c.cell_type == "code": raise SystemExit("count text replaces markdown cells only")
        if c.cell_type == "code" and 'MODE="rate"' in c.source:
            c.source = c.source.replace('MODE="rate"', 'MODE="count"'); n += 1
        out.append(c)
    assert n > 0, "no code cell carries MODE=\"rate\": the count switch would change nothing"
    return name.replace(".ipynb", "_count.ipynb"), out
