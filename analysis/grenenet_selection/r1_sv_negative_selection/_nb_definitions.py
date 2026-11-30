"""Shared "Definitions" section for the SV notebooks: how every quantity the notebooks use is defined, written once.

Each builder includes the sections that apply to it, right after its title:
    from _nb_definitions import definitions
    new_markdown_cell(definitions("frame", "unit", "region", ...))
Every statement here is the definition the code implements; the script named next to it is where it is computed. If a
definition changes in the code, change it here, and every notebook that includes it changes with it.
"""

SECTIONS = {
"frame": """**Reference frame: Col-0.** Coordinates, gene models and genomic regions come from TAIR10 (Col-0), the only
complete annotation; the carriers' assembly annotations are Liftoff projections of it plus Helixer models. This is a
stated bias, not a hidden one. It is handled where it changes a result: SVs are located at their breakpoints rather
than by the allele Col-0 happens to carry (*Genomic region*), frequencies are folded (*Frequencies*), and the burden
models count each variant's minor allele rather than its non-Col-0 allele (*Burden*).""",

"unit": """**Unit: the SV event.** The panel (arch3v2 since 2026-10-22, before that arch3; 231 founders, HPRC Minigraph-Cactus decomposition) holds biallelic
records; an *SV record* has |ALT − REF| ≥ 50 bp. One insertion is often split across several records (one per assembly
path), so records are merged into **Truvari events** (`_build_event_map.py`, `truvari collapse` defaults): within a
graph bubble and of the same type, two records match if their sizes are ≥ 95% similar, their inserted / deleted
sequences ≥ 95% similar, and their positions ≤ 500 bp apart; greedy, no chaining; the event's **representative** is its
earliest record. An event's **carriers** are the founders carrying any of its records, its **called** founders those
called at any of them. Every analysis counts events; an event takes the sequence class and the location of its
representative record. (Records of one event agree on their TE class in 97% of multi-record events.)""",

"pa": """**Presence / absence, and why insertions and deletions are pooled.** An SV is a presence/absence
polymorphism of a segment of sequence. *Insertion* (the segment is absent from Col-0) and *deletion* (Col-0 has it)
only record which allele Col-0 carries. So wherever the question is what an SV contains or where it sits, insertions
and deletions are **pooled**; the split is still reported in tables, so it can be checked. The **presence allele** is
the allele with the segment: an insertion's non-Col-0 allele, a deletion's Col-0 allele.""",

"region": """**Genomic region (location).** An SV is located by the sequence **both alleles share**: the two reference
bases just outside the variable segment, `pos − 1` and `pos + len(REF)` (its breakpoints in Col-0;
`_sv_sfs_context.locate`). Each flanking base gets one region by first match, and the SV takes the higher-priority
region of its two flanks:

`CDS > UTR > intron > TE > promoter > intergenic`

- **CDS / UTR**: TAIR10 `CDS` / `five_prime_UTR` + `three_prime_UTR` features (any isoform);
- **intron**: inside a gene but not in an exon;
- **TE**: inside an annotated TAIR10 `transposable_element` (a region of the Col-0 genome, not what the SV carries);
- **promoter**: ≤ 1 kb upstream of a gene's start, strand-aware;
- **intergenic**: none of the above.

**Genes are the TAIR10 protein-coding genes minus the TE-derived ones**, for location as for content (*TE-derived
genes*, under *Content*). Their CDS, UTRs, introns and promoters are removed from the gene layers before any SV is
located (`_sv_sfs_context.layers`; the same exclusion in the origin spectra, the CDS-gene tables and the codon
degeneracy step), so an SV whose flanks fall only in a TE-derived gene is not a CDS / UTR / intron / promoter SV: it
falls through to the TE layer (or intergenic). On the event catalogue this moved 685 events (0.8%) to another region,
84 of them in the burden model; burden-model CDS events went from 1,336 to 1,312 (the TE · CDS class lost 8).

Why the flanks: locating an SV by the span of its REF allele describes the segment itself whenever Col-0 has it (a
deletion) but only the gap when Col-0 lacks it (an insertion). A deletion that removes a whole gene would be "in CDS"
because the gene *is* the segment. With the flanks, location means the same for both: where in the shared genome the
variable segment sits. What the segment contains is the separate *content* axis. Changing from the span rule moved 1.3%
of the burden model's events (3.7% of all insertion events, 8.4% of deletion events). SNPs and short indels are
located at their own position. Every region-labelled table and model (catalogue, burdens, spectra, garden frequencies)
uses this one rule, from one place: the event catalogue (`sv_event_catalog.csv`, `context` and the per-layer flags
`L_*`); the burden builds check that their labels equal it. Every other class an event is grouped by (TE content,
content class, TE superfamily / family, size, frame, replacement) is written once, in `sv_event_classes.csv`
(`_sv_event_classes.py`), and read from there.

**The three burden models place every SV event in the same six regions** (2026-10-14). Burden model 1
(`sv_burden_model_count.ipynb`) has one burden per region. Burden model 2 (`sv_burden_cargo_count.ipynb`) crosses
content (TE / non-TE) with the same six regions, and burden model 3 (`sv_burden_te_gene_count.ipynb`) crosses three
content groups (any TE / carries a gene / other) with them, so "reference TE" is a location in all three and "TE
content" is what the SV carries. Every burden table is built by one script from the master inputs
(`_sv_burden_class_build.py --loc6`: `sv_event_carriers.npz`, `sv_event_classes.csv`, the catalogue's `context`).
Until 2026-10-14 the content models used five regions, an SV whose flanks sat only in an annotated TE counting as
promoter or intergenic (`loc` of `sv_event_classes.csv`, still there for the retired fits); those models are archived.""",

"content": """**Content (what the segment is).** Read in a genome that **has** the segment: a carrier's own genome
assembly for an insertion, Col-0 for a deletion.

- **TE content** (`_te_classify.py`, `TE_CLASSIFICATION_PIPELINE.md`; read by every analysis from
  `sv_event_gcargo.csv`, `span_te`; "TE" = `span_te` ≥ 0.5 everywhere): RepeatMasker 4.2 with GraffiTE's settings (`-s`,
  low-complexity masking on) and the RepBase *A. thaliana* library (`athrep.ref`, 1,136 consensus sequences), on the
  whole segment. `span_te` = the share of the segment covered by the union of TE hits (simple repeat, low complexity and
  satellite excluded); `span_simple` the same for simple repeats. TE family = the family covering most of the segment.
- **Gene content** (`_sv_gcargo_classes.py`): an insertion carries a gene if, in a carrier's 1001G+ assembly, it holds
  ≥ 50% of the coding sequence of a TAIR10 gene (Liftoff) or a gene model absent from TAIR10 (Helixer) whose protein
  best matches a non-TE Col-0 gene; a deletion carries a gene if it removes ≥ 50% of a TAIR10 gene's coding sequence.
  A TE's own genes never count: TE-derived TAIR10 "protein-coding" loci (below) and Helixer models whose protein best
  matches a TE-derived gene or a TE protein. Insertions that could not be placed in any carrier assembly (12%) have no gene call and are
  classified by TE content alone.
- **TE-derived genes** (`_te_derived_genes.py` → `tair10_te_derived_genes.csv`, flag `te_gene`; 428 of the TAIR10
  protein-coding genes). TAIR10 types most TE genes as `transposable_element_gene`, but some TE remnants are annotated
  as ordinary protein-coding genes. A protein-coding gene is TE-derived if ANY of: (1) *protein*: its protein aligns to
  a curated TE-encoded protein (Borredá *et al.*, 5,244 ORFs of transcribed Col-0 TEs) over ≥ 50% of its length
  (blastp e ≤ 1e-10); (2) *location*: ≥ 50% of its CDS lies inside annotated TAIR10 TE sequence; (3) *name*: its
  TAIR name is a TE-protein name (transposase, reverse transcriptase, RNase H, integrase, gypsy/copia, MULE, CACTA,
  hAT, Helitron, Ta11, ...); (4) *LTR pair*: it lies between two annotated fragments of the same LTR-retrotransposon
  family, each ending / starting within 100 bp of the gene (the unannotated interior of an element whose LTRs are
  annotated; added 2026-10-07 for AT2G40955 and AT4G15096, between ATGP9B LTRs). Known **domesticated** transposases
  (FAR1, FHY3, FRS*, DAYSLEEPER, MUG*, ...) not mostly inside TE sequence are host genes and are kept as genes. The
  same 428 genes are excluded everywhere: from gene content and from the gene layers of *Genomic region*.
- **The 8 classes** (`sv_event_gcargo.csv`, `cls`): **TE** (≥ 50% TE, no gene), **partial TE** (≥ 10% and < 50% TE,
  no gene), **known gene + TE** / **known gene, no TE** (a TAIR10 or organellar gene; for a deletion, a Col-0 gene),
  **unannotated gene + TE** / **unannotated gene, no TE** (a protein-supported Helixer-only gene), **simple repeat**
  (< 10% TE, ≥ 50% simple repeat / low complexity), **nothing identified** (the rest). "+ TE" means ≥ 10% TE.
- **Thresholds, and why** (`_sv_gcargo_classes.py`, `TE_FLOOR` = 0.10, `SIMPLE_MIN` = 0.50; set 2026-10-08). "Some TE"
  needs at least 10% of the segment masked as TE, so that a few masked bases in a long segment do not make it a TE SV;
  a simple repeat needs at least half of the segment simple repeat / low complexity, the same bar as "TE". Until
  2026-10-08 both were "any masked base" (> 0). The change moved, among the 18,418 burden-model events of the time (arch3), 95 from partial
  TE to other and 42 from gene + TE to gene (`content`), and 695 from simple repeat to nothing identified (`cls`); TE
  (≥ 50%) did not change, so neither did any TE / non-TE burden term (the cargo model of record, its permutation null,
  the size, continuous and frame variants).
- **Replacements** (`sv_event_classes.csv`, `replacement`). Some events have sequence of their own on both alleles:
  Col-0 has segment A and the carrier a different segment B at the same site (e.g. Chr5|1618255, a 19,485 bp REF
  against a 19,376 bp ALT that share no sequence). As is usual, insertion / deletion is decided by net length and
  content is read from the longer allele; events whose shorter allele (less its anchor base) is ≥ 50% as long as the
  longer one are **flagged, not re-classified** (their number, all and passing, is printed by the SV-content notebook at the end
  of 1c; on the arch3 event set of 2026-10-08 they were 15 of the 18,418 burden-model events, too few to move any burden term). Their location is unaffected (B sits where A was, between the same flanks).
- **The 5 groups** (`cls5`): TE, partial TE, **carries a gene** (the four gene classes), simple repeat, nothing
  identified.""",

"sizeframe": """**Size and reading frame** (`sv_event_classes.csv`). **Size** = the event's length (`size_bp`, the
catalogue's |ALT − REF| of the representative record); the size split is < 500 bp (**small**) / ≥ 500 bp (**large**), as
in every size analysis. **Reading frame**: an SV whose length is a multiple of 3 adds or removes whole codons and keeps
the protein's reading frame downstream (**in-frame**); any other length shifts it (**frameshift**). This is a rule on
length, not a prediction of the protein change (an SV spanning an exon boundary can change a protein in other ways).
**In-frame enrichment** = the share of in-frame lengths divided by the 1/3 expected by chance.""",

"freq": """**Frequencies.** Per event: *c* founders carry the non-Col-0 allele, *k* founders are called (at any of its
records); **call rate** = *k* / 231. The **presence frequency** is *c*/*k* for an insertion and 1 − *c*/*k* for a
deletion; the **minor allele** is whichever of presence / absence is at frequency ≤ 0.5, and **MAF** = its frequency
(the folded frequency; `_sv_event_polarity.py`). No ancestral / derived call is made.

- **Site-frequency spectra** (`_sv_classic_sfs.py`): variants called in ≥ 90% of founders and segregating
  (1 ≤ *c* ≤ *k* − 1; singletons included). Missing calls are handled by projecting every variant to a common sample of
  *M* = 200 by hypergeometric sampling (the standard down-projection). Spectra are **folded** wherever SVs are compared
  across insertions and deletions, since the unfolded spectrum depends on which allele Col-0 carries.
- **Minor-allele counts** (folded, no projection): min(presence carriers, absence carriers) among called founders.
- **GrENE-net frequencies** (`_sv_grenenet_sfs.py`): the frequency of a variant in a garden is the
  founder-composition-weighted share of called founders carrying it, Σ h_f g_fv / Σ h_f c_fv, with h the founders'
  relative abundance at the start (seed mix) or in the garden's last generation.""",

"filter": """**Which events enter.** *Burden model and its checks*: events called in ≥ 90% of the 231 founders with ≥ 2
carriers of the **minor** allele (`passes` in `sv_event_catalog.csv`, the count printed where it is used; since 2026-10-10 -- until
then ≥ 2 non-Col-0 carriers, which on the arch3 event set let in 21 events whose minor allele had 0 or 1 carriers). *Spectra*: called in ≥ 90% and segregating
(singletons included). *Descriptions of SV content* (`sv_insertion_cargo_repeatmasker.ipynb`): every event, no
frequency or call-rate filter; filter on `call_rate` downstream where needed.""",

"burden": """**Burden and the model.**

- **Fitness** of a founder in a garden: `y = log((h0 + Δh + ε) / (h0 + ε))`, ε = 1e-5, where h0 is the founder's
  share of the seed mix and h0 + Δh its relative abundance in the garden's last generation (founder deconvolution of
  the pool allele frequencies; `founder_site_dh.npz`). One row per founder × garden: 231 × 30 = 6,930 rows on arch3v2
  (site 33 excluded; 231 × 31 = 7,161 on arch3).
- **Burden** of a class: per founder, events of the class whose **minor allele** it carries / events of the class it
  is called at, insertions and deletions pooled within the class; z-scored across the 231 founders. The minor allele
  is the one at frequency ≤ 0.5 among the event's called founders (the non-Col-0 allele if its frequency is ≤ 0.5,
  else Col-0's; ties → non-Col-0), so the burden does not depend on which allele Col-0 carries. The SNP coding
  burden (`snp_CDS`) counts minor alleles the same way. Builds: burden model 1 by `_sv_burden_build.py` (`COUNT=minor`); burden
  models 2 and 3 and every variant (LTR / ONSEN, frequency, size, continuous, frame) by `_sv_burden_class_build.py --loc6`
  from one founder × event matrix of minor-allele carriers (`_sv_event_carriers.py` → `sv_event_carriers.npz`), the class
  table (`sv_event_classes.csv`) and the catalogue's `context`, each checked to add up to burden model 2's burdens; fits tagged `_minor`.
- **Which events**: those called in ≥ 90% of founders with ≥ 2 minor-allele carriers (*Which events enter*).
- **Model** (`_sv_burden_pooled_models.R`, `lme4qtl::relmatLmer`): y ~ each burden + its interaction with the garden's
  mean annual temperature (`bio1c`, centred) + `snp_CDS` + `cactus` (assembly route) + `obio1c + obio1c:bio1c` (founder
  origin climate and local adaptation), random effects: garden, kinship (SNP GRM), a garden slope for `obio1c` and for
  every burden. Burden main effects are read at a garden of average temperature.
- **Scale**: "% fitness per carried event" = coefficient × 100 / (SD of the burden rate × median number of events of
  the class a founder is called at), i.e. the effect of carrying the minor allele of one more event.
- **Tests**: Wald p for main effects; for each interaction a likelihood-ratio test (ML fit with that one interaction
  dropped, 1 df); significance at p < 0.05, no correction across the handful of terms. The fits are singular (some garden slopes at
  the variance boundary), so interaction p-values are provisional unless a permutation null is shown.""",
"burden_count": """**Burden and the model.**

- **Fitness** of a founder in a garden: `y = log((h0 + Δh + ε) / (h0 + ε))`, ε = 1e-5, where h0 is the founder's
  share of the seed mix and h0 + Δh its relative abundance in the garden's last generation (founder deconvolution of
  the pool allele frequencies; `founder_site_dh.npz`). One row per founder × garden: 231 × 30 = 6,930 rows on arch3v2
  (site 33 excluded; 231 × 31 = 7,161 on arch3).
- **Burden** of a class: per founder, the **number** of events of the class whose **minor allele** it carries (a count;
  the reported measure since 2026-10-09; the retired rate version divided by the events of the class the founder is
  called at), insertions and deletions pooled within the class; z-scored across the 231 founders. The minor allele
  is the one at frequency ≤ 0.5 among the event's called founders (the non-Col-0 allele if its frequency is ≤ 0.5,
  else Col-0's; ties → non-Col-0), so the burden does not depend on which allele Col-0 carries. The SNP coding
  burden (`snp_CDS`) counts minor alleles the same way but stays a rate (minor alleles carried / SNPs called). Builds: burden model 1 by `_sv_burden_build.py` (`COUNT=minor`); burden
  models 2 and 3 and every variant (LTR / ONSEN, frequency, size, continuous, frame) by `_sv_burden_class_build.py --loc6`
  from one founder × event matrix of minor-allele carriers (`_sv_event_carriers.py` → `sv_event_carriers.npz`), the class
  table (`sv_event_classes.csv`) and the catalogue's `context`, each checked to add up to burden model 2's burdens; fits tagged `_count` and `_minor` (`BURDEN_MODE=count`).
- **Which events**: those called in ≥ 90% of founders with ≥ 2 minor-allele carriers (*Which events enter*).
- **Model** (`_sv_burden_pooled_models.R`, `lme4qtl::relmatLmer`): y ~ each burden + its interaction with the garden's
  mean annual temperature (`bio1c`, centred) + `snp_CDS` + `cactus` (assembly route) + `obio1c + obio1c:bio1c` (founder
  origin climate and local adaptation), random effects: garden, kinship (SNP GRM), a garden slope for `obio1c` and for
  every burden. Burden main effects are read at a garden of average temperature.
- **Scale**: "% fitness per carried event" = coefficient × 100 / SD of the count, i.e. the effect of carrying the minor
  allele of one more event.
- **Tests**: Wald p for main effects; for each interaction a likelihood-ratio test (ML fit with that one interaction
  dropped, 1 df); significance at p < 0.05, no correction across the handful of terms. The fits are singular (some garden slopes at
  the variance boundary), so interaction p-values are provisional unless a permutation null is shown (count fits: 1,000 garden-temperature
  permutations for burden models 1, 2 and 3 and the coding-vs-rest model; main effects of models 1–3 also by a
  Freedman-Lane permutation, `_sv_burden_main_perm_count.py`).""",
}

ORDER = ["frame", "unit", "pa", "region", "content", "sizeframe", "freq", "filter", "burden"]


def definitions(*keys):
    """Markdown for the "Definitions" cell: the listed sections, in the canonical order. Under BURDEN_MODE=count the
    burden section is the count one (`burden_count`)."""
    import os
    keys = [k for k in ORDER if k in keys]
    if os.environ.get("BURDEN_MODE", "rate") == "count":
        keys = ["burden_count" if k == "burden" else k for k in keys]
    assert keys, "no section selected"
    return "## Definitions\n\nHow every quantity in this notebook is defined (shared across the SV notebooks: " \
           "`r1_sv_negative_selection/_nb_definitions.py`).\n\n" + "\n\n".join(SECTIONS[k] for k in keys)
