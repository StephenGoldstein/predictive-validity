"""Which proteins get drugged, whether their kind predicts what becomes of a program, and which disease genes become
drug targets.

    python -m report.druggability

Reads preclin.protein_class (pipeline.protein_class), gnomAD constraint (public.gene_constraint), preclin.cancer_driver,
preclin.gene_disease_mechanism (pipeline.targets mechanism), the primary targets of every program
(preclin.moiety_target), the Phase 2 cohort of report/output/section1 phase_cohort_rows.csv, the traced stops of
report/output/stop_causes programs.csv with their failure modes (report.engaged_modes), and the distinct diseases of
report.gene_discovery. Writes report/output/druggability/: genes.csv (each protein-coding gene's family, location and
LOEUF band, DALYs, whether it causes disease and how, and whether it is a drug target), programs.csv (each Phase 2
program's fate and target), diseases.csv, burden.csv (every distinct disease with a burden placed: class, tried, DALYs), numbers.json, the figure and the mechanism figure (PNG, SVG, PDF, values).

(a) How over- or under-represented each kind of gene (AXES: family, location, pocket, disorder, expression, burden,
how its disease-causing variants act, mutation tolerance) is among the targets of drug programs, against among the
genes that cause disease (Mendelian disease genes and IntOGen cancer drivers, preclin.cancer_driver): the ratio of the
two shares, each among the genes with a level on that axis. (b) What became of every program that entered Phase 2 in
the Section 1 window (approved, stopped by cause, or still running), for all programs and by the kind of its target. A
program's target is labelled by how the gene's variants act in the diseases they cause, which need not be the disease
the program is for. numbers.json also holds the Mendelian diseases with one known gene tried and approved
by mechanism. The mechanism figure: the share of the Mendelian diseases with their gene found that a drug program,
and an FDA-approved drug, has reached (the disease or a subtype), by how the disease's genes act (disease_mechanism),
with Wilson 95% intervals. diseases.csv also holds what a drug must do in each disease (disease_need: block, restore
inside the cell, replace a secreted protein, or not established).
Family and location are read
from UniProt alone, and LOEUF from population variation, never from whether a drug exists.
"""
from __future__ import annotations

import json
import os
import urllib.request
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from pipeline.disease_burden import causes
from pipeline.disease_genetics import DESCENDANTS_SQL
from pipeline.gene_discovery import CLASSES, PAIRS_SQL
from report import frame
from report import style as journal
from pipeline.stops import keys
from report.disease_burden import dalys_of, distinct_of, distinct_terms
from report.engaged_modes import engaged_modes
from report.figures import styled
from report.gene_discovery import GENE_FOUND, table, wilson

OUT = os.path.join(frame.REPO, "report", "output", "druggability")
# WHO Global Health Estimates 2023, DALYs by cause and World Bank income group (both sexes, all ages, 2023), the
# causes of pipeline.disease_burden GHE_FILE: from daly_wbincome_2026-09-30.xlsx (sheets LI, LMI, UMI, HI 2023,
# column "Both sexes, Total (all ages)"), downloaded 2026-12-13; each income group sums to its all-cause DALYs
INCOME_FILE = os.path.join(frame.REPO, "pipeline", "data", "ghe2023_daly_income.csv")
# Orphanet's prevalence estimates (Orphadata product 9), every estimate that gives a prevalence class
ORPHA_PREV_URL = "https://www.orphadata.com/data/xml/en_product9_prev.xml"
# Orphanet prevalence classes, rarest first; an estimate that counts cases or families (CASE_TYPES) is the rarest
PREVALENCE = ["<1 / 1 000 000", "1-9 / 1 000 000", "1-9 / 100 000", "1-5 / 10 000", "6-9 / 10 000", ">1 / 1000"]
# Which of a disorder's estimates to take: point prevalence before birth prevalence, incidence and the rest, and
# worldwide before European before any other region
PREVALENCE_TYPES = ["Point prevalence", "Prevalence at birth", "Annual incidence", "Lifetime Prevalence"]
CASE_TYPES = ("Case(s)", "Family(ies)")
ORPHA_XREFS_SQL = """SELECT term_id AS mondo_id, xref_id FROM preclin.ontology_xref
                     WHERE ontology = 'MONDO' AND equivalent AND xref_id LIKE 'Orphanet:%%'"""
FIRST_INDUSTRY_SQL = """SELECT mondo_id, min(first_industry_start) AS first_industry FROM preclin.dev_program
                        WHERE mondo_id IS NOT NULL AND first_industry_start IS NOT NULL GROUP BY 1"""
STOPS = os.path.join(frame.REPO, "report", "output", "stop_causes", "programs.csv")
COHORT = os.path.join(frame.REPO, "report", "output", "section1", "phase_cohort_rows.csv")
CLASS_SQL = """SELECT symbol, ensembl_id, family, location, pocket_score, disordered_fraction, max_ntpm,
                      tissue_specificity FROM preclin.protein_class"""
# gnomAD v4.1 LOEUF of each gene: how far it tolerates damaging (loss-of-function) variants in people
CONSTRAINT_SQL = """SELECT t.ensembl_id, min(g.loeuf) AS loeuf FROM public.gene_constraint g
                    JOIN public.targets t ON t.id = g.target_id
                    WHERE t.ensembl_id IS NOT NULL AND g.loeuf IS NOT NULL GROUP BY 1"""
PROGRAM_SQL = "SELECT program_id, mondo_id FROM preclin.dev_program"
DRIVER_SQL = "SELECT symbol, role AS driver_role, max_sample_share FROM preclin.cancer_driver"
# A cancer driver's role as a mechanism of its disease-causing mutations
DRIVER_MECHANISM = {"activating": "gain_of_function", "loss_of_function": "loss_of_function"}
APPROVED_MOIETIES_SQL = """SELECT DISTINCT p.moiety_id FROM preclin.dev_program p
                           JOIN preclin.dev_program_approval a USING (program_id) WHERE a.approved = 'yes'"""
TARGETS_SQL = """SELECT DISTINCT mt.moiety_id, t.ensembl_id FROM preclin.moiety_target mt
                 JOIN preclin.moiety m USING (moiety_id) JOIN public.targets t ON t.id = mt.target_id
                 WHERE mt.is_primary AND m.target_kind = 'human_protein'"""
PROGRAM_MOIETIES_SQL = "SELECT DISTINCT moiety_id FROM preclin.dev_program"
MECHANISM_SQL = "SELECT ensembl_id, mondo_id, risk_mechanism FROM preclin.gene_disease_mechanism"
HGNC_SQL = "SELECT symbol, ensembl_id FROM preclin.hgnc_gene WHERE ensembl_id IS NOT NULL"
# Gene2Phenotype's curated molecular mechanism of each gene-disease pair, the external check on the LLM's labels
G2P_URL = "https://www.ebi.ac.uk/gene2phenotype/api/panel/all/download/"
G2P = os.path.join(frame.REPO, ".cache", "g2p", "g2p_all.csv")
G2P_MECHANISMS = {"loss of function": "loss_of_function", "gain of function": "gain_of_function",
                  "dominant negative": "dominant_negative"}
FAMILIES = {"gpcr": "GPCR", "ion_channel": "Ion channel", "nuclear_receptor": "Nuclear receptor", "kinase": "Kinase",
            "enzyme": "Other enzyme", "transporter": "Transporter", "receptor": "Other receptor",
            "ligand": "Hormone, cytokine, growth factor", "transcription_factor": "Transcription factor",
            "other": "Scaffold, structural, other"}
LOCATIONS = {"cell_surface": "Cell surface", "secreted": "Secreted", "intracellular": "Inside the cell"}
# LOEUF bands, most to least constrained: (upper bound, key, label); 0.6 is gnomAD's threshold for intolerance
CONSTRAINT_BANDS = [(0.35, "strong", "Strongly constrained (< 0.35)"),
                    (0.6, "constrained", "Constrained (0.35-0.6)"), (1.0, "weak", "Weakly constrained (0.6-1)"),
                    (float("inf"), "tolerant", "Tolerant (1 or more)")]
CONSTRAINTS = {k: lab for _, k, lab in CONSTRAINT_BANDS}
# The attributes of a target shown down panels a and b: (heading, column, levels)
# Bands of a gene's properties: (upper bound, key, label), each band below its bound
POCKET_BANDS = [(0.5, "no_pocket", "No druggable pocket (< 0.5)"), (0.8, "druggable", "Druggable pocket (0.5-0.8)"),
                (float("inf"), "strong", "Highly druggable (0.8 or more)")]
DISORDER_BANDS = [(0.1, "ordered", "Under 10% disordered"), (0.3, "partly", "10-30% disordered"),
                  (float("inf"), "disordered", "30% or more disordered")]
LEVEL_BANDS = [(10, "low", "Low (under 10 nTPM)"), (100, "medium", "Medium (10-100)"),
               (float("inf"), "high", "High (100 or more)")]
BREADTH = {"restricted": "In one or a few tissues", "enhanced": "Raised in some tissues",
           "broad": "Throughout the body", "absent": "Not detected"}
BREADTH_OF = {"tissue_enriched": "restricted", "group_enriched": "restricted", "tissue_enhanced": "enhanced",
              "low_specificity": "broad", "not_detected": "absent"}
BURDEN_BANDS = [(1e4, "under_10k", "Under 10,000 DALYs"), (1e5, "10k", "10,000-100,000"),
                (1e6, "100k", "100,000-1 million"), (float("inf"), "1m", "1 million or more")]
# The classes of a distinct disease whose burden its Mendelian genes carry: a Mendelian form that folds into a common
# disease (SCNN1A into COPD, LRRK2 into Parkinson's disease) would otherwise carry that disease's whole burden
INHERITED = ("monogenic", "mendelian_heterogeneous", "mendelian_gene_unknown", "chromosomal")
labels = lambda bands: {k: lab for _, k, lab in bands}
# How a disease gene's disease-causing mutations act (genes() mechanism)
GENE_MECHANISMS = {"gain_of_function": "Gain of function", "dominant_negative": "Dominant negative",
                   "loss_of_function": "Loss of function", "mixed": "Acts both ways"}
AXES = [("Protein family", "family", FAMILIES), ("Location", "location", LOCATIONS),
        ("Binding pocket (AlphaFold)", "pocket", labels(POCKET_BANDS)),
        ("Disorder (AlphaFold)", "disorder", labels(DISORDER_BANDS)),
        ("Expression level (highest tissue)", "level", labels(LEVEL_BANDS)),
        ("Expression across tissues", "breadth", BREADTH),
        ("Burden (Mendelian genes)", "burden", labels(BURDEN_BANDS)),
        ("How the gene's variants act", "mechanism", GENE_MECHANISMS),
        ("Mutation tolerance (LOEUF)", "constraint", CONSTRAINTS)]
# What became of a program that entered Phase 2, in the order and colours of panel b; a stop's cause as Fig. 1 shows it
FATES = {"approved": ("Approved", journal.GREEN),
         "not_causal": ("Stopped, target never validated", journal.EFFICACY[0]),
         "efficacy": ("Stopped, other efficacy", journal.EFFICACY[2]),
         "safety": ("Stopped, safety", journal.CAUSES["safety"]),
         "business": ("Stopped, sponsor decision", journal.CAUSES["sponsor_decision"]),
         "operational": ("Stopped, operational or unknown", journal.CAUSES["operational"]),
         "running": ("Still running or unresolved", journal.LIGHT)}
SHOWN_FATE = {"efficacy": "efficacy", "safety": "safety", "sponsor_decision": "business",
              "positive_not_advanced": "business", "operational": "operational", "unknown": "operational"}
# A disease's mechanism from its genes' (pipeline.targets mechanism), the order of panel c
MECHANISMS = {"gain_of_function": "Gain of function", "dominant_negative": "Dominant negative",
              "loss_of_function": "Loss of function", "mixed": "Gene acts both ways",
              "unknown": "Not established"}
def disease_mechanism(ms: set[str]) -> str:
    """One disease's mechanism from those of its genes: the one they share; dominant negative when some genes act so
    and none gains function; mixed when some lose and others gain function (or one acts both ways); unknown when no
    gene's is established."""
    ms = ms - {"unknown", "none"}
    if not ms:
        return "unknown"
    if "mixed" in ms or {"loss_of_function", "gain_of_function"} <= ms:
        return "mixed"
    if "gain_of_function" in ms:
        return "gain_of_function"
    return "dominant_negative" if "dominant_negative" in ms else "loss_of_function"


def band(value: float, bands=CONSTRAINT_BANDS) -> str:
    return "unknown" if pd.isna(value) else next(k for top, k, _ in bands if value < top)


def gene_dalys(pairs: pd.DataFrame) -> pd.Series:
    """Each Mendelian disease gene's DALYs: the summed burden (report.disease_burden: its GHE cause's DALYs times the
    disease's share) of the distinct diseases its diseases fold into (distinct_of), each counted once and only when its
    own class is INHERITED; missing for a gene none of whose diseases has a burden placed."""
    t = distinct_terms()
    dalys = dalys_of(t, causes())
    to = distinct_of(set(pairs.mondo_id), set(t.mondo_id), frame.query(DESCENDANTS_SQL))
    inherited = set(t[t.genetics.isin(INHERITED)].mondo_id)
    q = pairs.assign(distinct=pairs.mondo_id.map(to))
    q = q[q.distinct.isin(inherited)].drop_duplicates(["symbol", "distinct"])
    return q.assign(dalys=q.distinct.map(dalys)).groupby("symbol").dalys.sum(min_count=1)


def genes() -> pd.DataFrame:
    """Every protein-coding gene with its family, location, LOEUF and its band (unknown without one); whether it causes
    disease (a Mendelian disease with its gene found, or a cancer as an IntOGen driver) and how its disease-causing
    mutations act (disease_mechanism over its Mendelian diseases and its driver role, an oncogene counting as gain of
    function and a tumour suppressor as loss; empty when it causes none or none is established); and whether it is a
    primary target of any drug program, and of a drug approved for any of its programs' diseases. A Mendelian gene
    carries the DALYs of its diseases (gene_dalys) and their band; a cancer driver that causes no Mendelian disease has
    none, since a cancer's burden is not its drivers' to split."""
    g = frame.query(CLASS_SQL).merge(frame.query(CONSTRAINT_SQL), on="ensembl_id", how="left")
    g = g.merge(frame.query(DRIVER_SQL), on="symbol", how="left")
    pairs = frame.query(PAIRS_SQL, (list(CLASSES),)).merge(frame.query(HGNC_SQL), on="symbol")
    mech = pairs.merge(frame.query(MECHANISM_SQL), on=["ensembl_id", "mondo_id"], how="left")
    by = mech.groupby("symbol").risk_mechanism.agg(lambda s: disease_mechanism(set(s.dropna())))
    targets = frame.query(TARGETS_SQL)
    of = lambda sql: set(targets[targets.moiety_id.isin(frame.query(sql).moiety_id)].ensembl_id)
    g = g.assign(dalys=g.symbol.map(gene_dalys(pairs)))
    g = g.assign(burden=g.dalys.map(lambda v: band(v, BURDEN_BANDS)), constraint=g.loeuf.map(band),
                 pocket=g.pocket_score.map(lambda v: band(v, POCKET_BANDS)),
                 disorder=g.disordered_fraction.map(lambda v: band(v, DISORDER_BANDS)),
                 level=g.max_ntpm.map(lambda v: band(v, LEVEL_BANDS)),
                 breadth=g.tissue_specificity.map(BREADTH_OF).fillna("unknown"), all=True,
                 mendelian=g.symbol.isin(pairs.symbol),
                 mendelian_mechanism=g.symbol.map(by), driver=g.driver_role.notna(),
                 target=g.ensembl_id.isin(of(PROGRAM_MOIETIES_SQL)),
                 approved_target=g.ensembl_id.isin(of(APPROVED_MOIETIES_SQL)))
    acts = [{m for m in (mm, DRIVER_MECHANISM.get(r)) if isinstance(m, str)}
            for mm, r in zip(g.mendelian_mechanism, g.driver_role)]
    return g.assign(disease_gene=g.mendelian | g.driver,
                    mechanism=[disease_mechanism(a) if a else "unknown" for a in acts])


def programs(g: pd.DataFrame) -> pd.DataFrame:
    """Every program of a disease that entered Phase 2 in the Section 1 window (report.section1 phase_cohort_rows) with
    what became of it (FATES): approved for the disease; else stopped in Phase 3, or in Phase 2, with the cause Fig. 1
    shows (report.stop_causes; an engaged-without-benefit efficacy stop whose target turned out not to cause the
    disease is not_causal, report.engaged_modes); else still running or unresolved. Each carries the family, location
    and constraint band of its drug's primary targets: the one they share, multiple when they differ, none when the
    drug has no human protein target."""
    r = pd.read_csv(COHORT)
    r = r.merge(frame.query(PROGRAM_SQL), on="program_id")
    p2 = r[r.phase.eq(2) & r.mondo_id.notna()]
    st = pd.read_csv(STOPS)
    st = st[st.shown.notna()]
    mode = engaged_modes().set_index("key")["mode"]
    not_causal = st.shown.eq("efficacy") & st.subcause.eq("engaged_no_benefit") & st.key.map(mode).eq("not_causal")
    cause = pd.Series([("not_causal" if nc else SHOWN_FATE[c]) for c, nc in zip(st.shown, not_causal)],
                      index=st.key)
    k2 = keys(p2.assign(phase=2))
    k3 = keys(p2.assign(phase=3))
    fate = []
    for approved, event2, key2, key3 in zip(p2.approval_date.notna(), p2.event, k2, k3):
        if approved:
            fate.append("approved")
        elif key3 in cause.index:
            fate.append(cause[key3])
        elif event2 == "suspended" and key2 in cause.index:
            fate.append(cause[key2])
        else:
            fate.append("running")
    p2 = p2.assign(fate=fate)
    cols = [col for _, col, _ in AXES]
    of = frame.query(TARGETS_SQL).merge(g[["ensembl_id", *cols]], on="ensembl_id")
    one = lambda s: s.iat[0] if s.nunique() == 1 else "multiple"
    by = of.groupby("moiety_id")[cols].agg(one)
    for col in cols:
        p2[col] = p2.moiety_id.map(by[col]).fillna("none")
    return p2[["program_id", "moiety_id", "mondo_id", "bio_area", "entry", "fate", *cols]]


def disease_need(mechanism: str, secreted: bool) -> str:
    """What a drug must do in a disease: block when its genes gain function or act dominant negative, replace
    from outside when they lose function and every such gene's protein is secreted, restore inside the cell when they
    lose function otherwise, and unknown when the mechanism is mixed or not established."""
    if mechanism in ("gain_of_function", "dominant_negative"):
        return "block"
    if mechanism == "loss_of_function":
        return "replace" if secreted else "restore"
    return "unknown"


def orphanet_prevalence(xml: str) -> pd.DataFrame:
    """Each Orphanet disorder's prevalence class (PREVALENCE) from its estimates, the first by PREVALENCE_TYPES, with
    counts of cases or families after them, and then worldwide, European, other: xref_id (Orphanet:<code>),
    prevalence."""
    rows = []
    for d in ET.fromstring(xml).iter("Disorder"):
        best = None
        for p in d.iter("Prevalence"):
            kind = p.findtext("PrevalenceType/Name")
            cls = PREVALENCE[0] if kind in CASE_TYPES else p.findtext("PrevalenceClass/Name")
            if cls not in PREVALENCE:
                continue
            geo = p.findtext("PrevalenceContinent/Name")
            key = (PREVALENCE_TYPES.index(kind) if kind in PREVALENCE_TYPES else len(PREVALENCE_TYPES),
                   0 if geo == "Worldwide" else 1 if geo == "Europe" else 2)
            if best is None or key < best[0]:
                best = (key, cls)
        if best:
            rows.append({"xref_id": f"Orphanet:{d.findtext('OrphaCode')}", "prevalence": best[1]})
    return pd.DataFrame(rows, columns=["xref_id", "prevalence"])


def burden(tb: pd.DataFrame) -> pd.DataFrame:
    """Every distinct disease placed under a GHE cause (report.disease_burden distinct_terms, dalys_of) with its class,
    whether a drug program (tried), an industry-sponsored one (industry, from report.gene_discovery table tb) and an
    approved drug have reached it, its DALYs and the share of its cause's DALYs that fall in high-income countries
    (INCOME_FILE; a disease takes its cause's share), the Orphanet prevalence class of the disease itself
    (orphanet_prevalence over equivalent MONDO cross-references; the most common class when several map) and the year
    of its first industry trial (the disease or a narrower term under it)."""
    t = distinct_terms()
    c = causes()
    dalys = dalys_of(t, c)
    t = t[t.mondo_id.isin(dalys.index)]
    inc = c.merge(pd.read_csv(INCOME_FILE), on="code")
    high = inc.set_index("code").pipe(lambda x: x.high / x.dalys)
    with urllib.request.urlopen(ORPHA_PREV_URL, timeout=300) as r:
        prev = orphanet_prevalence(r.read())
    m = prev.merge(frame.query(ORPHA_XREFS_SQL), on="xref_id")
    m = m[m.mondo_id.isin(t.mondo_id)].assign(rank=lambda x: x.prevalence.map(PREVALENCE.index))
    prevalence = m.sort_values("rank").drop_duplicates("mondo_id", keep="last").set_index("mondo_id").prevalence
    f = frame.query(FIRST_INDUSTRY_SQL)
    to = distinct_of(set(f.mondo_id), set(t.mondo_id), frame.query(DESCENDANTS_SQL))
    first = pd.to_datetime(f.assign(d=f.mondo_id.map(to)).dropna(subset=["d"]).groupby("d").first_industry.min()).dt.year
    out = t[["mondo_id", "genetics", "tried", "approved"]].assign(
        industry=t.mondo_id.map(tb.set_index("mondo_id").industry).fillna(False).astype(bool),
        dalys=t.mondo_id.map(dalys), high_share=t.code.map(high), prevalence=t.mondo_id.map(prevalence),
        first_industry=t.mondo_id.map(first))
    return out


def market(b: pd.DataFrame) -> dict:
    """How whether a disease was tried follows its market (burden(): every distinct disease with a burden placed): the
    odds ratio of a drug program per tenfold rise in the high-income share of its burden at the same global burden
    (logistic, log10 DALYs and log10 high-income share), pooled and within each class with at least 20 tried; the share
    tried by Orphanet prevalence class, and the odds ratio for a known causal gene at the same class; and, by the
    period of a disease's first industry trial from 2008, the share carrying under 10,000 DALYs and with a known gene."""
    x = b.assign(y=b.tried.astype(int), lg=np.log10(b.dalys + 1), lshare=np.log10(b.high_share.clip(1e-4)))

    def ratio(m) -> list[float]:
        lo, hi = np.exp(m.conf_int().loc["lshare"])
        return [float(np.exp(m.params.lshare)), float(lo), float(hi)]
    out = {"high_income_or": ratio(smf.logit("y ~ lg + lshare", x).fit(disp=0)),
           "high_income_or_by_class": {g: ratio(smf.logit("y ~ lg + lshare", s).fit(disp=0))
                                       for g, s in x.groupby("genetics") if s.y.sum() >= 20},
           "median_high_share": float(x.high_share.median())}
    p = x.dropna(subset=["prevalence"]).assign(known=lambda d: d.genetics.isin(GENE_FOUND).astype(int))
    out["by_prevalence"] = {k: {"diseases": int(len(s)), "tried": float(s.y.mean())}
                            for k, s in p.groupby("prevalence")}
    m = smf.logit("y ~ C(prevalence) + known", p).fit(disp=0)
    lo, hi = np.exp(m.conf_int().loc["known"])
    out["known_gene_or_at_prevalence"] = [float(np.exp(m.params.known)), float(lo), float(hi)]
    f = x[x.first_industry.between(2008, 2023)]
    out["first_industry_trend"] = {
        f"{a}-{a + 3}": {"diseases": int(len(s)), "under_10k": float(s.dalys.lt(1e4).mean()),
                         "known_gene": float(s.genetics.isin(GENE_FOUND).mean())}
        for a in (2008, 2012, 2016, 2020) for s in [f[f.first_industry.between(a, a + 3)]]}
    return out


def diseases(c: pd.DataFrame) -> pd.DataFrame:
    """The distinct Mendelian diseases with their gene found (report.gene_discovery table) with their curated genes,
    mechanism and what a drug must do (disease_need, from the location of its loss-of-function genes), each curated
    gene-disease pair counted for the distinct disease its disease folds into (distinct_of). A disease whose class
    says its gene is found but that has no gene in the curated lists has genes 0."""
    pairs = frame.query(PAIRS_SQL, (list(CLASSES),))
    mech = pairs.merge(frame.query(HGNC_SQL), on="symbol").merge(frame.query(MECHANISM_SQL),
                                                                  on=["ensembl_id", "mondo_id"])
    mech = mech.merge(frame.query(CLASS_SQL)[["ensembl_id", "location"]], on="ensembl_id", how="left")
    to = distinct_of(set(pairs.mondo_id), set(c.mondo_id), frame.query(DESCENDANTS_SQL))
    pairs, mech = pairs.assign(disease=pairs.mondo_id.map(to)), mech.assign(disease=mech.mondo_id.map(to))
    by = mech.groupby("disease").risk_mechanism.agg(lambda s: disease_mechanism(set(s)))
    lost = mech[mech.risk_mechanism.eq("loss_of_function")]
    secreted = lost.groupby("disease").location.agg(lambda s: bool(s.eq("secreted").all()))
    d = c[c["class"].isin(GENE_FOUND)]
    d = d.assign(genes=d.mondo_id.map(pairs.groupby("disease").symbol.nunique()).fillna(0).astype(int),
                 mechanism=d.mondo_id.map(by).fillna("unknown"))
    return d.assign(need=[disease_need(m, bool(secreted.get(i, False))) for i, m in zip(d.mondo_id, d.mechanism)])


def g2p_agreement() -> dict:
    """How often the LLM's mechanism of a Mendelian gene-disease pair matches Gene2Phenotype's, over the pairs where
    both state one (G2P_MECHANISMS; G2P downloaded once into .cache/g2p)."""
    if not os.path.exists(G2P):
        os.makedirs(os.path.dirname(G2P), exist_ok=True)
        urllib.request.urlretrieve(G2P_URL, G2P)
    g = pd.read_csv(G2P)
    g = g[g["molecular mechanism"].isin(G2P_MECHANISMS) & g["confidence"].isin(["definitive", "strong", "moderate"])]
    g = g.assign(symbol=g["gene symbol"], mondo_id=g["disease MONDO"],
                 g2p=g["molecular mechanism"].map(G2P_MECHANISMS))[["symbol", "mondo_id", "g2p"]].drop_duplicates()
    pairs = frame.query(PAIRS_SQL, (list(CLASSES),)).merge(frame.query(HGNC_SQL), on="symbol")
    m = pairs.merge(frame.query(MECHANISM_SQL), on=["ensembl_id", "mondo_id"]).merge(g, on=["symbol", "mondo_id"])
    m = m[m.risk_mechanism.isin(list(G2P_MECHANISMS.values()))]
    return {"pairs": len(m), "agree": float(m.risk_mechanism.eq(m.g2p).mean()) if len(m) else None,
            "crosstab": pd.crosstab(m.g2p, m.risk_mechanism).to_dict()}


SEED = 20261211
N_BOOT = 1000
# The kinds of target whose not-causal stops are compared with every other kind within disease areas: (column, level)
WITHIN_AREA = [("location", "secreted"), ("location", "cell_surface"), ("family", "ligand"), ("family", "gpcr"),
               ("constraint", "strong")]


def area_ratio(s: pd.DataFrame, picked: np.ndarray) -> float:
    """Mantel-Haenszel risk ratio of a not-causal stop for programs on the picked kind of target against every other
    program with a known target of that axis, stratified by disease area."""
    num = den = 0.0
    for _, x in s.assign(picked=picked).groupby("bio_area"):
        a, b = x[x.picked], x[~x.picked]
        if len(a) and len(b):
            num += a.not_causal.sum() * len(b) / len(x)
            den += b.not_causal.sum() * len(a) / len(x)
    return num / den if den else float("nan")


def within_area(s: pd.DataFrame, rng: np.random.Generator) -> dict:
    """For each of WITHIN_AREA, the share of its programs stopped because the target was not causal, the share of the
    others, and the risk ratio within disease areas (area_ratio) with a 95% interval from resampling drugs, since the
    programs of one drug are not independent."""
    out = {}
    for col, level in WITHIN_AREA:
        x = s[~s[col].isin(["none", "multiple", "unknown"])].assign(not_causal=lambda d: d.fate.eq("not_causal"))
        x = x.reset_index(drop=True)
        rows = x.groupby("moiety_id").indices
        drugs = np.array(list(rows))
        boot = []
        for _ in range(N_BOOT):
            idx = np.concatenate([rows[m] for m in rng.choice(drugs, len(drugs))])
            b = x.iloc[idx]
            boot.append(area_ratio(b, b[col].eq(level).to_numpy()))
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        picked = x[col].eq(level)
        out[f"{col}:{level}"] = {"programs": int(picked.sum()), "not_causal": float(x[picked].not_causal.mean()),
                                 "others": int((~picked).sum()),
                                 "others_not_causal": float(x[~picked].not_causal.mean()),
                                 "rr_within_area": area_ratio(x, picked.to_numpy()), "lo": float(lo), "hi": float(hi)}
    return out


def rows(axes=AXES) -> list[tuple[float, str | None, str | None, str]]:
    """(y, column, level, label) down the shared rows of panels a and b: every program first (column None, level
    "all"), then each of axes under its heading (level None)."""
    out, y = [(0.0, None, "all", "All programs")], -1.4
    for heading, col, names in axes:
        out.append((y, col, None, heading))
        y -= 1
        for k, lab in names.items():
            out.append((y, col, k, lab))
            y -= 1
        y -= 0.4
    return out


def label_rows(ax, layout) -> None:
    ax.set_yticks([y for y, _, _, _ in layout], [lab for _, _, _, lab in layout])
    for t, (_, _, k, _) in zip(ax.get_yticklabels(), layout):
        if k in (None, "all"):
            t.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


@styled
def figure(g: pd.DataFrame, s: pd.DataFrame, stem: str = os.path.join(OUT, "figure"), axes=AXES,
           depth: float = journal.MAX_HEIGHT) -> None:
    """(a) and (b) of the module docstring on shared rows for the kinds of gene in axes, from genes() and programs()
    or their saved CSVs, drawn depth inches deep and written to stem."""
    fig = plt.figure(figsize=(journal.DOUBLE, depth))
    foot = 0.12 * journal.MAX_HEIGHT / depth  # the axis title and legend below the rows keep their depth
    a = fig.add_axes((0.22, foot, 0.28, 0.99 - foot))
    b = fig.add_axes((0.54, foot, 0.38, 0.99 - foot), sharey=a)
    for x, y, letter in ((0.005, 0.997, "a"), (0.52, 0.997, "b")):
        fig.text(x, y, letter, fontsize=journal.PANEL, fontweight="bold", va="top")
    layout = rows(axes)
    values = []

    # (a) how over- or under-represented each kind of protein is among drug targets, against among the genes that
    # cause disease: the ratio of the two shares, on a log scale, with a 95% interval on the log ratio
    for y, col, k, _ in layout:
        if col is None or k is None:
            continue
        # shares among the genes with a level on this axis (a gene without a LOEUF has no band)
        t, dz = (g[g[gk] & g[col].ne("unknown")] for gk in ("target", "disease_gene"))
        k1, n1, k0, n0 = int(t[col].eq(k).sum()), len(t), int(dz[col].eq(k).sum()), len(dz)
        if not (k1 and k0):
            continue
        ratio = (k1 / n1) / (k0 / n0)
        se = np.sqrt(1 / k1 - 1 / n1 + 1 / k0 - 1 / n0)
        lo, hi = ratio * np.exp(-1.96 * se), ratio * np.exp(1.96 * se)
        a.barh(y, np.log2(ratio), height=0.7, color=journal.INK if ratio > 1 else journal.NEUTRAL, linewidth=0)
        a.plot([np.log2(lo), np.log2(hi)], [y, y], color=journal.INK, linewidth=0.5)
        a.text(np.log2(hi) + 0.12 if ratio > 1 else np.log2(lo) - 0.12, y, f"{ratio:.1f}\u00d7", va="center",
               ha="left" if ratio > 1 else "right", fontsize=journal.FLOOR)
        values.append({"panel": "a", "axis": col, "level": k, "targets": k1, "of_targets": n1, "disease_genes": k0,
                       "of_disease_genes": n0, "ratio": ratio, "lo": lo, "hi": hi})
    a.axvline(0, color=journal.INK, linewidth=0.5)
    a.set_xlim(-2.9, 3.7)
    a.set_xticks([-2, -1, 0, 1, 2, 3], ["\u00bc\u00d7", "\u00bd\u00d7", "1\u00d7", "2\u00d7", "4\u00d7", "8\u00d7"])
    a.set_xlabel("Share among drug targets relative to\namong the genes that cause disease")
    a.text(-0.1, layout[0][0], "Under-picked", ha="right", va="center", fontsize=journal.FLOOR)
    a.text(0.1, layout[0][0], "Over-picked", ha="left", va="center", fontsize=journal.FLOOR)
    label_rows(a, layout)

    # (b) what became of every program that entered Phase 2, by the kind of its target
    for y, col, k, _ in layout:
        if k is None:
            continue
        x = s if col is None else s[s[col].eq(k)]
        left = 0.0
        for f, (flab, colour) in FATES.items():
            w = x.fate.eq(f).mean() * 100
            b.barh(y, w, left=left, height=0.7, color=colour, linewidth=0, label=flab if col is None else None)
            if w >= 7 and f in ("approved", "not_causal"):
                b.text(left + w / 2, y, f"{w:.0f}", ha="center", va="center", fontsize=journal.FLOOR, color="white")
            values.append({"panel": "b", "axis": col or "all", "level": k, "group": f, "programs": len(x),
                           "n": int(x.fate.eq(f).sum()), "share": w / 100})
            left += w
        b.text(101, y, f"{len(x):,}", va="center", fontsize=journal.FLOOR)
    b.set_xlim(0, 100)
    b.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    b.set_xlabel("Programs that entered Phase 2 in 2008-2019 (programs at right)")
    b.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.06), ncols=2, columnspacing=0.8, fontsize=journal.FLOOR,
             handlelength=1.0)
    b.tick_params(axis="y", labelleft=False, length=0)
    b.spines["left"].set_visible(False)
    a.set_ylim(layout[-1][0] - 0.6, layout[0][0] + 0.6)

    journal.save(fig, stem, pd.DataFrame(values))


@styled
def mechanism_figure(d: pd.DataFrame) -> None:
    """The share of the Mendelian diseases with their gene found that have a drug program, and an FDA-approved drug,
    for every such disease and by its mechanism (MECHANISMS order), with Wilson 95% intervals."""
    groups = [("all", "All", d)] + [(m, name, d[d.mechanism.eq(m)]) for m, name in MECHANISMS.items()]
    fig = plt.figure(figsize=(journal.SINGLE, 70 * journal.MM))
    ax = fig.add_axes((0.4, 0.17, 0.57, 0.8))
    rows = []
    for i, (m, name, x) in enumerate(groups):
        for j, (col, slab, colour) in enumerate([("tried", "Drug program", journal.SKY),
                                                 ("approved", "FDA-approved drug", journal.INK)]):
            k, n = int(x[col].sum()), len(x)
            lo, hi = wilson(k, n)
            y = -i + 0.2 - 0.4 * j
            ax.barh(y, k / n * 100, height=0.36, color=colour, linewidth=0, label=slab if i == 0 else None)
            ax.plot([lo * 100, hi * 100], [y, y], color=journal.INK, linewidth=0.5)
            ax.text(hi * 100 + 0.3, y, f"{k / n:.1%}", va="center", fontsize=journal.FLOOR)
            rows.append({"mechanism": m, "stage": col, "diseases": n, "reached": k})
    ax.set_yticks([-i for i in range(len(groups))], [f"{name} (n = {len(x):,})" for _, name, x in groups])
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xlim(0, 17)
    ax.set_xticks([0, 5, 10, 15], ["0%", "5%", "10%", "15%"])
    ax.set_xlabel("Share of Mendelian diseases with their gene found")
    ax.legend(loc="upper right", fontsize=journal.FLOOR, handlelength=1.0)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    journal.save(fig, os.path.join(OUT, "mechanism"), pd.DataFrame(rows))


# Modality groups of a drug (preclin.moiety modality); a small molecule whose action on a primary target is degrader
# (a PROTAC, a molecular glue, a selective oestrogen receptor degrader, an IAP antagonist) is a small-molecule degrader
MODALITY_GROUPS = {"small_molecule": "small_molecule", "monoclonal_antibody": "antibody",
                   "multispecific_antibody": "antibody", "antibody_drug_conjugate": "conjugate",
                   "radioligand": "conjugate", "protein": "protein", "peptide": "protein",
                   "sirna_rnai": "oligonucleotide", "antisense_oligonucleotide": "oligonucleotide",
                   "other_oligonucleotide": "oligonucleotide", "mrna": "oligonucleotide",
                   "gene_therapy": "gene_therapy", "car_t": "cell_therapy", "other_cell_therapy": "cell_therapy"}
MODALITIES = {"small_molecule": ("Small molecule", journal.INK), "degrader": ("Small-molecule degrader", journal.MID),
              "protein": ("Protein or peptide", journal.NEUTRAL), "antibody": ("Antibody", journal.BLUE),
              "conjugate": ("Antibody-drug conjugate or radioligand", journal.SKY),
              "cell_therapy": ("Cell therapy", journal.VERMILION), "gene_therapy": ("Gene therapy", journal.ORANGE),
              "oligonucleotide": ("Oligonucleotide", journal.GREEN), "other": ("Other", journal.LIGHT)}
DRUGS_SQL = """SELECT mt.moiety_id, t.ensembl_id, mt.action, m.modality, min(s.start_date) AS first_trial
               FROM preclin.moiety_target mt JOIN preclin.moiety m USING (moiety_id)
               JOIN public.targets t ON t.id = mt.target_id JOIN preclin.dev_program p USING (moiety_id)
               JOIN preclin.dev_program_trial dt USING (program_id) JOIN preclin.ctgov_study s USING (nct_id)
               WHERE mt.is_primary AND m.target_kind = 'human_protein' GROUP BY 1, 2, 3, 4"""
# The years of first trial whose drugs are fully registered: trials started in the latest year are still being added
# (436 drugs in 2025 against 568 to 632 in each of the four years before, at the 2026-11 snapshot)
TREND_YEARS = (2005, 2024)
LABEL_GAP = 1.8  # percentage points between the line labels of panel b
# The kinds of target followed over time in panel b of the modality figure: (label, selector, colour, line style).
# A protein with no druggable pocket on the cell surface or secreted is in reach of an antibody or a cell therapy;
# one inside the cell is in reach of neither.
TREND_KINDS = [("No pocket, inside the cell", lambda d: d.pocket.eq("no_pocket") & d.location.eq("intracellular"),
                journal.VERMILION, "-"),
               ("No pocket, surface or secreted",
                lambda d: d.pocket.eq("no_pocket") & d.location.isin(["cell_surface", "secreted"]), journal.SKY, "-"),
               ("Transcription factor", lambda d: d.family.eq("transcription_factor"), journal.ORANGE, "-"),
               ("Kinase", lambda d: d.family.eq("kinase"), journal.MID, "--"),
               ("GPCR", lambda d: d.family.eq("gpcr"), journal.INK, "--")]
# The kinds of target of panel a of the modality figure: (heading, [(label, column, level)])
MODALITY_ROWS = [("Binding pocket (AlphaFold)", [("Highly druggable (0.8 or more)", "pocket", "strong"),
                                                 ("Druggable (0.5-0.8)", "pocket", "druggable"),
                                                 ("No druggable pocket (< 0.5)", "pocket", "no_pocket")]),
                 ("Location", [(lab, "location", k) for k, lab in LOCATIONS.items()]),
                 ("Protein family", [("GPCR", "family", "gpcr"), ("Kinase", "family", "kinase"),
                                     ("Ion channel", "family", "ion_channel"),
                                     ("Hormone, cytokine, growth factor", "family", "ligand"),
                                     ("Transcription factor", "family", "transcription_factor"),
                                     ("Scaffold, structural, other", "family", "other")]),
                 ("How the gene's variants act", [("Gain of function", "mechanism", "gain_of_function"),
                                                  ("Loss of function", "mechanism", "loss_of_function")])]


def drugs(g: pd.DataFrame) -> pd.DataFrame:
    """Every drug with a human protein target and a trial: its modality group (MODALITY_GROUPS, a small molecule that
    degrades its primary target counted as a degrader), the year of its first trial, and the family, location, pocket
    and mechanism of its primary targets (the one they share, multiple when they differ)."""
    t = frame.query(DRUGS_SQL).merge(g[["ensembl_id", "family", "location", "pocket", "mechanism"]], on="ensembl_id")
    one = lambda x: x.iat[0] if x.nunique() == 1 else "multiple"
    d = t.groupby("moiety_id").agg(modality=("modality", "first"),
                                   degrades=("action", lambda a: a.eq("degrader").any()),
                                   first_trial=("first_trial", "min"), family=("family", one),
                                   location=("location", one), pocket=("pocket", one), mechanism=("mechanism", one))
    group = d.modality.map(MODALITY_GROUPS).fillna("other")
    return d.assign(group=group.mask(group.eq("small_molecule") & d.degrades, "degrader"),
                    year=pd.to_datetime(d.first_trial).dt.year).reset_index()


def modality_panels(a, b, c, dr: pd.DataFrame) -> pd.DataFrame:
    """On three axes, from drugs() or its saved CSV: (a) the modalities of the drugs against each kind of target; (b)
    the share of new drugs against each of TREND_KINDS by year of first trial, 3-year averages with Wilson 95% bands;
    (c) the modalities of new drugs by year of first trial, 3-year averages; both over TREND_YEARS."""
    values, y, ticks = [], 0.0, []
    for heading, members in MODALITY_ROWS:
        ticks.append((y, heading, True))
        y -= 1
        for label, col, level in members:
            x = dr[dr[col].eq(level)]
            left = 0.0
            for k, (mlab, colour) in MODALITIES.items():
                w = x.group.eq(k).mean() * 100
                a.barh(y, w, left=left, height=0.7, color=colour, linewidth=0, label=mlab if len(ticks) == 1 else None)
                values.append({"panel": "a", "axis": col, "level": level, "modality": k, "drugs": len(x),
                               "share": w / 100})
                left += w
            a.text(101, y, f"{len(x):,}", va="center", fontsize=journal.FLOOR)
            ticks.append((y, label, False))
            y -= 1
        y -= 0.4
    a.set_yticks([t[0] for t in ticks], [t[1] for t in ticks])
    for t, (_, _, bold) in zip(a.get_yticklabels(), ticks):
        if bold:
            t.set_fontweight("bold")
    a.set_ylim(y + 0.4, 0.6)
    a.set_xlim(0, 100)
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    a.set_xlabel("Drugs against each kind of target (drugs at right)")
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.legend(loc="upper left", bbox_to_anchor=(-0.75, -0.08), ncols=3, fontsize=journal.FLOOR, handlelength=1.0,
             columnspacing=0.8)

    years = dr[dr.year.between(*TREND_YEARS)]
    smooth = lambda s: s.rolling(3, center=True, min_periods=2).sum()
    n = smooth(years.groupby("year").size())
    ends = []
    for label, pick, colour, style in TREND_KINDS:
        k = smooth(years.assign(k=pick(years)).groupby("year").k.sum())
        share = k / n * 100
        band = [wilson(int(kk), int(nn)) for kk, nn in zip(k, n)]
        b.fill_between(share.index, [lo * 100 for lo, _ in band], [hi * 100 for _, hi in band], color=colour,
                       alpha=0.2, linewidth=0)
        b.plot(share.index, share.values, color=colour, linestyle=style, linewidth=1.0)
        ends.append([share.values[-1], label])
        values += [{"panel": "b", "kind": label, "year": int(yr), "drugs": int(nn), "share": v / 100}
                   for yr, v, nn in zip(share.index, share.values, n)]
    ends.sort()
    for i in range(1, len(ends)):  # labels at least LABEL_GAP points of share apart, pushed up from the lowest
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + LABEL_GAP)
    for v, label in ends:
        b.text(TREND_YEARS[1] + 0.6, v, label, fontsize=journal.FLOOR, va="center")
    b.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    b.set_ylabel("Share of new drugs")
    mix = years.groupby("year").group.value_counts().unstack(fill_value=0).reindex(columns=list(MODALITIES),
                                                                                    fill_value=0)
    mix = smooth(mix).div(n, axis=0) * 100
    c.stackplot(mix.index, [mix[k] for k in MODALITIES], colors=[colour for _, colour in MODALITIES.values()],
                linewidth=0)
    values += [{"panel": "c", "modality": k, "year": int(yr), "share": v / 100}
               for k in MODALITIES for yr, v in mix[k].items()]
    c.set_ylim(0, 100)
    c.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    c.set_ylabel("Share of new drugs")
    c.set_xlabel("Year of first trial (3-year average)")
    for ax in (b, c):
        ax.set_xlim(*TREND_YEARS)
        ax.set_xticks(range(TREND_YEARS[0], TREND_YEARS[1] + 1, 5))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}"))
    return pd.DataFrame(values)


@styled
def modality_figure(dr: pd.DataFrame) -> None:
    """The modalities that reach each kind of target and how they changed (modality_panels)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 125 * journal.MM))
    a = fig.add_axes((0.22, 0.2, 0.27, 0.77))
    b = fig.add_axes((0.6, 0.62, 0.22, 0.35))
    c = fig.add_axes((0.6, 0.2, 0.22, 0.3))
    for x, y, letter in ((0.005, 0.995, "a"), (0.54, 0.995, "b"), (0.54, 0.555, "c")):
        fig.text(x, y, letter, fontsize=journal.PANEL, fontweight="bold", va="top")
    journal.save(fig, os.path.join(OUT, "modalities"), modality_panels(a, b, c, dr))


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    g = genes()
    s = programs(g)
    tb = table()
    d = diseases(tb)
    g.to_csv(os.path.join(OUT, "genes.csv"), index=False)
    s.to_csv(os.path.join(OUT, "programs.csv"), index=False)
    d.to_csv(os.path.join(OUT, "diseases.csv"), index=False)
    b = burden(tb)
    b.to_csv(os.path.join(OUT, "burden.csv"), index=False)
    n = {"genes": len(g), "mendelian_genes": int(g.mendelian.sum()), "target_genes": int(g.target.sum()),
         "programs": len(s), "fate": s.fate.value_counts().to_dict(),
         "fate_by": {col: pd.crosstab(s[col], s.fate, normalize="index").round(4).to_dict(orient="index")
                     for _, col, _ in AXES},
         "programs_by": {col: s[col].value_counts().to_dict() for _, col, _ in AXES},
         "diseases": len(d), "no_curated_gene": int(d.genes.eq(0).sum()), "one_gene": int(d.genes.eq(1).sum()),
         "mechanism": d.mechanism.value_counts().to_dict(),
         "market": market(b),
         "by_need": d.groupby("need").agg(diseases=("tried", "size"), tried=("tried", "mean"),
                                          approved=("approved", "mean")).to_dict(orient="index"),
         "one_gene_by_mechanism": d[d.genes.eq(1)].groupby("mechanism").agg(
             diseases=("tried", "size"), tried=("tried", "mean"),
             approved=("approved", "mean")).to_dict(orient="index"),
         "tried_by_genes": {"none": float(d[d.genes.eq(0)].tried.mean()), "one": float(d[d.genes.eq(1)].tried.mean()),
                            "several": float(d[d.genes.gt(1)].tried.mean())}}
    n["gene_mechanism"] = g.groupby("mechanism").agg(genes=("target", "size"), target=("target", "mean"),
                                                     approved_target=("approved_target", "mean")).to_dict(
        orient="index")
    n["driver_mutated"] = {band: {"genes": int(x.sum()), "target": float(g[x].target.mean()),
                                  "approved_target": float(g[x].approved_target.mean())}
                           for band, x in (("under_10", g.driver & g.max_sample_share.lt(0.1)),
                                           ("10_to_30", g.driver & g.max_sample_share.between(0.1, 0.3,
                                                                                               inclusive="left")),
                                           ("30_plus", g.driver & g.max_sample_share.ge(0.3)))}
    n["within_area"] = within_area(s, np.random.default_rng(SEED))
    n["g2p"] = g2p_agreement()
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(n, f, indent=1)
    dr = drugs(g)
    dr.to_csv(os.path.join(OUT, "drugs.csv"), index=False)
    figure(g, s)
    mechanism_figure(d)
    modality_figure(dr)
    print(json.dumps(n, indent=1))


if __name__ == "__main__":
    main()
