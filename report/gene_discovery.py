"""From gene discovery to drug: every disease with its genetic class, who found its gene, how far drug development has
got and the burden it carries, in one table that every chart counts.

    python -m report.gene_discovery     # after report.disease_landscape, pipeline.gene_discovery verify and
                                        #   pipeline.disease_burden share

Unit: a distinct disease of report.disease_landscape (subtypes folded into the disease they belong to), the unit of
the paper's disease map. table() gives every one of them (cancer and infectious disease included):
- class: its genetic class (preclin.disease_class), Mendelian when monogenic, mendelian_heterogeneous or
  mendelian_gene_unknown, its gene found when one of the first two;
- programs: the drug programs (preclin.dev_program: any interventional drug trial on ClinicalTrials.gov, any
  sponsor) on it or a term under it, each program counted for the nearest distinct disease above its term
  (report.disease_burden distinct_of); tried: at least one; industry: one with a trial whose lead sponsor
  ClinicalTrials.gov classes as industry; approved: one with an FDA approval (preclin.dev_program_approval);
- dalys: its share of its WHO GHE 2021 cause's DALYs (pipeline.disease_burden shares);
- the discovery: the earliest traced first report (preclin.gene_discovery, a broader term taking its subtype's) among
  it and the terms that fold into it, with that report's gene, PMID, year, institution, country and kind of institution; genes:
  the traced genes among them.

Writes report/output/gene_discovery/: diseases.csv (the table's Mendelian diseases, without LIST_DROPS), attrition
and figure and sankey (PNG, SVG, PDF and values), funnel.csv (the diseases with a traced discovery at each stage, by kind of discovering
institution), institutions.csv (the institutions with the most discoveries), countries.csv and numbers.json.
"""
from __future__ import annotations

import json
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from report import style as journal
from pipeline.disease_burden import causes, shares
from pipeline.disease_genetics import DESCENDANTS_SQL
from report import disease_landscape, frame
from report.disease_burden import distinct_of
from report.figures import styled

OUT = os.path.join(frame.REPO, "report", "output", "gene_discovery")
# Every traced pair, a broader term's carrying the answer of the subtype it inherits from; DISCOVERY_SQL counts each
# discovery once
PAIRS_SQL = """SELECT mondo_id, symbol, pmid, year, institution, institution_name, country, institution_type, confidence,
                      pmid_check, gene_named FROM preclin.gene_discovery"""
DISCOVERY_SQL = PAIRS_SQL + " WHERE inherited_from IS NULL"
PROGRAMS_SQL = """SELECT p.program_id, p.mondo_id, bool_or(s.lead_sponsor_class = 'INDUSTRY') AS industry,
                         bool_or(a.approved = 'yes') AS approved
                  FROM preclin.dev_program p
                  LEFT JOIN preclin.dev_program_trial dt USING (program_id)
                  LEFT JOIN preclin.ctgov_study s USING (nct_id)
                  LEFT JOIN preclin.dev_program_approval a USING (program_id)
                  WHERE p.mondo_id IS NOT NULL GROUP BY 1, 2"""
MENDELIAN = ("monogenic", "mendelian_heterogeneous", "mendelian_gene_unknown")
GENE_FOUND = ("monogenic", "mendelian_heterogeneous")
# Kept for the charts, not the list; the list's institution is the standard name
LIST_DROPS = ["tried", "country", "industry", "institution", "institution_type", "confidence", "pmid_check",
              "gene_named"]
DISCOVERY = ["symbol", "pmid", "year", "institution", "institution_name", "country", "institution_type", "confidence",
             "pmid_check", "gene_named"]


def table() -> pd.DataFrame:
    """One row per distinct disease (see the module docstring)."""
    t = pd.read_csv(os.path.join(disease_landscape.OUT, "terms.csv"))
    d = t[t.distinct][["mondo_id", "label", "genetics"]].rename(
        columns={"label": "disease", "genetics": "class"})
    to_distinct = distinct_of(set(t.mondo_id), set(d.mondo_id), frame.query(DESCENDANTS_SQL))
    g = frame.query(PAIRS_SQL).assign(disease_id=lambda x: x.mondo_id.map(to_distinct)).dropna(
        subset=["disease_id"])
    first = g.sort_values(["year", "symbol"]).drop_duplicates("disease_id").set_index("disease_id")[DISCOVERY]
    p = frame.query(PROGRAMS_SQL).assign(disease_id=lambda x: x.mondo_id.map(to_distinct))
    by = p.groupby("disease_id").agg(programs=("program_id", "nunique"), industry=("industry", "any"),
                                     approved=("approved", "any"))
    c = causes()
    s = shares().merge(c[["code", "dalys"]], on="code")
    d = d.assign(programs=d.mondo_id.map(by.programs).fillna(0).astype(int),
                 dalys=d.mondo_id.map(pd.Series((s.dalys * s.share).to_numpy(), index=s.mondo_id)).fillna(0.0),
                 genes=d.mondo_id.map(g.groupby("disease_id").symbol.nunique()).fillna(0).astype(int))
    d["tried"] = d.programs.gt(0)
    for col in ("industry", "approved"):
        d[col] = d.mondo_id.map(by[col]).fillna(False).astype(bool)
    d = d.join(first, on="mondo_id")
    return d[["mondo_id", "disease", "class", "tried", "industry", "approved", "programs", "dalys",
              "genes", *DISCOVERY]]


def funnel(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for kind, x in [("all", d), *d.groupby("institution_type")]:
        rows.append({"institution_type": kind, "diseases": len(x), "tried": int(x.tried.sum()),
                     "industry": int(x.industry.sum()), "approved": int(x.approved.sum())})
    return pd.DataFrame(rows)

TYPE_NAMES = {"university": "University", "government_institute": "Government institute", "hospital": "Hospital",
              "nonprofit_institute": "Nonprofit institute", "company": "Company", "consortium": "Consortium"}
TYPE_COLORS = {"university": journal.BLUE, "government_institute": journal.VERMILION, "hospital": journal.ORANGE,
               "nonprofit_institute": journal.GREEN, "company": journal.PURPLE, "consortium": journal.NEUTRAL}
TOP = 15  # institutions shown in panel b


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


@styled
def figure(g: pd.DataFrame, f: pd.DataFrame, inst: pd.DataFrame) -> None:
    """(a) discoveries by kind of institution; (b) the TOP institutions by discoveries; (c) the share of diseases at
    each stage of drug development, by the kind of institution that found their gene, with Wilson 95% intervals."""
    fig = plt.figure(figsize=(journal.DOUBLE, 215 * journal.MM))
    a = fig.add_axes((0.36, 0.83, 0.5, 0.15))
    b = fig.add_axes((0.36, 0.43, 0.5, 0.34))
    c = fig.add_axes((0.36, 0.05, 0.5, 0.31))
    for y, lab in ((0.995, "a"), (0.79, "b"), (0.385, "c")):
        fig.text(0.005, y, lab, fontsize=journal.PANEL, fontweight="bold", va="top")
    counts = g.institution_type.value_counts()
    order = [t for t in TYPE_NAMES if t in counts.index]
    for i, t in enumerate(order):
        a.barh(-i, counts[t], color=TYPE_COLORS[t], height=0.65, linewidth=0)
        a.text(counts[t] + 80, -i, f"{counts[t]:,} ({counts[t] / len(g):.0%})", va="center", fontsize=journal.FLOOR)
    a.set_yticks([-i for i in range(len(order))], [TYPE_NAMES[t] for t in order])
    a.set_xlim(0, counts.max() * 1.45)
    a.set_xlabel(f"Genes first reported ({len(g):,} gene-disease discoveries)")
    top = inst.sort_values("discoveries", ascending=False).head(TOP)
    for i, r in enumerate(top.itertuples()):
        b.barh(-i, r.discoveries, color=TYPE_COLORS.get(r.institution_type, journal.NEUTRAL), height=0.65,
               linewidth=0)
        b.text(r.discoveries + 2, -i, str(r.discoveries), va="center", fontsize=journal.FLOOR)
    b.set_yticks([-i for i in range(len(top))],
                 [textwrap.shorten(f"{n} ({c})", 70, placeholder="…") for n, c in zip(top.institution_name, top.country)],
                 fontsize=journal.FLOOR)
    b.set_xlim(0, top.discoveries.max() * 1.25)
    b.set_xlabel("Genes first reported")
    stages = [("tried", "Any drug program"), ("industry", "Industry-sponsored program"), ("approved", "FDA-approved drug")]
    rows = [("all", "All diseases")] + [(t, TYPE_NAMES[t]) for t in order if t in set(f.institution_type)]
    ff = f.set_index("institution_type")
    h = 0.8 / len(stages)
    for i, (t, name) in enumerate(rows):
        n = int(ff.loc[t, "diseases"])
        for j, (st, slab) in enumerate(stages):
            k = int(ff.loc[t, st])
            y = -i + 0.4 - h * (j + 0.5)
            lo, hi = wilson(k, n)
            c.barh(y, k / n * 100, height=h * 0.9, color=[journal.SKY, journal.BLUE, journal.INK][j], linewidth=0,
                   label=slab if i == 0 else None)
            c.plot([lo * 100, hi * 100], [y, y], color=journal.INK, linewidth=0.5)
    c.set_yticks([-i for i in range(len(rows))],
                 [f"{name} (n = {int(ff.loc[t, 'diseases']):,})" for t, name in rows])
    c.get_yticklabels()[0].set_fontweight("bold")
    c.set_xlim(0, 25)
    c.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    c.set_xlabel("Share of diseases whose gene it found")
    c.legend(loc="upper right", fontsize=journal.FLOOR, handlelength=1.0)
    for ax in (a, b, c):
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    journal.save(fig, os.path.join(OUT, "figure"), pd.concat([f.assign(panel="c"), top.assign(panel="b")]))


def ribbon(ax, x0: float, y0: tuple[float, float], x1: float, y1: tuple[float, float], color: str) -> None:
    """A band from the span y0 at x0 to the span y1 at x1, eased by a cubic curve."""
    t = np.linspace(0, 1, 60)
    e = 3 * t ** 2 - 2 * t ** 3
    x = x0 + (x1 - x0) * t
    ax.fill_between(x, y0[0] + (y1[0] - y0[0]) * e, y0[1] + (y1[1] - y0[1]) * e, color=color, alpha=0.55,
                    linewidth=0)


def flows(ax, d: pd.DataFrame, columns: list[tuple[str, list[tuple[object, str]]]], scale: float) -> None:
    """A Sankey diagram of the diseases in d: the first column is the kind of institution that found the gene, each
    later column a stage (column, [(value, label)]), and bands carry the institution's colour throughout."""
    kinds = [t for t in TYPE_NAMES if t in set(d.institution_type)]
    cols = [("institution_type", [(t, TYPE_NAMES[t]) for t in kinds])] + columns
    gap, w = 0.025, 0.012
    spans = []  # per column: {node value: [top, bottom]}
    for c, (col, nodes) in enumerate(cols):
        y, span = 1.0, {}
        for v, _ in nodes:
            h = (d[col] == v).sum() / scale
            span[v] = [y, y - h]
            y -= h + gap
        spans.append(span)
    xs = np.linspace(0, 1, len(cols))
    for c in range(len(cols) - 1):
        (a, an), (b, bn) = cols[c], cols[c + 1]
        out = {v: spans[c][v][0] for v, _ in an}
        inn = {v: spans[c + 1][v][0] for v, _ in bn}
        pairs = d.groupby([a, b, "institution_type"]).size()
        for (u, v, t), n in sorted(pairs.items(), key=lambda kv: ([x for x, _ in an].index(kv[0][0]),
                                                                    [x for x, _ in bn].index(kv[0][1]),
                                                                    kinds.index(kv[0][2]))):
            h = n / scale
            ribbon(ax, xs[c] + w, (out[u], out[u] - h), xs[c + 1], (inn[v], inn[v] - h), TYPE_COLORS[t])
            out[u] -= h
            inn[v] -= h
    for c, (col, nodes) in enumerate(cols):
        for v, lab in nodes:
            top, bot = spans[c][v]
            ax.add_patch(plt.Rectangle((xs[c], bot), w, top - bot, color=journal.INK, linewidth=0))
            n = int((d[col] == v).sum())
            last = c == len(cols) - 1
            ax.text(xs[c] + (w + 0.01 if c else -0.01), (top + bot) / 2, f"{lab}  {n:,}",
                    ha="right" if c == 0 else "left", va="center", fontsize=journal.FLOOR,
                    bbox=None if (c == 0 or last) else {"facecolor": "white", "edgecolor": "none", "pad": 0.5})
    ax.set_xlim(-0.02, 1.0 + w)
    ax.set_ylim(min(s[1] for sp in spans for s in sp.values()) - gap, 1.0 + gap)
    ax.axis("off")


@styled
def sankey(d: pd.DataFrame) -> None:
    """(a) every disease, from the kind of institution that found its gene to whether any drug program has tried it;
    (b) the diseases with a drug program, at their own scale: industry sponsorship, then FDA approval."""
    d = d.assign(program=np.where(d.tried, "yes", "no"),
                 sponsor=np.where(d.industry, "industry", "other"),
                 fda=np.where(d.approved, "yes", "no"))
    fig = plt.figure(figsize=(journal.DOUBLE, 170 * journal.MM))
    a = fig.add_axes((0.2, 0.55, 0.55, 0.40))
    b = fig.add_axes((0.2, 0.03, 0.55, 0.40))
    fig.text(0.005, 0.995, "a", fontsize=journal.PANEL, fontweight="bold", va="top")
    fig.text(0.005, 0.475, "b", fontsize=journal.PANEL, fontweight="bold", va="top")
    flows(a, d, [("program", [("yes", "Drug program"), ("no", "No drug program")])], len(d) * 1.15)
    tried = d[d.tried]
    flows(b, tried, [("sponsor", [("industry", "Industry-sponsored"), ("other", "Other sponsors only")]),
                     ("fda", [("yes", "FDA-approved drug"), ("no", "No approval")])], len(tried) * 1.15)
    a.set_title("Diseases by who found the gene, and whether a drug program has tried them", fontsize=journal.BASE,
                loc="left")
    b.set_title("The diseases with a drug program", fontsize=journal.BASE, loc="left")
    journal.save(fig, os.path.join(OUT, "sankey"),
                 d.groupby(["institution_type", "program", "sponsor", "fda"]).size().rename("diseases").reset_index())


@styled
def attrition(t: pd.DataFrame) -> None:
    """Counts of table() t. (a) all diseases, then the Mendelian ones, those with their gene found, those a drug
    program has tried and those with an FDA-approved drug, on a log scale with each stage's share of all diseases and
    of the one above; (b) the share of diseases with a drug program and with an approved drug: Mendelian with the gene
    found, Mendelian with no gene found, and every other disease, with Wilson 95% intervals."""
    mend, gene = t["class"].isin(MENDELIAN), t["class"].isin(GENE_FOUND)
    steps = [("All diseases", len(t)), ("Mendelian", int(mend.sum())), ("Gene found", int(gene.sum())),
             ("Drug program", int((gene & t.tried).sum())), ("FDA-approved drug", int((gene & t.approved).sum()))]
    fig = plt.figure(figsize=(journal.DOUBLE, 75 * journal.MM))
    a = fig.add_axes((0.14, 0.2, 0.36, 0.72))
    b = fig.add_axes((0.72, 0.2, 0.26, 0.72))
    fig.text(0.005, 0.99, "a", fontsize=journal.PANEL, fontweight="bold", va="top")
    fig.text(0.56, 0.99, "b", fontsize=journal.PANEL, fontweight="bold", va="top")
    for i, (lab, n) in enumerate(steps):
        a.barh(-i, n, color=journal.BLUE if i < 3 else journal.INK, height=0.65, linewidth=0)
        share = f" ({n / steps[0][1]:.1%} of all, {n / steps[i - 1][1]:.0%} of above)" if i > 1 else \
            f" ({n / steps[0][1]:.0%} of all)" if i else ""
        a.text(n * 1.15, -i, f"{n:,}{share}", va="center", fontsize=journal.FLOOR)
    a.set_xscale("log")
    a.set_xlim(50, 3e6)
    a.set_xticks([100, 1000, 10000, 100000], ["100", "1,000", "10,000", "100,000"])
    a.xaxis.set_minor_locator(plt.NullLocator())
    a.set_yticks([-i for i in range(len(steps))], [s[0] for s in steps])
    a.set_xlabel("Diseases (log scale)")
    groups = [("Mendelian,\ngene found", gene), ("Mendelian,\nno gene found", t["class"].eq("mendelian_gene_unknown")),
              ("Not Mendelian", ~mend)]
    rows = []
    for i, (lab, m) in enumerate(groups):
        x = t[m]
        for j, (col, slab, colour) in enumerate([("tried", "Drug program", journal.SKY),
                                                 ("approved", "FDA-approved drug", journal.INK)]):
            k, n = int(x[col].sum()), len(x)
            lo, hi = wilson(k, n)
            y = -i + 0.2 - 0.4 * j
            b.barh(y, k / n * 100, height=0.36, color=colour, linewidth=0, label=slab if i == 0 else None)
            b.plot([lo * 100, hi * 100], [y, y], color=journal.INK, linewidth=0.5)
            b.text(hi * 100 + 0.8, y, f"{k / n:.1%}", va="center", fontsize=journal.FLOOR)
            rows.append({"group": lab.replace("\n", " "), "stage": col, "diseases": n, "reached": k})
    b.set_yticks([-i for i in range(len(groups))], [f"{g[0]}\n(n = {int(g[1].sum()):,})" for g in groups])
    b.set_xlim(0, 32)
    b.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    b.set_xlabel("Share of diseases")
    b.legend(loc="upper right", fontsize=journal.FLOOR, handlelength=1.0)
    for ax in (a, b):
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    journal.save(fig, os.path.join(OUT, "attrition"),
                 pd.concat([pd.DataFrame(steps, columns=["stage", "diseases"]).assign(panel="a"),
                            pd.DataFrame(rows).assign(panel="b")]))


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    g = frame.query(DISCOVERY_SQL)
    t = table()
    m = t[t["class"].isin(MENDELIAN)]
    m.drop(columns=LIST_DROPS).rename(columns={"institution_name": "institution"}).to_csv(
        os.path.join(OUT, "diseases.csv"), index=False)
    d = m[m.institution_type.notna()]
    f = funnel(d)
    f.to_csv(os.path.join(OUT, "funnel.csv"), index=False)
    inst = g.groupby(["institution_name", "country"]).agg(
        discoveries=("symbol", "size"), institution_type=("institution_type", lambda t: t.mode().iat[0])).reset_index()
    inst.sort_values("discoveries", ascending=False).to_csv(os.path.join(OUT, "institutions.csv"), index=False)
    g.country.value_counts().rename("discoveries").rename_axis("country").reset_index().to_csv(
        os.path.join(OUT, "countries.csv"), index=False)
    n = {"distinct_diseases": len(t), "dalys": float(t.dalys.sum()),
         "by_class": t.groupby("class").agg(diseases=("mondo_id", "size"), tried=("tried", "sum"),
                                            approved=("approved", "sum"), dalys=("dalys", "sum")).to_dict(orient="index"),
         "mendelian": {"diseases": len(m), "tried": int(m.tried.sum()), "approved": int(m.approved.sum()),
                       "dalys": float(m.dalys.sum()), "dalys_tried": float(m[m.tried].dalys.sum())},
         "pairs": len(g), "genes": int(g.symbol.nunique()), "diseases": len(d),
         "institution_type": g.institution_type.value_counts().to_dict(),
         "pmid_check": g.pmid_check.value_counts().to_dict(),
         "gene_named": g.gene_named.value_counts(dropna=False).rename(str).to_dict(),
         "confidence": g.confidence.value_counts().to_dict(),
         "decade": {int(k): int(v) for k, v in (g.year // 10 * 10).value_counts().sort_index().items()},
         "funnel": f.set_index("institution_type").to_dict(orient="index")}
    with open(os.path.join(OUT, "numbers.json"), "w") as fh:
        json.dump(n, fh, indent=1)
    figure(g, f, inst)
    sankey(d)
    attrition(t)
    print(f.to_string(index=False))


if __name__ == "__main__":
    main()
