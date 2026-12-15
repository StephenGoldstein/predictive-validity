"""The paper's five main figures and two Extended Data figures, each drawn at Nature's final size from the report outputs.

    python -m report.paper_figures

Reads report/output/<step>/ (no database access) and writes fig1 to fig4 as PNG, SVG, PDF and the plotted values as
CSV to report/output/figures/paper/ (Extended Data as extended_*). Each panel sits in its own subfigure, lettered at the subfigure's top left.
"""
from __future__ import annotations

import importlib.util
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from report import figures, frame
from report import style as journal
from report.figures import OUT, styled

PAPER = os.path.join(figures.FIG, "paper")


def panels(fig, layout: list[list[str]], **kw) -> dict:
    """Subfigures laid out as `layout` (rows of panel letters, a letter repeated across columns to span them),
    keyed by letter for journal.letters."""
    rows, cols = len(layout), len(layout[0])
    grid = fig.add_gridspec(rows, cols, **kw)
    out = {}
    for name in dict.fromkeys(x for row in layout for x in row):
        cells = [(i, j) for i, row in enumerate(layout) for j, x in enumerate(row) if x == name]
        r0, r1 = min(i for i, _ in cells), max(i for i, _ in cells) + 1
        c0, c1 = min(j for _, j in cells), max(j for _, j in cells) + 1
        out[name] = fig.add_subfigure(grid[r0:r1, c0:c1])
    return out


def new(height_mm: float):
    return plt.figure(figsize=(journal.DOUBLE, height_mm * journal.MM), layout="constrained")


def bare_y(ax) -> None:
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


def save(fig, n: int, parts: dict[str, pd.DataFrame]) -> None:
    journal.save(fig, os.path.join(PAPER, f"fig{n}"),
                 pd.concat([v.assign(panel=k) for k, v in parts.items()], ignore_index=True))


# Fig. 1 ------------------------------------------------------------------------------------------------------------

PHASES = [("ph1", "Phase 1 to Phase 2"), ("ph2", "Phase 2 to Phase 3"), ("ph3", "Phase 3 to approval")]


def phase_panel(ax) -> pd.DataFrame:
    """The share of all programs that advance from each phase and the likelihood of approval from Phase 1, with the
    cluster-bootstrap 95% intervals of report.section1 (loa_overall.csv, all programs)."""
    r = pd.read_csv(os.path.join(OUT, "section1", "loa_overall.csv")).set_index("label").loc["all programs"]
    rows = [(label, r[f"{k}_rate"], r[f"{k}_lo"], r[f"{k}_hi"], journal.NEUTRAL) for k, label in PHASES]
    rows.append(("Phase 1 to approval", r.loa, r.loa_lo, r.loa_hi, journal.BLUE))
    for i, (label, v, lo, hi, color) in enumerate(rows):
        y = -i - (0.4 if i == len(rows) - 1 else 0)
        ax.barh(y, v * 100, height=0.6, color=color, linewidth=0)
        ax.plot([lo * 100, hi * 100], [y, y], color=journal.INK, linewidth=0.75)
        ax.text(hi * 100 + 1.5, y, f"{v:.1%}", va="center", fontsize=journal.FLOOR)
    ax.set_yticks([-i - (0.4 if i == len(rows) - 1 else 0) for i in range(len(rows))], [x[0] for x in rows])
    ax.set_xlim(0, 75)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel("Programs advancing from each phase")
    bare_y(ax)
    return pd.DataFrame([{"row": label, "share": v, "lo": lo, "hi": hi} for label, v, lo, hi, _ in rows])


# The stop-drilldown segments whose share of all stops Fig. 1b carries: the scientific causes of an efficacy stop
OF_ALL = frozenset({("engaged", "not_causal"), ("efficacy", "not_engaged")})


# Every stop as one segment, scientific failures first (shades of the efficacy hue, then safety), business in blues,
# operational grey: (label, colour, hatched). FAMILIES label them over the top bar: (name, first, last segment).
FAILURE_SEGMENTS = [("Target never validated in the disease", journal.EFFICACY[0], False),
                    ("Drug never reached its target or fell short", journal.EFFICACY[1], False),
                    ("Wrong patients or wrong time", journal.EFFICACY[2], False),
                    ("Efficacy, reason not resolved", journal.EFFICACY[3], True),
                    ("Safety", journal.CAUSES["safety"], False),
                    ("Sponsor decision", journal.CAUSES["sponsor_decision"], False),
                    ("Positive result, not taken forward", journal.CAUSES["positive_not_advanced"], False),
                    ("Operational", journal.CAUSES["operational"], False),
                    ("Unknown", journal.CAUSES["unknown"], True)]
FAMILIES = [("Efficacy", 0, 3), ("Safety", 4, 4), ("Business", 5, 6), ("Operational", 7, 7)]
DARK_SEGMENTS = (journal.EFFICACY[0], journal.EFFICACY[1], journal.BLUE, journal.MID)


def failure_counts(cause: dict, engagement: dict, mode: dict) -> list[int]:
    """Stops per FAILURE_SEGMENTS from the counts by cause, by engagement (efficacy stops) and by failure mode
    (engaged without benefit) of report.stop_causes drilldown; they sum to the stops."""
    drug = engagement["not_engaged"] + mode["drug_fell_short"]
    timing = mode["wrong_patients"] + mode["wrong_time"]
    rest = cause["efficacy"] - mode["not_causal"] - drug - timing
    return [mode["not_causal"], drug, timing, rest, cause["safety"], cause["sponsor_decision"],
            cause["positive_not_advanced"], cause["operational"], cause["unknown"]]


AREA_MIN_STOPS = 50  # disease areas drawn in the stops-by-area figure, as figures.CLASS_ROWS for classes


def stratum_rows(by: str, t: pd.DataFrame) -> dict[str, str]:
    """The strata stops_panel draws for `by`, keyed to their names: figures.CLASS_ROWS for classes; for areas, every
    area but other with at least AREA_MIN_STOPS stops, most stops first."""
    if by == "class":
        return figures.CLASS_ROWS
    stops = t.groupby("area").stops.first().drop("other", errors="ignore").sort_values(ascending=False)
    return {a: figures.stratum_name(a) for a in stops[stops >= AREA_MIN_STOPS].index}


def stops_panel(ax, by: str = "class") -> pd.DataFrame:
    """Every Phase 2 and 3 stop, then the stops of each disease class or area (stratum_rows), as one 100% bar split by
    FAILURE_SEGMENTS (report.stop_causes numbers.json drilldown and by_<by>.csv), families labelled over the top bar
    and stops at right."""
    d = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))["drilldown"]
    t = pd.read_csv(os.path.join(OUT, "stop_causes", f"by_{by}.csv"))
    n_of = lambda part: {k: v["n"] for k, v in part.items() if isinstance(v, dict) and "n" in v}
    rows = [(f"All {'classes' if by == 'class' else 'areas'}", d["stops"],
             failure_counts(n_of(d["shown"]), n_of(d["efficacy"]), n_of(d["engaged"])))]
    for c, name in stratum_rows(by, t).items():
        x = t[t[by].eq(c)]
        part = {bar: x[x.bar.eq(bar)].set_index("level").n for bar in ("cause", "engagement", "mode")}
        rows.append((name, int(x.stops.iloc[0]), failure_counts(part["cause"], part["engagement"], part["mode"])))
    ys = [0.0] + [-i - 0.35 for i in range(1, len(rows))]
    values = []
    for (name, n, ks), y in zip(rows, ys):
        left = 0.0
        for (label, color, hatched), k in zip(FAILURE_SEGMENTS, ks):
            w = k / n * 100
            ax.barh(y, w, left=left, height=0.68, color=color, hatch="////" if hatched else None,
                    edgecolor="white", linewidth=0.4)
            if w >= 6:
                ax.text(left + w / 2, y, f"{w:.0f}", ha="center", va="center", fontsize=journal.FLOOR,
                        color="white" if color in DARK_SEGMENTS else journal.INK)
            values.append({by: name, "segment": label, "stops": int(k), "share": k / n})
            left += w
        ax.text(101, y, f"{n:,}", va="center", fontsize=journal.FLOOR)
    edges = np.cumsum([0] + [k / rows[0][1] * 100 for k in rows[0][2]])
    for name, first, last in FAMILIES:
        x0, x1 = edges[first] + 0.3, edges[last + 1] - 0.3
        ax.plot([x0, x0, x1, x1], [0.42, 0.5, 0.5, 0.42], color=journal.INK, linewidth=0.5, clip_on=False)
        ax.text((x0 + x1) / 2, 0.56, name, ha="center", va="bottom", fontsize=journal.FLOOR, clip_on=False)
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xlim(0, 100)
    ax.set_ylim(ys[-1] - 0.5, 0.5)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel(f"Share of the {by}'s Phase 2 and 3 stops (stops at right)")
    patch = lambda label, color, hatched: matplotlib.patches.Patch(
        facecolor=color, hatch="////" if hatched else None, edgecolor="white", label=label)
    blank = matplotlib.patches.Patch(color="none", label="")
    columns = [FAILURE_SEGMENTS[0:4], [FAILURE_SEGMENTS[4], *FAILURE_SEGMENTS[7:9]], FAILURE_SEGMENTS[5:7]]
    ax.legend(handles=[patch(*seg) if seg else blank for col in columns for seg in col + [None] * (4 - len(col))],
              loc="upper left", bbox_to_anchor=(0, -0.22), ncols=3, fontsize=journal.FLOOR, handlelength=1.0)
    bare_y(ax)
    return pd.DataFrame(values)


def phase_stops_panel(ax) -> pd.DataFrame:
    """The stops of each phase as one 100% bar by cause (report.stop_causes numbers.json by_phase), in the order and
    colours of report.style CAUSES, shares in the segments and stops at right."""
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))["by_phase"]
    segments = [(k, figures.CAUSE_NAMES[k], color, k == "unknown") for k, color in journal.CAUSES.items()]
    values = []
    for i, phase in enumerate(("1", "2", "3")):
        stops, left = n[phase]["stops"], 0.0
        for k, _, color, hatched in segments:
            k_n = n[phase]["shown"][k]["n"]
            w = k_n / stops * 100
            ax.barh(-i, w, left=left, height=0.7, color=color, hatch="////" if hatched else None,
                    edgecolor="white" if hatched else color, linewidth=0)
            if w >= 6:
                ax.text(left + w / 2, -i, f"{w:.0f}%", ha="center", va="center", fontsize=journal.FLOOR,
                        color="white" if color in DARK_SEGMENTS else journal.INK)
            values.append({"phase": int(phase), "cause": k, "stops": k_n, "share": k_n / stops})
            left += w
        ax.text(101, -i, f"{stops:,}", va="center", fontsize=journal.FLOOR)
    ax.set_yticks([0, -1, -2], ["Phase 1", "Phase 2", "Phase 3"])
    ax.set_xlim(0, 100)
    ax.set_ylim(-2.5, 0.5)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel("Share of the phase's stops (stops at right)")
    ax.legend(handles=[matplotlib.patches.Patch(facecolor=color, hatch="////" if hatched else None,
                                                edgecolor="white" if hatched else color, label=label)
                       for _, label, color, hatched in segments],
              loc="upper left", bbox_to_anchor=(0, -0.32), ncols=len(segments), fontsize=journal.FLOOR,
              handlelength=1.0, frameon=False)
    bare_y(ax)
    return pd.DataFrame(values)


@styled
def fig1():
    """Why programs fail: (a) every stop of each phase by cause (phase_stops_panel), then the Phase 2 and 3 stop
    drill-down (figures.drill_panel), its scientific causes also given as shares of all stops (OF_ALL); (b) every
    stop of each disease class by failure mode (stops_panel)."""
    fig = new(215)
    p = panels(fig, [["a"], ["b"]], height_ratios=[1.3, 0.85])
    top, drill = p["a"].subplots(2, 1, height_ratios=[0.3, 1])
    parts = {"a": pd.concat([phase_stops_panel(top).assign(bar="by_phase"), figures.drill_panel(drill, OF_ALL)],
                            ignore_index=True),
             "b": stops_panel(p["b"].subplots())}
    journal.letters(fig, p)
    save(fig, 1, parts)


# Fig. 2 ------------------------------------------------------------------------------------------------------------

# The rows of Fig. 2a-b, top to bottom: the origins of figures.FRAMEWORK_GROUPS under their headings, then the origin
# that is no evidence about the target
ORIGIN_ROWS = [*figures.FRAMEWORK_GROUPS, ("No target hypothesis", ("phenotypic_screen",))]
GROUP_COLORS = {**figures.GROUP_COLORS, "No target hypothesis": journal.NEUTRAL}
ROW_NAMES = {**figures.SHORT_NAMES, "phenotypic_screen": "Molecule found first"}


def origin_rows(keep=None) -> list[tuple[float, str | None, str]]:
    """(y, origin or None for a heading, label) for each line of Fig. 2a-b, or only for the origins in keep (and the
    headings over them) when given."""
    rows, y = [], 0.0
    for title, origins in ORIGIN_ROWS:
        if keep is not None:
            origins = tuple(o for o in origins if o in keep)
            if not origins:
                continue
        rows.append((y, None, title))
        y -= 1
        for origin in origins:
            rows.append((y, origin, ROW_NAMES.get(origin, origin)))
            y -= 1
        y -= 0.35
    return rows


def ratio_mark(ax, y, v, lo, hi, color) -> None:
    """A ratio on a log2 axis with its 95% interval: filled when the interval excludes 1."""
    clear = lo > 1 or hi < 1
    ax.plot([np.log2(max(lo, figures.ROUTE_LIM[0])), np.log2(min(hi, figures.ROUTE_LIM[1]))], [y, y], color=color,
            linewidth=0.9)
    ax.plot(np.log2(v), y, "o", markersize=4, color=color, markerfacecolor=color if clear else "white",
            markeredgewidth=0.8)


def ratio_axis(ax, label: str) -> None:
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    xt = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(np.log2(xt), ["0.25", "0.5", "1", "2", "4"])
    ax.set_xlim(*np.log2(figures.ROUTE_LIM))
    ax.set_xlabel(label)


# Pathogen-molecule origins (preclin.pathogen_molecule_origin), each under the heading of ORIGIN_ROWS whose test it
# matches, for the rows Fig. 2a-b adds under PATHOGEN_HEADING
PATHOGEN_ORIGINS = [("resistance_or_escape", "Resistance or escape variants", "Tests causation in people"),
                    ("pathogen_genetics", "Gene knocked out in the pathogen", "Tests causation in people"),
                    ("protective_immunity", "Immunity that goes with protection", "Shows association in patients"),
                    ("target_biochemistry", "Function or structure of the molecule", "Perturbs the target outside the patient"),
                    ("whole_cell_screen", "Screen against the organism", "Perturbs the target outside the patient"),
                    ("animal_infection_model", "Protects animals from infection", "Tests it in another species"),
                    ("earlier_drug_elsewhere", "Drug on it in another organism", "Borrows a drug from another disease")]
PATHOGEN_HEADING = "Pathogen targets (infectious disease)"


def pathogen_rows(a, b, top: float, values: list) -> float:
    """Under PATHOGEN_HEADING from y=top: per PATHOGEN_ORIGINS, (a) the drug groups of pathogen molecules new at entry
    it first proposed, in its heading's colour, and (b) how many of them led to an approved drug, written as a count
    (report.infectious_targets origin_contrasts.csv): the groups are too few for a stable ratio. Appends to values and
    returns the last row's y."""
    t = pd.read_csv(os.path.join(OUT, "infectious_targets", "origin_contrasts.csv")).set_index("origin")
    for ax in (a, b):
        ax.axhline(top + 0.68, color=journal.LIGHT, linewidth=0.5, zorder=0)
    a.text(-0.04, top, PATHOGEN_HEADING, transform=a.get_yaxis_transform(), ha="right", va="center",
           fontweight="bold")
    y = top
    for origin, label, heading in PATHOGEN_ORIGINS:
        if origin not in t.index:
            continue
        y -= 1
        r, color = t.loc[origin], GROUP_COLORS[heading]
        a.text(-0.04, y, label, transform=a.get_yaxis_transform(), ha="right", va="center")
        a.barh(y, r.worked_n, height=0.6, color=color, linewidth=0)
        a.text(r.worked_n + 12, y, str(int(r.worked_n)), va="center", fontsize=journal.FLOOR)
        b.text(np.log2(figures.ROUTE_LIM[0]) + 0.1, y, f"{int(r.worked_k)} of {int(r.worked_n)} approved",
               va="center", fontsize=journal.FLOOR)
        values.append({"origin": f"pathogen: {origin}", "targets": int(r.worked_n), "approved": int(r.worked_k)})
    return y


def origin_columns(a, b) -> pd.DataFrame:
    """One row per origin across two aligned columns: (a) settled targets first proposed by it (report.target_origin
    origin_counts); (b) the unadjusted risk ratio of approval against targets chosen any other way (route_contrasts);
    then the pathogen targets of infectious disease (pathogen_rows)."""
    counts = pd.read_csv(os.path.join(OUT, "target_origin", "origin_counts.csv")).set_index("origin")
    settled = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["origins"]["settled"]
    rr = pd.read_csv(os.path.join(OUT, "target_origin", "route_contrasts.csv"))
    rr = rr[rr.outcome.eq("approved")].set_index("route")
    rows = origin_rows()
    values = []
    for ax in (a, b):
        for y, origin, _ in rows:
            if origin is None and y != 0:
                ax.axhline(y + 0.68, color=journal.LIGHT, linewidth=0.5, zorder=0)
    group = None
    for y, origin, label in rows:
        if origin is None:
            group = label
            a.text(-0.04, y, label, transform=a.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
            continue
        color = GROUP_COLORS[group]
        a.text(-0.04, y, label, transform=a.get_yaxis_transform(), ha="right", va="center")
        k = int(counts.targets.get(origin, 0))
        a.barh(y, k, height=0.6, color=color, linewidth=0)
        a.text(k + 12, y, str(k), va="center", fontsize=journal.FLOOR)
        row = {"origin": origin, "targets": k, "share": k / settled}
        if origin in rr.index:
            r = rr.loc[origin]
            ratio_mark(b, y, r.rr, r.lo, r.hi, color)
            row.update(origin_rr=r.rr, origin_lo=r.lo, origin_hi=r.hi)
        values.append(row)
    bottom = pathogen_rows(a, b, rows[-1][0] - 1.35, values)
    ylim = (bottom - 0.7, 0.7)
    a.set_xlim(0, counts.targets.drop(["unclear", "not_reached", "disputed"], errors="ignore").max() * 1.35)
    a.set_xticks([0, 300, 600])
    a.set_xlabel("Targets first proposed")
    ratio_axis(b, "When it first proposed the target\n(approval ratio)")
    for ax in (a, b):
        ax.set_ylim(*ylim)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
    return pd.DataFrame(values)


def six_year_column(ax) -> pd.DataFrame:
    """On the rows of Fig. 2 (origin_rows), the share of targets new to a disease that led to an approved drug for it
    within the trend's years, with its Wilson 95% interval and counts (report.target_origin origin_trend, period all)."""
    trend = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend.csv"))
    trend = trend[trend.period.eq("all")].set_index("origin")
    years = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["trend"]["years"]
    rows = origin_rows()
    values, group = [], None
    for y, origin, label in rows:
        if origin is None:
            group = label
            if y != 0:
                ax.axhline(y + 0.68, color=journal.LIGHT, linewidth=0.5, zorder=0)
            ax.text(-0.04, y, label, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
            continue
        ax.text(-0.04, y, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
        if origin not in trend.index:
            continue
        r = trend.loc[origin]
        color = GROUP_COLORS[group]
        ax.plot([r.lo * 100, r.hi * 100], [y, y], color=color, linewidth=0.9)
        ax.plot(r.approved_share * 100, y, "o", markersize=4, color=color, markeredgewidth=0.8)
        ax.text(41, y, f"{int(r.approved)} of {int(r.targets)}", va="center", fontsize=journal.FLOOR)
        values.append({"origin": origin, "targets": int(r.targets), "approved": int(r.approved),
                       "share": r.approved_share, "lo": r.lo, "hi": r.hi})
    ax.set_ylim(rows[-1][0] - 0.7, 0.7)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 40)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel(f"Targets new to a disease with an approved drug for it within {years} years")
    return pd.DataFrame(values)


def cumulative_panel(ax) -> pd.DataFrame:
    """Targets new to a disease that entered Phase 2 or 3, summed from 2008 to each year of first entry, one line per
    heading of ORIGIN_ROWS in its colour, human genetics drawn apart from the rest of its heading, each line labelled
    at its end with its total (report.target_origin origin_trend_by_year.csv)."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend_by_year.csv"))
    t = t[t.origin.ne("curated_pathway")]  # left out of Fig. 2a-b too
    heading = {o: title for title, origins in ORIGIN_ROWS for o in origins}
    causal = ORIGIN_ROWS[0][0]
    others = "Tumour genetics or clinical observation"
    t["heading"] = t.origin.map(heading).fillna(ORIGIN_ROWS[-1][0]).replace({causal: others})
    t.loc[t.origin.eq("human_genetics"), "heading"] = "Human genetics"
    styles = {**{title: (GROUP_COLORS[title], "-") for title, _ in ORIGIN_ROWS},
              "Human genetics": (journal.BLACK, "-"), others: (journal.BLACK, (0, (3, 1.5)))}
    by = t.pivot_table(index="year", columns="heading", values="targets", aggfunc="sum").fillna(0).cumsum()
    order = ["Human genetics", others, *(title for title, _ in ORIGIN_ROWS[1:])]
    ends = []
    for title in order:
        color, dash = styles[title]
        ax.plot(by.index, by[title], color=color, linestyle=dash, linewidth=1.2 if title == "Human genetics" else 1.0)
        ends.append([float(by[title].iloc[-1]), title, color])
    # labels at the right end, nudged apart so none overlap
    ends.sort()
    gap = by.to_numpy().max() * 0.045
    for k in range(1, len(ends)):
        ends[k][0] = max(ends[k][0], ends[k - 1][0] + gap)
    last = by.index[-1]
    for (y, title, color), total in zip(ends, [by[e[1]].iloc[-1] for e in ends]):
        ax.text(last + 0.25, y, f"{title} ({int(total)})", va="center", fontsize=journal.FLOOR, color=journal.INK)
        ax.plot([last + 0.05, last + 0.2], [by[title].iloc[-1], y], color=color, linewidth=0.5)
    ax.set_xlim(by.index[0] - 0.3, last + 0.2)
    ax.set_ylim(0, max(e[0] for e in ends) * 1.05)
    ax.set_xticks(list(by.index)[::2], [str(y) for y in list(by.index)[::2]])
    ax.set_xlabel("Year of first Phase 2 or 3 entry")
    ax.set_ylabel("New targets, cumulative")
    return by.reset_index().melt(id_vars="year", var_name="heading", value_name="cumulative_targets")


@styled
def fig2():
    """Where targets came from and how they fared: (a, b) one row per origin across aligned columns (origin_columns),
    (c) cumulative new targets by year (cumulative_panel)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 215 * journal.MM))
    top, h = 0.975, 0.63
    cols = [(0.27, 0.27), (0.62, 0.33)]
    a, b = (fig.add_axes((x, top - h, w, h)) for x, w in cols)
    c = fig.add_axes((0.08, 0.045, 0.56, 0.19))
    parts = {"a-b": origin_columns(a, b), "c": cumulative_panel(c)}
    journal.letters(fig, {"a": a, "b": b, "c": c})
    save(fig, 2, parts)


# Fig. 3 ------------------------------------------------------------------------------------------------------------

# Evidence at clinical entry (report.evidence_analysis lines.csv column), grouped as the origins are in Fig. 2a
ENTRY_GROUPS = [
    ("Tests causation in people", [("g3", "Human genetics, any"), ("tier_rare_only", "Rare variants only"),
                                   ("tier_common_only", "Common variants only (GWAS)"), ("somatic", "Tumour driver gene (cancer)"),
                                   ("clinical_observation", "Clinical observation, such as a side effect"),
                                   ("validated_at_entry", "Drug approved for this or a close disease")]),
    ("Shows association in patients", [("observational_biomarker", "Blood or imaging marker"),
                                       ("tl_protein", "Protein changed in diseased tissue"),
                                       ("expression", "RNA change in diseased tissue"),
                                       ("expression_up", "RNA higher in disease"),
                                       ("expression_down", "RNA lower in disease only")]),
    ("Perturbs the target outside the patient", [("primary_cell_perturbation", "Primary human cells"),
                                                 ("tl_cell_line", "Established cell lines"),
                                                 ("cell_dependency", "Cancer cell lines depend on it (cancer)")]),
    ("Tests it in another species", [("mouse_genetics", "Mouse genetics with the disease"),
                                     ("tl_genetic_model", "Knockout or transgene alters a disease model"),
                                     ("tl_pharmacology_other", "Another agent improved an animal model"),
                                     ("lit_animal_disease", "Drug improved an animal model"),
                                     ("lit_animal_healthy", "Exposure measured in healthy animals")]),
    ("The drug itself", [("area_measured", "Binding measured before entry"),
                         ("potent_100nm", "Binds its target at 100 nM or better"),
                         ("potent_10nm", "Binds its target at 10 nM or better"),
                         ("selective", "At least 10-fold selective (small molecules)"),
                         ("drug_like", "Drug-like chemistry"),
                         ("approved_unrelated_only", "Drug approved only for unrelated diseases")]),
    ("Target safety risk", [("liability", "Any standard safety flag"),
                            ("constrained", "Intolerant of loss of function (today)"),
                            ("ko_lethal", "Knockout mouse dies before weaning (today)")]),
]
ENTRY_LIM = (0.4, 4)


def entry_evidence_panel(ax) -> pd.DataFrame:
    """Relative likelihood of approval for programs with each kind of evidence in the year before entry against
    programs without it, with 95% intervals from resampling sets of primary targets (report.evidence_analysis
    lines.csv rs_rs), in its group's colour (GROUP_COLORS; the drug's own properties neutral), filled where the
    interval excludes 1 as in Fig. 2b. Evidence found by the literature screens is drawn as an open square at its
    estimate corrected for the screens' recall and precision (rs_corr), the descriptive reading the text reports."""
    t = pd.read_csv(os.path.join(OUT, "evidence_analysis", "lines.csv")).drop_duplicates("column").set_index("column")
    lim = np.log2(ENTRY_LIM)
    y, ticks, labels, bold, values = 0.0, [], [], [], []
    for title, rows in ENTRY_GROUPS:
        if ticks:
            ax.axhline(y + 0.65, color=journal.LIGHT, linewidth=0.5, zorder=0)
        ticks.append(y)
        labels.append(title)
        bold.append(True)
        y -= 1
        for column, label in rows:
            r = t.loc[column]
            desc = pd.notna(r.rs_corr)
            v, lo, hi = (r.rs_corr, r.rs_corr_lo, r.rs_corr_hi) if desc else (r.rs_rs, r.rs_rs_lo, r.rs_rs_hi)
            clear = lo > 1 or hi < 1
            color = GROUP_COLORS.get(title, journal.MID)
            ax.plot([np.log2(lo), np.log2(hi)], [y, y], color=color, linewidth=1.0)
            ax.plot(np.log2(v), y, "s" if desc else "o", markersize=3.5, color=color,
                    markerfacecolor="white" if desc or not clear else color, markeredgewidth=0.8)
            ax.text(lim[1] + 0.1, y, f"{v:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=journal.FLOOR)
            ticks.append(y)
            labels.append(label)
            bold.append(False)
            values.append({"column": column, "label": label, "rr": v, "lo": lo, "hi": hi,
                           "programs_with": int(r.exposed), "descriptive": desc})
            y -= 1
        y -= 0.3
    ax.set_yticks(ticks, labels)
    for tick, b_ in zip(ax.get_yticklabels(), bold):
        tick.set_fontweight("bold" if b_ else "normal")
    bare_y(ax)
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    xt = [0.5, 1, 2, 4]
    ax.set_xticks(np.log2(xt), [f"{x:g}×" for x in xt])
    ax.set_xlim(*lim)
    ax.set_ylim(y + 0.6, 0.6)
    ax.set_xlabel("Approval, programs with the evidence against those without")
    return pd.DataFrame(values)


def family_names() -> dict[str, str]:
    """Each atlas model family's short name (analyses/model-system-atlas/lessons/families.py FAMILIES)."""
    spec = importlib.util.spec_from_file_location("atlas_families", os.path.join(figures.ATLAS, "families.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return {f: names[1] for f, names in module.FAMILIES.items()}


# Plain names for the model families whose atlas short names are jargon
FAMILY_LABELS = {"cell_line_viral": "Viral replicon or infected culture", "cell_line_cancer": "Cancer cell line",
                 "target_lof_genetics": "People lacking a working copy of the target",
                 "pharmacogenetic_stratification": "Patients grouped by genotype",
                 "cross_indication": "The drug's effect in another disease",
                 "pharmacological_challenge_human": "Drug challenge in people",
                 "organ_pharmacology_animal": "Evoked organ response in animals",
                 "gemm_tumour": "Engineered mouse tumour",
                 "infected_or_chimeric_liver": "Infected or human-liver animal",
                 "biochemical_assay": "Biochemical or binding assay"}


def held_rate(g: pd.DataFrame, rng) -> tuple[int, int, float, float]:
    """Predictions that held and compared in g (columns slug, held), with a 95% interval from resampling
    disease-mechanism pairs (slugs), as figures.kind_rates does."""
    by = g.groupby("slug").held.agg(["sum", "size"])
    draws = rng.integers(0, len(by), size=(figures.ATLAS_BOOT, len(by)))
    share = by["sum"].to_numpy()[draws].sum(axis=1) / by["size"].to_numpy()[draws].sum(axis=1)
    return int(g.held.sum()), len(g), float(np.quantile(share, 0.025)), float(np.quantile(share, 0.975))


def efficacy_tracks() -> pd.DataFrame:
    """Compared atlas efficacy predictions that the drug would work (lessons families.csv), one row per model, with its
    kind (figures.ATLAS_KIND) and whether it held."""
    f = pd.read_csv(os.path.join(figures.ATLAS, "families.csv"))
    f = f[f.question.eq("efficacy") & f.final.isin(["same", "contra"]) & f.pred.eq("yes")]
    return f.assign(kind=f.family.map(figures.ATLAS_KIND), held=f.final.eq("same"))


def fig3_predictions() -> pd.DataFrame:
    """The predictions Fig. 3 draws: efficacy_tracks in the kinds of Fig. 2 with at least figures.MIN_KIND_TRACKS of
    them, with the disease area of the atlas tile (glance.csv area)."""
    kinds = figures.kind_rates()
    shown = set(kinds[kinds.n.ge(figures.MIN_KIND_TRACKS)].index) & {o for _, origins in ORIGIN_ROWS for o in origins}
    f = efficacy_tracks()
    area = pd.read_csv(figures.GLANCE)[["slug", "area"]].drop_duplicates()
    return f[f.kind.isin(shown)].merge(area, on="slug", how="left")


# Each atlas model's disease content and endpoint match (report.model_fidelity, by the pre-specified rubric
# report/audits/model_fidelity_rubric.md), and the headings Fig. 3a groups the predictions under, in order
FIDELITY_LABELS = os.path.join(frame.REPO, "report", "audits", "model_fidelity_labels.csv")
# Fig. 3's rows: (title, examples, disease_content levels of the rubric pooled into it, bar shade, subgroups), each
# subgroup (title, examples, levels); a group with subgroups lists its model families under each subgroup. The
# rubric's induced-disease and healthy-system levels pool as one group; report.model_fidelity keeps all four
FIG3_GROUPS = [("Driven by the disease's cause", "", ("patients_disease", "engineered_cause"), journal.MID,
                [("The patients' own disease", "patient cells and tumours, people with the disease",
                  ("patients_disease",)),
                 ("The cause put into a model", "tumour driver mutations, human disease mutations, viral replicons or infections",
                  ("engineered_cause",))]),
               ("Driven by another trigger", "collagen, bleomycin, high-fat diet, allergen, scopolamine",
                ("provoked_disease", "healthy_system_symptom"), journal.NEUTRAL, [])]
FIG3_UNDRAWN_FAMILIES = {"target_knockout"}  # counted in their group's total, not drawn as a row
# The atlas cell-line family split for Fig. 3 by what the cells carry, by model_id (the rest stay "cell_line_assay")
CELL_LINE_ROWS = {**{m: "cell_line_viral" for m in (
                      "hcv-replicon-huh7", "hcv-gt1-replicon", "hiv-insti-resistant-mutant-phenotype",
                      "hiv-gag-polymorph-cell-panel", "hiv-nrti-cell-culture-panel")},
                  **{m: "cell_line_cancer" for m in (
                      "breast-cell-line-panel", "breast-line-panel-pik3ca-genotype",
                      "double-pik3ca-cis-mutant-isogenic-cells", "gastric-cell-lines-atm-low",
                      "cell-line-panel-ras-genotype", "r1507-nsclc-cell-line-panel",
                      "her2-ex20-mutant-cells-dacomitinib", "bb2121-bcma-density-cell-panel",
                      "hrr-gene-panel-cell-screen")}}
KIND_LEGEND = {"Tests causation in people": "In people", "Perturbs the target outside the patient": "In cells",
               "Tests it in another species": "In animals"}
CARRIES = ("patients_disease", "engineered_cause")  # the levels whose model holds the disease or its cause
# extended_model_fidelity's strata: the broad groups of Fig. 2's kinds and the disease areas of the atlas glance (area of each tile),
# the areas not named pooled as the rest
FIG3_KINDS = [("People", ("human_genetics", "clinical_observation")),
              ("Cells", ("human_cell_perturbation", "cell_line_perturbation")),
              ("Animals", ("mouse_genetics", "animal_model_pharmacology"))]
FIG3_AREAS = [("Oncology", ("oncology",)),
              ("Immunology and inflammation", ("autoimmune", "respiratory", "allergy", "gastroenterology")),
              ("Neuroscience", ("neurology", "psychiatry")),
              ("Every other area", None)]
MIN_FIG3_DOT = 8  # predictions each dot of an extended_model_fidelity row needs for the row to be drawn
MIN_FAMILY_ROW = 8  # predictions a model family needs under a heading of Fig. 3 for a row of its own


def fidelity_predictions() -> pd.DataFrame:
    """fig3_predictions with each model's final disease_content."""
    lab = pd.read_csv(FIDELITY_LABELS)[["slug", "model_id", "disease_content", "endpoint_match"]]
    f = fig3_predictions().merge(lab, on=["slug", "model_id"], how="left", validate="many_to_one")
    if f.disease_content.isna().any():
        raise ValueError("a Fig. 3 prediction's model has no fidelity label")
    return f


def axis_share(ax, label: str = "Positive efficacy predictions that held in patients") -> None:
    ax.set_xlim(0, 100)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel(label)
    bare_y(ax)


def carries_dumbbells(ax) -> pd.DataFrame:
    """Within each broad kind (FIG3_KINDS) and disease area (FIG3_AREAS), the share held for models that carry the
    disease or its cause (CARRIES, filled) against provoked or healthy-system models (open), joined by a line; a dot
    with fewer than MIN_FIG3_DOT predictions leaves its row out, recorded in the values as not drawn."""
    f = fidelity_predictions()
    f = f.assign(carries=f.disease_content.isin(CARRIES))
    named = {a for _, areas in FIG3_AREAS if areas for a in areas}
    strata = [("By kind of evidence", [(t, f.kind.isin(kinds)) for t, kinds in FIG3_KINDS]),
              ("By disease area", [(t, f.area.isin(areas) if areas else ~f.area.isin(named))
                                   for t, areas in FIG3_AREAS])]
    values, ticks, labels, y = [], [], [], 0.0
    for heading, rows in strata:
        ax.text(-0.02, y, heading, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
        y -= 1
        for title, mask in rows:
            g = f[mask]
            dots, text = {}, []
            for carries, name in ((True, "driven by the disease's cause"), (False, "driven by another trigger")):
                h = g[g.carries.eq(carries)]
                k, n = int(h.held.sum()), len(h)
                shown = n >= MIN_FIG3_DOT
                if shown:
                    dots[carries] = k / n * 100
                text.append(f"{k} of {n}" if shown else "–")
                values.append({"stratum": heading, "row": title, "group": name, "held": k, "predictions": n,
                               "share": k / n if n else float("nan"), "drawn": shown})
            if len(dots) < 2:  # a row with one dot compares nothing; its counts stay in the values as not drawn
                for v in values[-2:]:
                    v["drawn"] = False
                continue
            ax.plot([dots[True], dots[False]], [y, y], color=journal.MID, linewidth=0.75, zorder=1)
            for carries, x in dots.items():
                ax.plot(x, y, "o", markersize=4, color=journal.INK, markeredgewidth=0.8,
                        markerfacecolor=journal.INK if carries else "white", zorder=3, clip_on=False)
            ax.text(103, y, " vs ".join(text), va="center", fontsize=journal.FLOOR, clip_on=False)
            ticks.append(y)
            labels.append(title)
            y -= 1
        y -= 0.4
    ax.set_yticks(ticks, labels)
    ax.set_ylim(y + 0.6, 0.6)
    axis_share(ax)
    handles = [matplotlib.lines.Line2D([], [], marker="o", linestyle="", color=journal.INK, markersize=4,
                                       markerfacecolor=fill, markeredgewidth=0.8, label=label)
               for fill, label in ((journal.INK, "Driven by the disease's cause"),
                                   ("white", "Driven by another trigger"))]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=journal.FLOOR,
              handletextpad=0.2, borderaxespad=0.2)
    return pd.DataFrame(values)


def content_family_panel(ax) -> pd.DataFrame:
    """Each group of FIG3_GROUPS as a bar of the share of Fig. 3's positive predictions that held, with its subgroups
    as narrower bars beneath it, and under each subgroup (or the group, where it has none) each model family with at
    least MIN_FAMILY_ROW of its predictions as a dot in its kind's colour of Fig. 2, highest share first; the
    cell-line family split by CELL_LINE_ROWS, FIG3_UNDRAWN_FAMILIES left out. 95% intervals from resampling
    disease-mechanism pairs (held_rate)."""
    f = fidelity_predictions()
    f = f.assign(row=[CELL_LINE_ROWS.get(m, fam) if fam == "cell_line_assay" else fam
                      for fam, m in zip(f.family, f.model_id)])
    rng = np.random.default_rng(figures.ATLAS_SEED)
    names = {**family_names(), **FAMILY_LABELS}
    group_of = {o: title for title, origins in ORIGIN_ROWS for o in origins}
    values, labels, y = [], [], 0.0

    def bar(title, examples, levels, shade, height, indent):
        nonlocal y
        g = f[f.disease_content.isin(levels)]
        k, n, lo, hi = held_rate(g, rng)
        ax.barh(y, k / n * 100, height=height, color=shade, linewidth=0)
        ax.errorbar(k / n * 100, y, xerr=[[(k / n - lo) * 100], [(hi - k / n) * 100]], fmt="none",
                    ecolor=journal.INK, elinewidth=0.4, capsize=1.5, capthick=0.4)
        ax.text(103, y, f"{k} of {n}", va="center", fontsize=journal.FLOOR, clip_on=False)
        size = journal.BASE if not indent else journal.FLOOR + 0.5
        labels.append((y + (0.18 if examples else 0), title, -0.02 - indent, size, "bold", "normal"))
        if examples:
            labels.append((y - 0.3, examples, -0.02 - indent, journal.FLOOR, "normal", "italic"))
        values.append({"level": "subgroup" if indent else "group", "group": title,
                       "disease_content": "+".join(levels), "family": "", "kind_group": "", "held": k,
                       "predictions": n, "lo": lo, "hi": hi})
        y -= 1.2 if examples else 1
        return g

    def families(g, group, indent):
        nonlocal y
        fams = [(h.held.mean(), len(h), fam, h) for fam, h in g.groupby("row")
                if len(h) >= MIN_FAMILY_ROW and fam not in FIG3_UNDRAWN_FAMILIES]
        for _, _, fam, h in sorted(fams, key=lambda x: (-x[0], -x[1])):
            k, n, lo, hi = held_rate(h, rng)
            kind = group_of[h.kind.iloc[0]]
            ax.plot([lo * 100, hi * 100], [y, y], color=GROUP_COLORS[kind], linewidth=0.75)
            ax.plot(k / n * 100, y, "o", markersize=3.5, color=GROUP_COLORS[kind], zorder=3, clip_on=False)
            ax.text(103, y, f"{k} of {n}", va="center", fontsize=journal.FLOOR, clip_on=False)
            labels.append((y, names.get(fam, fam), -0.07 - indent, journal.FLOOR, "normal", "normal"))
            values.append({"level": "family", "group": group, "disease_content": "", "family": fam,
                           "kind_group": kind, "held": k, "predictions": n, "lo": lo, "hi": hi})
            y -= 1

    for i, (title, examples, levels, shade, subgroups) in enumerate(FIG3_GROUPS):
        if i:
            ax.axhline(y + 0.55, color=journal.LIGHT, linewidth=0.5, zorder=0)
            y -= 0.2
        g = bar(title, examples, levels, shade, 0.75, 0)
        for sub, sub_examples, sub_levels in subgroups:
            y -= 0.35
            families(bar(sub, sub_examples, sub_levels, shade, 0.4, 0.06), sub, 0.06)
            y -= 0.3
        if not subgroups:
            families(g, title, 0)
        y -= 0.3
    for yy, text, x, size, weight, slant in labels:
        ax.text(x, yy, text, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=size,
                fontweight=weight, fontstyle=slant)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(y + 0.6, 0.6)
    ax.set_xlim(0, 100)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel("Positive efficacy predictions that held in patients")
    shown = {v["kind_group"] for v in values}
    handles = [matplotlib.patches.Patch(color=journal.MID, linewidth=0, label="Group total")]
    handles += [matplotlib.lines.Line2D([], [], marker="o", linestyle="", color=GROUP_COLORS[t], markersize=3.5,
                                        label=KIND_LEGEND[t]) for t, _ in ORIGIN_ROWS if t in shown]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=journal.FLOOR,
              handletextpad=0.3, borderaxespad=0.2)
    return pd.DataFrame(values)


@styled
def fig3():
    """What model systems predicted: the share of positive efficacy predictions that held by how much of the
    patients' disease the model contains, each group's model families beneath it (content_family_panel)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 125 * journal.MM))
    ax = fig.add_axes((0.46, 0.09, 0.44, 0.80))
    journal.save(fig, os.path.join(PAPER, "fig3"), content_family_panel(ax))


@styled
def extended_model_fidelity():
    """Extended Data: models that carry the disease or its cause against provoked or healthy-system models, within
    each kind of evidence and disease area where both have enough predictions (carries_dumbbells)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 75 * journal.MM))
    ax = fig.add_axes((0.34, 0.16, 0.52, 0.66))
    journal.save(fig, os.path.join(PAPER, "extended_model_fidelity"), carries_dumbbells(ax))


@styled
def extended_atlas():
    """Extended Data: the efficacy headline of every disease-mechanism pair of the atlas (figures.atlas_headline_panel,
    all pairs only)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 50 * journal.MM))
    a = fig.add_axes((0.12, 0.62, 0.78, 0.22))
    values = figures.atlas_headline_panel(a, by_outcome=False)
    a.get_legend().set_bbox_to_anchor((0, -1.25))  # below the axis label
    journal.save(fig, os.path.join(PAPER, "extended_atlas"), values)


@styled
def extended_six_year():
    """Extended Data: six-year approval of targets new to a disease, by origin (six_year_column)."""
    fig, ax = journal.figure("double", 105 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "extended_six_year"), six_year_column(ax))


@styled
def extended_entry():
    """Extended Data: every kind of evidence at clinical entry (entry_evidence_panel)."""
    fig, ax = journal.figure("double", 175 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "extended_entry"), entry_evidence_panel(ax))


# Fig. 4 ------------------------------------------------------------------------------------------------------------

# The four groups of disease classes by the step that limits progress: (name, colour, classes of figures.CLASS_NAMES)
BOTTLENECKS = [
    ("Inherited, gene not yet found", journal.GREEN, ("mendelian_gene_unknown",)),
    ("Target known, the drug is the limit", journal.ORANGE, ("monogenic", "mendelian_heterogeneous", "chromosomal")),
    ("Choosing the target is the limit", journal.VERMILION, ("complex_with_monogenic_forms", "complex", "acquired")),
    ("Target in a tumour or pathogen: resistance (cancer) or access (infection)", journal.PURPLE, ("cancer", "infectious")),
]


# Short names of the limiting steps for headings; every class's row label is its figures.CLASS_NAMES name
STEP_NAMES = {"Inherited, gene not yet found": "The cause", "Target known, the drug is the limit": "The drug",
              "Choosing the target is the limit": "Choosing the target",
              "Target in a tumour or pathogen: resistance (cancer) or access (infection)": "Target in a tumour or pathogen"}


def landscape_status() -> pd.DataFrame:
    """Distinct diseases (report.disease_landscape terms.csv) and DALYs (report.disease_burden status.csv) of every
    class and status."""
    t = pd.read_csv(os.path.join(OUT, "disease_landscape", "terms.csv"))
    counts = t[t.distinct].groupby(["genetics", "family_status"]).size().rename("diseases").reset_index()
    st = pd.read_csv(os.path.join(OUT, "disease_burden", "status.csv")).drop(columns="diseases")
    return st.merge(counts, on=["genetics", "family_status"], how="outer").fillna(0)


def tried_label(by: pd.DataFrame) -> str:
    """The share of a class's distinct diseases ever tested, to one decimal below 10%, so that classes whose bars are
    all but wholly untested still differ in print."""
    share = 1 - by.diseases.get("never_tried", 0) / by.diseases.sum()
    return f" · {share:.1%} tried" if share < 0.1 else f" · {share:.0%} tried"


def remaining_panel(a, b) -> pd.DataFrame:
    """Every class of disease as a row under the BOTTLENECKS group that limits it, groups and the classes within them
    in order of burden: its distinct human diseases (a) and the DALYs placed on them (b), each bar split by how far
    drugs have got (figures.MAP_STATUS), with the total at right and, for diseases, the share ever tested
    (landscape_status)."""
    st = landscape_status()
    burden = st.groupby("genetics").dalys.sum()
    groups = sorted(BOTTLENECKS, key=lambda g: -burden.reindex(list(g[2])).sum())
    values, ticks, labels, y = [], [], [], 0.0
    for name, _, gs in groups:
        a.text(-0.02, y, STEP_NAMES[name], transform=a.get_yaxis_transform(), ha="right", va="center",
               fontweight="bold")
        y -= 1
        for g in sorted(gs, key=lambda g: -burden.get(g, 0)):
            by = st[st.genetics.eq(g)].groupby("family_status")[["diseases", "dalys"]].sum()
            for ax, col, scale, floor, pad in ((a, "diseases", 1, 400, 70), (b, "dalys", 1e6, 60, 12)):
                total, left = float(by[col].sum()) / scale, 0.0
                for label, statuses, color in figures.MAP_STATUS:
                    w = float(by.reindex(list(statuses))[col].fillna(0).sum()) / scale
                    ax.barh(y, w, left=left, height=0.7, color=color, linewidth=0)
                    if w >= floor and w / total >= 0.15:
                        ax.text(left + w / 2, y, f"{w / total:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                                color="white" if color == journal.BLUE else journal.INK)
                    values.append({"group": STEP_NAMES[name], "class": g, "measure": col, "status": label, "value": w})
                    left += w
                ax.text(left + pad, y, f"{total:,.0f}" + (tried_label(by) if col == "diseases" else ""), va="center",
                        fontsize=journal.FLOOR)
            ticks.append(y)
            labels.append(figures.CLASS_NAMES[g])
            y -= 1
        y -= 0.4
    a.set_yticks(ticks, labels)
    a.set_ylim(y + 0.6, 0.7)
    a.set_xlim(0, 7600)
    b.set_xlim(0, 860)
    a.set_xlabel("Distinct diseases")
    journal.counts(a.xaxis)
    b.set_xlabel("Disease burden, million DALYs (2021)")
    for ax in (a, b):
        bare_y(ax)
    a.legend(handles=[matplotlib.patches.Patch(color=c, label=lab) for lab, _, c in figures.MAP_STATUS],
             loc="upper left", bbox_to_anchor=(0, -0.1), ncols=4, fontsize=journal.FLOOR, handlelength=1.0)
    return pd.DataFrame(values)


def table1() -> None:
    """Table 1: every group of BOTTLENECKS and each of its classes, by distinct diseases, the share ever tested, DALYs and
    their share of all burden, and the shares of the group's burden never tested and with an approved drug (the
    sources of remaining_panel), written as source data."""
    st = landscape_status()
    total = st.dalys.sum()
    rows = []
    for name, _, gs in BOTTLENECKS:
        for label, classes in ((name, gs), *((g, (g,)) for g in gs if len(gs) > 1)):
            by = st[st.genetics.isin(classes)].groupby("family_status")[["diseases", "dalys"]].sum()
            d, y = by.diseases.sum(), by.dalys.sum()
            rows.append({"group": name, "row": label, "diseases": int(d),
                         "tested": int(d - by.diseases.get("never_tried", 0)),
                         "dalys_million": y / 1e6, "share_of_burden": y / total,
                         "burden_never_tested": by.dalys.get("never_tried", 0) / y,
                         "burden_with_approved_drug": (by.dalys.get("approved", 0) + by.dalys.get("solved", 0)) / y})
    pd.DataFrame(rows).to_csv(os.path.join(PAPER, "table1.values.csv"), index=False)


# Therapy types shown in Extended Data Fig. 6, with at least this many programs started 2008-2019
MIN_THERAPY_PROGRAMS = 10
PHASE_SHADES = [("Phase 1", journal.LIGHT), ("Phase 2", journal.NEUTRAL), ("Phase 3", journal.SKY),
                ("Approved", journal.BLUE)]


@styled
def extended_therapy_types():
    """Extended Data: in inherited disease, (a) the share of industry programs started 2008-2019 that reached FDA
    approval, by therapy type, with Wilson 95% intervals, and (b) programs started from 2020 by the furthest phase
    reached (report.therapy_types by_type.csv), on the same rows."""
    t = pd.read_csv(os.path.join(OUT, "therapy_types", "by_type.csv"))
    old = t[t.period.eq("2008-2019") & t.programs.ge(MIN_THERAPY_PROGRAMS) & t.therapy.ne("Other")]
    old = old.sort_values("approved_share", ascending=False)
    new = t[t.period.eq("2020-2026")].set_index("therapy")
    fig, (a, b) = plt.subplots(1, 2, figsize=(journal.DOUBLE, 62 * journal.MM), sharey=True,
                               gridspec_kw={"wspace": 0.35})
    values = []
    for i, r in enumerate(old.itertuples()):
        a.plot([r.lo, r.hi], [-i, -i], color=journal.INK, linewidth=0.9)
        a.plot(r.approved_share, -i, "o", color=journal.INK, markersize=4)
        a.text(1.02, -i, f"{r.approved} of {r.programs}", va="center", fontsize=journal.FLOOR,
               transform=a.get_yaxis_transform())
        n = new.loc[r.therapy] if r.therapy in new.index else None
        counts = [0, 0, 0, 0] if n is None else [n.phase1, n.phase2, n.phase3 - n.approved, n.approved]
        left = 0
        for (label, color), c in zip(PHASE_SHADES, counts):
            b.barh(-i, c, left=left, height=0.62, color=color, linewidth=0)
            left += c
        b.text(left + 2, -i, f"{left:,.0f}", va="center", fontsize=journal.FLOOR)
        values.append({"therapy": r.therapy, "programs_2008_2019": r.programs, "approved": r.approved,
                       "share": r.approved_share, "lo": r.lo, "hi": r.hi, "programs_since_2020": left,
                       **{f"since_2020_{lab.lower().replace(' ', '_')}": c for (lab, _), c in zip(PHASE_SHADES, counts)}})
    a.set_yticks([-i for i in range(len(old))], list(old.therapy))
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    a.set_xlabel("Programs started 2008–2019 that reached\nFDA approval (95% interval)")
    b.set_xlabel("Programs started since 2020,\nby furthest phase reached")
    for ax in (a, b):
        bare_y(ax)
    b.set_xlim(0, max(values, key=lambda v: v["programs_since_2020"])["programs_since_2020"] * 1.15)
    b.legend(handles=[matplotlib.patches.Patch(color=c, label=lab) for lab, c in PHASE_SHADES], loc="upper left",
             bbox_to_anchor=(0, -0.42), ncols=4, fontsize=journal.FLOOR, handlelength=1.0, frameon=False)
    fig.subplots_adjust(left=0.2, right=0.95, top=0.92, bottom=0.36)
    journal.letters(fig, {"a": a, "b": b})
    journal.save(fig, os.path.join(PAPER, "extended_therapy_types"), pd.DataFrame(values))


@styled
def fig4():
    """What remains: (a) every class of disease under the step that limits it, by distinct diseases and by burden, split
    by how far drugs have got (remaining_panel); (b) diseases that approved drugs treat but do not solve, and why
    (figures.not_one_drug_panel)."""
    fig = plt.figure(figsize=(journal.DOUBLE, 200 * journal.MM))
    a1 = fig.add_axes((0.25, 0.5, 0.4, 0.48))
    a2 = fig.add_axes((0.67, 0.5, 0.3, 0.48), sharey=a1)
    b = fig.add_axes((0.25, 0.15, 0.6, 0.2))
    parts = {"a": remaining_panel(a1, a2), "b": figures.not_one_drug_panel(b)}
    a2.tick_params(axis="y", labelleft=False)  # the rows are named once, left of a's first half
    journal.letters(fig, {"a": [a1, a2], "b": b})
    save(fig, 4, parts)


@styled
def extended_target_role():
    """Extended Data: what the drug programs of each disease class act on (figures.target_role_panel)."""
    fig, ax = journal.figure("double", 80 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "extended_target_role"), figures.target_role_panel(ax))


@styled
def supplementary_phases():
    """Supplementary: the share of programs advancing from each phase and the likelihood of approval (phase_panel)."""
    fig, ax = journal.figure("double", 50 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "supplementary_phases"), phase_panel(ax))


@styled
def extended_burden_route():
    """Extended Data: the disease burden each route of target selection was tried in and led to approvals in
    (figures.burden_route_panel, without the evidence-available bars)."""
    fig, ax = journal.figure("double", 80 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "extended_burden_route"), figures.burden_route_panel(ax, available=False))


@styled
def supplementary_map():
    """Supplementary: the disease map by class (figures.map_panel) and its burden by how far drugs have got
    (figures.burden_status_panel)."""
    fig = new(150)
    p = panels(fig, [["a"], ["b"]], height_ratios=[1, 1.1])
    parts = {"a": figures.map_panel(p["a"].subplots()), "b": figures.burden_status_panel(p["b"].subplots())}
    journal.letters(fig, p)
    save_as = os.path.join(PAPER, "supplementary_map")
    journal.save(fig, save_as, pd.concat([v.assign(panel=k) for k, v in parts.items()], ignore_index=True))


@styled
def supplementary_area_stops():
    """Supplementary: Fig. 1b by disease area, every stop of each area with at least AREA_MIN_STOPS stops by failure
    mode (stops_panel)."""
    fig, ax = journal.figure("double", 112 * journal.MM)
    journal.save(fig, os.path.join(PAPER, "supplementary_area_stops"), stops_panel(ax, "area"))


def main():
    for draw in (fig1, fig2, fig3, fig4, extended_entry, extended_six_year, extended_atlas,
                 extended_burden_route, extended_target_role, supplementary_map, supplementary_phases,
                 extended_model_fidelity, table1,
                 extended_therapy_types, supplementary_area_stops):
        draw()


if __name__ == "__main__":
    main()
