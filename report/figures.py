"""Report figures from the Section 1, Section 2, Section 3 and attribution outputs.

    python -m report.figures

Reads report/output/section*/ CSVs (no database access) and writes PNG and
SVG files to report/output/figures/.
"""
from __future__ import annotations

import json
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches
import matplotlib.ticker
import matplotlib.transforms
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from report import bio, frame
from report import style as journal
from report.section1 import MIN_RESOLVED_ENTITIES
from report.evidence_lines import CATEGORIES, KINDS
from report.evidence_lines import FACTS
from report import render
from report.render import S3_ENDPOINTS, S3_MAP_ROWS
from report.attribution import SUBCAUSE_LABELS
from report.stop_causes import BREAKDOWN, SUBCAUSE_NAMES
from report.target_origin import CIRCULAR_ORIGINS

OUT = os.path.join(frame.REPO, "report", "output")
FIG = os.path.join(OUT, "figures")

def styled(fn):
    """Draw fn's figure under report.style's theme, leaving the other figures' settings untouched."""
    def run(*args, **kwargs):
        with plt.rc_context(journal.RC):
            fn(*args, **kwargs)
    run.__doc__ = fn.__doc__
    return run


EFFICACY = journal.CAUSES["efficacy"]
ATTRIBUTION_COLORS = {  # report.attribution.SUBCAUSE_LABELS, in stacking order; shades of the efficacy cause color
    "not_engaged": journal.EFFICACY[1], "engaged_no_benefit": journal.EFFICACY[0], "trial_design": journal.EFFICACY[2],
    "no_engagement_data": journal.EFFICACY[3],
}


def dark(color: str) -> bool:
    """Whether white text reads better than dark text on this fill."""
    r, g, b = (int(color[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.55


def stacked(ax, y, segments, height=0.62, gap=0.004):
    """One 100% bar of (share, color, hatched) segments with small gaps, labelled where wide enough."""
    start = 0.0
    for w, color, hatched in segments:
        if w > gap:
            ax.add_patch(matplotlib.patches.Rectangle((start + gap / 2, y - height / 2), w - gap, height, facecolor=color,
                                                      hatch="////" if hatched else None,
                                                      edgecolor="white" if hatched else "none", linewidth=0))
        if w >= 0.055:
            ax.text(start + w / 2, y, f"{w:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                    color="white" if dark(color) else journal.INK,
                    bbox=dict(boxstyle="square,pad=0.25", fc=color, ec="none") if hatched else None)
        start += w


REGISTERED = {  # each registry reason (report.section1.REASON_ORDER) as the cause bar's category
    "efficacy: stated": "efficacy", "efficacy: primary endpoint not met": "efficacy",
    "PK, dose or formulation": "efficacy", "safety": "safety",
    "business or strategic (explicit)": "sponsor_decision", "sponsor decision, unspecified": "sponsor_decision",
    "enrollment, operational or regulatory": "operational", "positive readout, not advanced": "positive_not_advanced",
    "other stated reason": "unknown", "results posted, no reason stated, endpoint not assessable": "unknown",
    "results posted, mixed primary endpoint": "unknown",
    "completed, no results posted, no reason stated": "unknown", "stopped, no reason stated": "unknown",
}


@styled
def registered_vs_traced():
    """Per phase, the same stopped programs by the cause their registry reason gives and by the cause after tracing,
    each a 100% bar in the causes' colours (report.style CAUSES), shares in the segments and stops at right."""
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))
    traced = pd.read_csv(os.path.join(OUT, "stop_causes", "programs.csv"))
    entry = pd.to_datetime(traced.phase_entry).dt.year
    stopped = traced[entry.between(n["window"]["from"], n["window"]["to"]) & traced.shown.notna()]
    stopped = stopped.assign(registered=stopped.registry_reason.map(REGISTERED))
    fig, ax = journal.figure("double", 95 * journal.MM)
    ticks, labels, values, y = [], [], [], 0.0
    for phase in (1, 2, 3):
        p = stopped[stopped.phase.eq(phase)]
        ax.text(-0.01, y, f"Phase {phase}", transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontweight="bold")
        y -= 1
        for col, label in (("registered", "As registered"), ("shown", "After tracing")):
            left = 0.0
            for c, color in journal.CAUSES.items():
                k = int(p[col].eq(c).sum())
                w = k / len(p) * 100
                hatched = c == "unknown"
                ax.barh(y, w, left=left, height=0.7, color=color, hatch="////" if hatched else None,
                        edgecolor="white" if hatched else color, linewidth=0)
                if w >= 6:
                    ax.text(left + w / 2, y, f"{w:.0f}%", ha="center", va="center", fontsize=journal.FLOOR,
                            color="white" if color in (journal.CAUSES["efficacy"], journal.BLUE) else journal.INK)
                values.append({"phase": phase, "as": col, "cause": c, "stops": k, "share": k / len(p)})
                left += w
            ax.text(101, y, f"{len(p):,}", va="center", fontsize=journal.FLOOR)
            ticks.append(y)
            labels.append(label)
            y -= 1
        y -= 0.4
    ax.set_yticks(ticks, labels)
    ax.set_xlim(0, 100)
    ax.set_ylim(y + 0.6, 0.6)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel("Share of the phase's stops, by cause (stops at right)")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.legend(handles=[matplotlib.patches.Patch(facecolor=color, hatch="////" if c == "unknown" else None,
                                                edgecolor="white" if c == "unknown" else color, label=CAUSE_NAMES[c])
                       for c, color in journal.CAUSES.items()],
              loc="upper left", bbox_to_anchor=(0, -0.16), ncols=len(journal.CAUSES), fontsize=journal.FLOOR,
              handlelength=1.0)
    journal.save(fig, trend_values("stop_causes_registered_vs_traced"), pd.DataFrame(values))


BROKEN_DOWN = ("efficacy", "sponsor_decision", "safety", "operational", "positive_not_advanced")
EFFICACY_PARTS = [*ATTRIBUTION_COLORS, "not_attributed"]  # why efficacy failed, from the efficacy attribution
GRAY_PARTS = ("not_stated", "no_engagement_data", "not_attributed")
LIKELY_ONLY = "cause_likely"  # a stop whose cause is the model's likely cause has no subcause


# Every disease class (preclin.disease_class) by its name in every figure, in the order figures list them: inherited
# classes, then complex and acquired, then cancer and infection
CLASS_NAMES = {"chromosomal": "Chromosomal", "mendelian_gene_unknown": "Mendelian, gene unknown",
               "monogenic": "Monogenic", "mendelian_heterogeneous": "Mendelian, several genes",
               "complex_with_monogenic_forms": "Complex, rare monogenic forms", "complex": "Complex",
               "acquired": "Acquired", "cancer": "Cancer", "infectious": "Infectious disease"}
CLASS_ROWS = {c: CLASS_NAMES[c] for c in CLASS_NAMES  # classes with at least 50 Phase 2 and 3 stops
              if c in ("monogenic", "mendelian_heterogeneous", "complex_with_monogenic_forms", "complex", "acquired",
                       "cancer", "infectious")}


@styled
def stop_causes_by_phase():
    """Why Phase 1, 2 and 3 programs stop: each phase's stops by cause (sourced or likely), then each cause's stops by
    subcause in one panel per phase (for efficacy, what the evidence shows about target engagement), solid where the
    text or a source states the subcause and pale where the search finds it only likely. Every panel sums to its
    segment of the cause bar."""
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))
    d = pd.read_csv(os.path.join(OUT, "stop_causes", "programs.csv"))
    d = d[pd.to_datetime(d.phase_entry).dt.year.between(n["window"]["from"], n["window"]["to"]) & d.shown.notna()]
    d = d.assign(part=d.subcause.where(d.cause.eq(d.shown), LIKELY_ONLY),
                 likely=d.get("subcause_support", pd.Series(index=d.index, dtype=object)).eq("likely"))
    orders = {"efficacy": [x for x in [*EFFICACY_PARTS, LIKELY_ONLY] if d[d.shown.eq("efficacy")].part.eq(x).any()]}
    for c in BROKEN_DOWN[1:]:
        share = d[d.shown.eq(c)].part.value_counts()
        named = [x for x in BREAKDOWN[c] if x not in ("other_stated", "not_stated")]
        orders[c] = [x for x in sorted(named, key=lambda x: -share.get(x, 0)) + ["other_stated", "not_stated", LIKELY_ONLY]
                     if share.get(x, 0)]  # a subcause no stop of the cause has is left out
    names = {**SUBCAUSE_NAMES, **{k: v[1] for k, v in SUBCAUSE_LABELS.items()}, "not_attributed": "Not attributed",
             LIKELY_ONLY: "Cause likely, not sourced"}
    sizes = [len(orders[c]) for c in BROKEN_DOWN]
    fig = plt.figure(figsize=(journal.DOUBLE, min(1.2 + 0.13 * sum(sizes) + 0.32 * len(BROKEN_DOWN), journal.MAX_HEIGHT)),
                     layout="constrained")
    grid = fig.add_gridspec(1 + len(BROKEN_DOWN), 3, height_ratios=[0.13 * 10, *(0.13 * k + 0.35 for k in sizes)])
    ax = fig.add_subplot(grid[0, :])
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.4, 3.0)
    ax.axis("off")
    values = []
    for k, phase in enumerate((1, 2, 3)):
        shown = d[d.phase.eq(phase)].shown
        y = 2.5 - k * 0.9
        stacked(ax, y, [(float((shown == c).mean()), col, c == "unknown") for c, col in journal.CAUSES.items()])
        ax.text(-0.01, y + 0.03, f"Phase {phase}", ha="right", va="bottom", fontweight="bold")
        ax.text(-0.01, y - 0.02, f"{len(shown):,} programs", ha="right", va="top", fontsize=journal.FLOOR)
        values += [{"phase": phase, "cause": c, "part": None, "programs": int((shown == c).sum()),
                    "share": float((shown == c).mean())} for c in journal.CAUSES]
    ax.legend(handles=[matplotlib.patches.Patch(facecolor=col, edgecolor="white",
                                                hatch="////" if c == "unknown" else None, label=CAUSE_NAMES[c])
                       for c, col in journal.CAUSES.items()],
              fontsize=journal.FLOOR, loc="upper left", handlelength=1.0, handleheight=1.0, columnspacing=1.2,
              ncol=3, bbox_to_anchor=(0, 0.2))
    for i, cause in enumerate(BROKEN_DOWN):
        order = orders[cause]
        for j, phase in enumerate((1, 2, 3)):
            g = d[d.shown.eq(cause) & d.phase.eq(phase)]
            ax = fig.add_subplot(grid[1 + i, j])
            y = np.arange(len(order))[::-1]
            for yi, x in zip(y, order):
                part = g[g.part.eq(x)]
                w, w_likely = len(part) / max(len(g), 1), part.likely.sum() / max(len(g), 1)
                gray = x in (*GRAY_PARTS, LIKELY_ONLY)
                ax.add_patch(matplotlib.patches.Rectangle((0, yi - 0.34), w - w_likely, 0.68, linewidth=0,
                                                          facecolor=journal.LIGHT if gray else journal.CAUSES[cause]))
                ax.add_patch(matplotlib.patches.Rectangle((w - w_likely, yi - 0.34), w_likely, 0.68, linewidth=0,
                                                          facecolor=journal.CAUSES[cause], alpha=0.35))
                ax.text(w + 0.02, yi, f"{w:.0%}  ({len(part):,})", va="center", fontsize=journal.FLOOR)
                values.append({"phase": phase, "cause": cause, "part": x, "programs": len(part), "share": w,
                               "likely": int(part.likely.sum())})
            ax.set_yticks(y, [names[x] for x in order] if j == 0 else [""] * len(order), fontsize=journal.FLOOR)
            ax.set_xlim(0, 1.3)
            ax.set_ylim(-0.6, len(order) - 0.4)
            ax.tick_params(length=0)
            ax.set_xticks([])
            for side in ax.spines.values():
                side.set_visible(False)
            ax.text(0, len(order) - 0.3, (CAUSE_NAMES[cause] if j == 0 else "") + f"\nPhase {phase} ({len(g):,})",
                    va="bottom", fontsize=journal.FLOOR, fontweight="bold")
    journal.save(fig, trend_values("stop_causes_by_phase"), pd.DataFrame(values))


@styled
def approval_likelihood():
    """Likelihood of FDA approval from Phase 1 by disease area (a) and by modality (b), with 95% intervals; a black
    tick is BIO's estimate for 2011 to 2020 (report.bio). The highest stratum of each panel is blue. A stratum with
    too few entities resolved in a phase for an LOA (report.section1) is a row below the others with no bar, naming
    the phase and its count of resolved entities."""
    fig, axes = journal.figure("double", 105 * journal.MM, ncols=2)
    values = []
    for ax, csv, ref, letter in zip(axes, ("loa_by_area.csv", "loa_by_modality.csv"), (bio.AREA_LOA, bio.MODALITY_LOA),
                                    "ab"):
        all_rows = pd.read_csv(os.path.join(OUT, "section1", csv))
        df = all_rows.dropna(subset=["loa"]).sort_values("loa")
        unest = all_rows[all_rows.loa.isna()].sort_values("n_entities")
        y = np.arange(len(df)) + len(unest)
        top = df.loa.idxmax()
        ax.barh(y, df.loa * 100, height=0.62, linewidth=0,
                color=[journal.BLUE if i == top else journal.NEUTRAL for i in df.index])
        ax.errorbar(df.loa * 100, y, xerr=[(df.loa - df.loa_lo) * 100, (df.loa_hi - df.loa) * 100], fmt="none",
                    ecolor=journal.INK, elinewidth=0.75, capsize=0)
        for yi, r in zip(y, df.itertuples()):
            if r.label in ref:
                ax.plot([ref[r.label]] * 2, [yi - 0.38, yi + 0.38], color=journal.INK, linewidth=1.5)
            ax.text(max(r.loa_hi * 100, ref.get(r.label, 0)) + 1.0, yi, f"{r.loa:.1%}", va="center",
                    fontsize=journal.FLOOR)
            values.append({"panel": letter, "stratum": r.label, "loa": r.loa, "lo": r.loa_lo, "hi": r.loa_hi,
                           "bio": ref.get(r.label)})
        for yi, r in zip(range(len(unest)), unest.itertuples()):
            phase = next(ph for ph in (3, 2, 1) if getattr(r, f"ph{ph}_n_entities_resolved") < MIN_RESOLVED_ENTITIES)
            if r.label in ref:
                ax.plot([ref[r.label]] * 2, [yi - 0.38, yi + 0.38], color=journal.INK, linewidth=1.5)
            n = getattr(r, f"ph{phase}_n_entities_resolved")
            ax.text(ref.get(r.label, 0) + 1.0, yi, f"too few Phase {phase} outcomes ({n} drugs)", va="center",
                    fontsize=journal.FLOOR)
            values.append({"panel": letter, "stratum": r.label, "loa": None, "lo": None, "hi": None,
                           "bio": ref.get(r.label)})
        y = np.concatenate([np.arange(len(unest)), y])
        df = pd.concat([unest, df])
        ax.set_yticks(y, [stratum_name(l) for l in df.label])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_xlim(0, 36)
        ax.set_ylim(-0.6, len(df) - 0.4)
        ax.set_xlabel("Approval from Phase 1 (%)")
    journal.letters(fig, dict(zip("ab", axes)))
    journal.save(fig, trend_values("approval_likelihood"), pd.DataFrame(values))


BY_AREA_LINES = {"g3": "Human genetics", "mouse_genetics": "Mouse genetics"}


@styled
def genetics_by_area():
    """Relative success of human genetics and of mouse genetics in each disease-area group, one panel each; a
    group with too few programs carrying the line to estimate shows its count instead of a dot."""
    df = pd.read_csv(os.path.join(OUT, "section2", "relative_success_by_area.csv"))
    pooled = pd.read_csv(os.path.join(OUT, "section2", "relative_success.csv")).set_index("feature")
    groups = list(df[df.feature.eq("g3")].sort_values("rs", na_position="first").group_label)
    labels = [*groups, "All areas"]
    y = np.arange(len(labels))
    fig, axes = journal.figure("double", (6 * len(labels) + 30) * journal.MM, ncols=len(BY_AREA_LINES), sharey=True)
    values = []
    for ax, (feature, title) in zip(axes, BY_AREA_LINES.items()):
        d = df[df.feature.eq(feature)].set_index("group_label").reindex(groups)
        p = pooled.loc[feature]
        rs, lo, hi = [*d.rs, p.rs], [*d.rs_lo, p.rs_lo], [*d.rs_hi, p.rs_hi]
        n = [*d.n_with.fillna(0).astype(int), int(p.n_with)]
        for yi in y:
            values.append({"line": title, "group": labels[yi], "rs": rs[yi], "lo": lo[yi], "hi": hi[yi], "n": n[yi]})
            if pd.isna(rs[yi]):
                ax.text(0.05, yi, f"too few to estimate (n={n[yi]:,})", va="center", fontsize=journal.FLOOR)
                continue
            last = yi == len(labels) - 1
            ax.plot([np.log2(lo[yi]), np.log2(hi[yi])], [yi, yi], color=journal.INK, linewidth=0.75)
            ax.plot(np.log2(rs[yi]), yi, "o", markersize=4.5 if last else 3.5,
                    color=journal.INK if last else journal.BLUE, zorder=3)
            ax.text(max(np.log2(hi[yi]), 0) + 0.08, yi, f"{rs[yi]:.2f}× (n={n[yi]:,})", va="center",
                    fontsize=journal.FLOOR)
        ax.axvline(0, color=journal.INK, linewidth=0.5)
        ticks = [0.5, 1, 2, 4, 8]
        ax.set_xticks(np.log2(ticks), [f"{t:g}×" for t in ticks])
        ax.set_xlim(np.log2(0.4), np.log2(14))
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlabel("Relative success in reaching approval (95% CI)")
    axes[0].set_yticks(y, labels)
    axes[0].get_yticklabels()[-1].set_fontweight("bold")
    journal.save(fig, trend_values("genetics_by_area"), pd.DataFrame(values))


COMMITMENT_ROWS = {  # (panel, label) -> row label, in drawing order; None leaves a gap
    ("sponsor", "reported"): "As reported", ("sponsor", "size_tier"): "+ sponsor size",
    ("sponsor", "own_baseline"): "+ each large sponsor compared with itself", None: None,
    ("tier", "top20"): "20 largest sponsors only", ("tier", "21-100"): "Sponsors ranked 21–100 only",
    ("tier", "smaller"): "Smaller sponsors only"}
READOUT_ROWS = {"advanced_overall": "Advanced", "met_readout": "Met primary endpoint",
                "advanced_if_met": "Advanced after a met endpoint", "advanced_if_not_met": "Advanced after a miss"}


@styled
def sponsor_confound():
    """The Phase 2 genetics risk ratio under sponsor adjustments and within sponsor-size tiers (a), each large sponsor's
    genetically supported against other programs (b) and the advantage split at the Phase 2 readout (c), one panel above
    the next, as the report's caption letters them."""
    c = pd.read_csv(os.path.join(OUT, "section3", "commitment.csv")).set_index(["panel", "label"])
    w = pd.read_csv(os.path.join(OUT, "section3", "within_sponsor.csv"))
    fig, (a, b, cc) = journal.figure("double", 235 * journal.MM, nrows=3, height_ratios=[7, 16, 5])
    values = []
    rows, ticks, labels, y = [], [], [], len(COMMITMENT_ROWS)
    for key, label in COMMITMENT_ROWS.items():
        y -= 1
        if key is None or key not in c.index or pd.isna(c.loc[key, "rr"]):
            continue
        r = c.loc[key]
        rows.append((y, r.rr, r.lo, r.hi, journal.INK if key[0] == "sponsor" and key[1] == "reported" else
                     journal.BLUE if key[0] == "sponsor" else journal.MID, True))
        ticks.append(y)
        labels.append(f"{label} (n={int(r.n):,})")
        values.append({"panel": "a", "row": label, "rr": r.rr, "lo": r.lo, "hi": r.hi, "n": int(r.n)})
    forest(a, rows, lim=(0.5, 4))
    a.set_yticks(ticks, labels)
    a.set_xlabel("Risk ratio of advancing from Phase 2 within 4 years,\ngenetics for the disease vs none")
    a.set_title("Sponsor size", loc="left", fontweight="bold")
    rows, ticks, labels = [], [], []
    for i, (key, label) in enumerate(READOUT_ROWS.items()):
        if ("readout", key) not in c.index or pd.isna(c.loc[("readout", key), "rr"]):
            continue
        r, yy = c.loc[("readout", key)], len(READOUT_ROWS) - 1 - i
        rows.append((yy, r.rr, r.lo, r.hi, journal.INK if key == "advanced_overall" else journal.BLUE, True))
        ticks.append(yy)
        labels.append(f"{label} (n={int(r.n):,})")
        values.append({"panel": "c", "row": label, "rr": r.rr, "lo": r.lo, "hi": r.hi, "n": int(r.n)})
    forest(cc, rows, lim=(0.5, 4))
    cc.set_yticks(ticks, labels)
    cc.set_xlabel("Risk ratio, genetics for the disease vs none")
    cc.set_title("At the first Phase 2 efficacy readout", loc="left", fontweight="bold")
    w = w.assign(gap=w.s4_with - w.s4_without).sort_values("gap").reset_index(drop=True)
    for i, r in w.iterrows():
        b.plot([100 * r.s4_without, 100 * r.s4_with], [i, i], color=journal.BLUE if r.gap > 0 else journal.MID,
               linewidth=1, alpha=0.6)
        b.scatter(100 * r.s4_without, i, s=0.4 * (10 + (r.programs - r["with"])), color=journal.NEUTRAL,
                  edgecolor="white", linewidth=0.3, zorder=3)
        b.scatter(100 * r.s4_with, i, s=0.4 * (10 + 5 * r["with"]), color=journal.BLUE, edgecolor="white",
                  linewidth=0.3, zorder=4)
        values.append({"panel": "b", "row": i, "s4_without": r.s4_without, "s4_with": r.s4_with,
                       "programs": r.programs, "with": r["with"]})
    b.set_yticks([])
    b.spines["left"].set_visible(False)
    b.set_xlim(-2, 102)
    b.set_xlabel("Phase 2 programs that advanced within 4 years (%)")
    b.set_title(f"Within each large sponsor: higher at {int((w.gap > 0).sum())} of {len(w)}", loc="left",
                fontweight="bold")
    b.scatter([], [], s=16, color=journal.BLUE, label="Genetic evidence for the disease")
    b.scatter([], [], s=16, color=journal.NEUTRAL, label="The sponsor's other programs")
    b.legend(loc="center right")
    journal.letters(fig, {"a": a, "b": b, "c": cc})
    journal.save(fig, trend_values("sponsor_confound"), pd.DataFrame(values))


@styled
def genetic_strength():
    """Likelihood of approval from Phase 1 by the strength of human genetic support before entry, 95% intervals."""
    df = pd.read_csv(os.path.join(OUT, "section2", "genetic_strength.csv"))
    names = dict(FACTS["genetic_strength"].values)
    fig, ax = journal.figure("double", 55 * journal.MM)
    y = np.arange(len(df))[::-1]
    ax.barh(y, df.loa * 100, height=0.6, linewidth=0,
            color=[journal.NEUTRAL if b == "none" else journal.BLUE for b in df.band])
    ax.errorbar(df.loa * 100, y, xerr=[(df.loa - df.loa_lo) * 100, (df.loa_hi - df.loa) * 100],
                fmt="none", ecolor=journal.INK, elinewidth=0.75, capsize=0)
    for yi, (v, hi, n) in zip(y, zip(df.loa, df.loa_hi, df.n_programs)):
        ax.text(hi * 100 + 0.4, yi, f"{v:.1%} (n={n:,})", va="center", fontsize=journal.FLOOR)
    ax.set_yticks(y, [textwrap.fill(names[b].split(":")[0], 30) for b in df.band])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Likelihood of FDA approval from Phase 1 (%), 95% CI")
    ax.set_ylabel("Human genetic support before entry")
    journal.save(fig, trend_values("genetic_strength"), df)


# Marks are coloured by what the evidence is about: the target, the drug, or (target safety risk) the target's safety.
# The three pass the palette validator's colour-vision and contrast checks; headings and labels name each block and
# kind, so colour never carries identity alone.
ABOUT_COLORS = {"target": journal.BLUE, "drug": journal.GREEN, "safety": journal.CAUSES["safety"]}


# The Section 3 evidence map's colours, by the kind of evidence of each row: the evidence groups' colours
# (GROUP_COLORS), the target's safety risk neutral
CATEGORY_COLORS = {"human_genetics": journal.BLACK, "tumour_genetics": journal.BLACK, "diseased_tissue": journal.ORANGE,
                   "animal": journal.GREEN, "safety_risk": journal.MID, "precedent": journal.PURPLE}
# Section 3 evidence-map rows by the category whose colour they take
S3_GROUP = {"g3": "human_genetics", "gwas": "human_genetics", "gwas_strong": "human_genetics",
            "gwas_mid": "human_genetics", "gwas_weak": "human_genetics", "mendelian": "human_genetics",
            "mendelian_strong": "human_genetics", "somatic": "tumour_genetics", "somatic_concordant": "tumour_genetics",
            "mgi": "animal", "mgi_strong": "animal", "expression": "diseased_tissue", "reactome": "human_genetics",
            "b1": "precedent", "precedent": "precedent", "pan_essential": "safety_risk", "constrained": "safety_risk",
            "ko_lethal": "safety_risk"}
MIN_G3_TRIALS = 10  # endpoint classes with fewer genetically supported trials are left out of the figure


@styled
def s3_evidence_map():
    """Each registered rule's adjusted risk ratio of a Phase 2 program advancing within 4 years, with the programs
    carrying it, the share of them that advanced and their share of all advancers."""
    df = pd.read_csv(os.path.join(OUT, "section3", "evidence_map.csv"))
    df = df[df.scope == "C2"].set_index("feature")
    rows = [f for f in S3_MAP_ROWS if pd.notna(df.at[f, "rr"])]
    fig, ax = journal.figure("double", (5 * len(rows) + 25) * journal.MM)
    for i, f in enumerate(rows):
        y = len(rows) - 1 - i
        r = df.loc[f]
        color = CATEGORY_COLORS[S3_GROUP[f]]
        ax.plot([np.log2(r.lo), np.log2(r.hi)], [y, y], color=color, linewidth=1.0)
        ax.plot(np.log2(r.rr), y, "o", color=color, markersize=3.5, markeredgecolor="white", markeredgewidth=0.5)
        ax.text(3.15, y, f"{int(r.n):,}", va="center", ha="right", fontsize=journal.FLOOR)
        ax.text(3.9, y, f"{r.ppv:.0%}", va="center", ha="right", fontsize=journal.FLOOR)
        ax.text(4.75, y, f"{r.coverage:.0%}", va="center", ha="right", fontsize=journal.FLOOR)
    for x, head in ((3.15, "Programs"), (3.9, "Advanced"), (4.75, "Share of all\nadvancers")):
        ax.text(x, len(rows) - 0.45, head, ha="right", va="bottom", fontsize=journal.FLOOR)
    ax.set_ylim(-0.6, len(rows) + 0.3)
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    ticks = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(np.log2(ticks), [f"{t:g}×" for t in ticks])
    ax.set_xlim(np.log2(0.2), 4.85)
    ax.spines["bottom"].set_bounds(np.log2(0.2), np.log2(4))
    ax.set_yticks(range(len(rows)), [df.at[f, "label"] for f in rows][::-1])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Risk ratio of reaching Phase 3 or approval within 4 years of Phase 2 entry, adjusted; bars: 95% CI")
    journal.save(fig, trend_values("s3_evidence_map"), df.loc[rows].reset_index())


@styled
def s3_endpoints():
    """For each primary-endpoint class, the share of trials whose primary endpoint was not met without and with
    germline genetics for the disease."""
    df = pd.read_csv(os.path.join(OUT, "section3", "endpoint_classes.csv"))
    df = df[(df.scope == "all") & df.endpoint_class.isin(S3_ENDPOINTS) & (df.n >= MIN_G3_TRIALS)] \
        .set_index("endpoint_class")
    order = [c for c in S3_ENDPOINTS if c in df.index]
    fig, ax = journal.figure("double", (6 * len(order) + 25) * journal.MM)
    for i, c in enumerate(order):
        y = len(order) - 1 - i
        r = df.loc[c]
        ax.plot([r.rate_without * 100, r.ppv * 100], [y, y], color=journal.LIGHT, linewidth=2, solid_capstyle="round")
        ax.plot(r.rate_without * 100, y, "o", color=journal.NEUTRAL, markersize=4.5, markeredgecolor="white",
                markeredgewidth=0.5)
        ax.plot(r.ppv * 100, y, "o", color=journal.BLUE, markersize=4.5, markeredgecolor="white", markeredgewidth=0.5)
        ax.text(101, y, f"{int(r.n):,} / {int(r.n_cohort):,}", va="center", fontsize=journal.FLOOR)
    ax.text(101, len(order) - 0.45, "Trials with genetics\n/ all trials", va="bottom", fontsize=journal.FLOOR)
    ax.set_ylim(-0.6, len(order) + 0.3)
    ax.set_yticks(range(len(order)), [S3_ENDPOINTS[c] for c in order][::-1])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Primary endpoint not met (%): grey, no germline genetics for the disease; blue, with it")
    journal.save(fig, trend_values("s3_endpoints"), df.loc[order].reset_index())


@styled
def s3_specificity():
    """Share of Phase 2 programs advancing within four years by where the target's germline genetic evidence lay,
    outside (a) and inside (b) oncology, with 95% Wilson intervals."""
    n = json.load(open(os.path.join(OUT, "section3", "numbers.json")))
    names = {"g0": "None (G0)", "g1": "Unrelated diseases only (G1)", "g2": "Related disease only (G2)",
             "g3": "The program's disease (G3)"}
    fig, axes = journal.figure("double", 60 * journal.MM, ncols=2, sharex=True)
    values = []
    for ax, lv, title in zip(axes, (n["h1"], n["levels_onc"]), ("Non-oncology", "Oncology")):
        rows = [(k, lv[k]["ppv"], lv[k]["n"], lv[k].get("rr")) for k in ("g0", "g1", "g2", "g3")]
        y = np.arange(len(rows))[::-1]
        lo, hi = np.array([proportion_confint(round(v * m), m, method="wilson") for _, v, m, _ in rows]).T
        ax.barh(y, [100 * v for _, v, _, _ in rows], height=0.6, linewidth=0,
                color=[journal.NEUTRAL, journal.NEUTRAL, journal.NEUTRAL, journal.BLUE])
        ax.errorbar([100 * v for _, v, _, _ in rows], y, xerr=[100 * (np.array([v for _, v, _, _ in rows]) - lo),
                                                              100 * (hi - np.array([v for _, v, _, _ in rows]))],
                    fmt="none", ecolor=journal.INK, elinewidth=0.75, capsize=0)
        for yi, (k, v, m, rr), l, h in zip(y, rows, lo, hi):
            ax.text(100 * h + 1, yi, f"{v:.0%}" + ("" if rr is None else f"  ({rr:.2f}× G0)"), va="center",
                    fontsize=journal.FLOOR)
            values.append({"panel": title, "level": k, "share": v, "lo": l, "hi": h, "programs": m, "rr_vs_g0": rr})
        ax.set_yticks(y, [f"{names[k]}, {m:,}" for k, _, m, _ in rows])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlim(0, 60)
        ax.set_xlabel("Phase 2 programs advancing within 4 years (%, 95% interval)")
    axes[1].set_yticklabels([])
    journal.save(fig, trend_values("s3_specificity"), pd.DataFrame(values))







RATIO_LIM = (np.log2(0.2), np.log2(5))  # the ratio charts' log2 axis: 0.2× to 5×


def ratio_interval(ax, y: float, rr: float, lo: float, hi: float, n: float, color: str) -> None:
    """One ratio and its 95% interval on a ratio chart, with the ratio and n to the right: a filled dot is an interval
    clear of 1, and an interval that runs past the axis ends in an arrowhead at its edge."""
    ax.plot([np.log2(max(lo, 0.2)), np.log2(min(hi, 5))], [y, y], color=color, linewidth=1.0)
    for end, beyond, mark in ((RATIO_LIM[0], lo < 0.2, "<"), (RATIO_LIM[1], hi > 5, ">")):
        if beyond:
            ax.plot(end, y, mark, markersize=3, color=color, clip_on=False)
    ax.plot(np.log2(rr), y, "o", markersize=3.5, color=color, markeredgewidth=0.8,
            markerfacecolor=color if lo > 1 or hi < 1 else "white", markeredgecolor=color)
    ax.text(RATIO_LIM[1] + 0.1, y, f"{rr:.2f}×", va="center", fontsize=journal.FLOOR)
    ax.text(RATIO_LIM[1] + 0.85, y, f"n={n:,.0f}", va="center", fontsize=journal.FLOOR)


def ratio_axis(ax, label: str) -> None:
    ticks = [0.25, 0.5, 1, 2, 4]
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    ax.set_xticks(np.log2(ticks), [f"{t:g}×" for t in ticks])
    ax.set_xlim(RATIO_LIM[0], RATIO_LIM[1] + 2.0)  # room right of the axis for the ratio and n
    ax.spines["bottom"].set_bounds(*RATIO_LIM)
    ax.set_xlabel(label)


RATIO_LIM_JOURNAL = (0.25, 4)  # evidence_translates, as Fig. 4a
# Target-literature rows shown by count alone: published clinical observations, whose precision against the adjudicated
# set (0.28, on 7 confirmed pairs) is too low and too uncertain for an observed or corrected estimate to mean anything.
COUNTS_ONLY = {"tl_clinical"}


@styled
def evidence_translates():
    """Relative success to approval from any phase for each kind of evidence and the values of its chart fact
    (report.evidence_lines.chart_rows), on US-developed programs with every stop a failure, under one heading per broad
    category, drawn as Fig. 4a is: blue a 95% range above 1, vermilion below 1, black across it, filled when clear of 1. Only rows with an estimate are
    drawn; every line tried is in the appendix table. A range that runs past the axis ends in an arrowhead at its edge.
    A #154 target-literature row (‡) draws its estimate corrected for the search's coverage and precision
    (report.evidence_analysis.corrected), and its label gives the coverage; a row in COUNTS_ONLY shows its count and
    no estimate."""
    lines = pd.read_csv(os.path.join(OUT, "evidence_analysis", "chart.csv"))
    lines = lines[lines.failure.eq("all") & (lines.estimated.eq(True) | lines.column.isin(COUNTS_ONLY))].reset_index(drop=True)
    labels = [textwrap.fill(r.label + (" ‡" if r.column in COUNTS_ONLY or ("rs_corr" in lines.columns and
                                                                          pd.notna(r.rs_corr)) else ""), 62,
                            initial_indent="   " if r.level == "value" else "",
                            subsequent_indent="   " if r.level == "value" else "")
              for r in lines.itertuples()]
    ys, y, prev, last_lines = [], 0.0, None, 1
    for i, (r, label) in enumerate(zip(lines.itertuples(), labels)):
        lines_here = label.count("\n") + 1
        if i:
            y -= (2.6 if r.category != prev else 0.55) + 0.5 * (last_lines + lines_here)
        prev, last_lines = r.category, lines_here
        ys.append(y)
    # 3.4 mm a row, closer where that would run past the page
    height = min((abs(ys[-1]) + 4) * 3.4 * journal.MM, journal.MAX_HEIGHT)
    fig = plt.figure(figsize=(journal.DOUBLE, height))
    ax = fig.add_axes([0.5, 0.9 * journal.MM * 12 / height, 0.32, 1 - 22 * journal.MM / height])
    has_corr = "rs_corr" in lines.columns
    lim = np.log2(RATIO_LIM_JOURNAL)
    values = []
    for yi, r in zip(ys, lines.itertuples()):
        if r.column in COUNTS_ONLY:
            ax.text(lim[1] + 0.08, yi, f"n = {r.exposed:,.0f}, count only", va="center", fontsize=journal.FLOOR)
            continue
        corr = has_corr and pd.notna(r.rs_corr)
        rr, lo, hi = (r.rs_corr, r.rs_corr_lo, r.rs_corr_hi) if corr else (r.rs_rs, r.rs_rs_lo, r.rs_rs_hi)
        color = journal.BLUE if lo > 1 else journal.VERMILION if hi < 1 else journal.INK
        a, b = max(np.log2(lo), lim[0]), min(np.log2(hi), lim[1])
        ax.plot([a, b], [yi, yi], color=color, linewidth=1.0)
        for edge, past, mark in ((lim[0], np.log2(lo) < lim[0], "<"), (lim[1], np.log2(hi) > lim[1], ">")):
            if past:
                ax.plot(edge, yi, mark, color=color, markersize=3.5)
        ax.plot(np.log2(rr), yi, "o", markersize=4, color=color, markerfacecolor=color if lo > 1 or hi < 1 else "white",
                markeredgewidth=0.9)
        ax.text(lim[1] + 0.08, yi, f"{rr:.2f}× ({lo:.2f}–{hi:.2f})", va="center", fontsize=journal.FLOOR)
        values.append({"row": r.column, "label": r.label, "rr": rr, "lo": lo, "hi": hi, "corrected": corr,
                       "exposed": r.exposed})
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    rows = matplotlib.transforms.blended_transform_factory(fig.transFigure, ax.transData)
    for yi, r, label in zip(ys, lines.itertuples(), labels):
        ax.text(0.01, yi, label, transform=rows, va="center", fontsize=journal.FLOOR, linespacing=1.1,
                fontweight="normal" if r.level == "value" else "bold")
    for category, title in CATEGORIES.items():
        first = next(((yi, label) for yi, r, label in zip(ys, lines.itertuples(), labels) if r.category == category),
                     None)
        if first is not None:  # just above the category's first row, however many lines its label takes
            yi, label = first
            ax.text(0.01, yi + 0.5 * (label.count("\n") + 1) + 0.6, title, transform=rows, fontweight="bold",
                    fontsize=journal.BASE, va="bottom")
    ax.axvline(0, color=journal.INK, linewidth=0.75)
    xt = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(np.log2(xt), [f"{x:g}×" for x in xt])
    ax.set_xlim(*lim)
    ax.set_ylim(ys[-1] - 1.2, ys[0] + 2.4)
    ax.set_xlabel("Approval with the evidence against without it")
    journal.save(fig, trend_values("evidence_translates"), pd.DataFrame(values))


# Evidence lines whose stops are what an outcome's label was read from: published human engagement is the evidence the
# efficacy attribution judges engagement on, so it cannot be tested against stops where the target was never reached.
CIRCULAR = {("lit_human_engagement", "stop_not_reached")}


# Blocks of the stop-ratio charts: each stop outcome (report.evidence_analysis.stop_outcomes) with its heading and the
# colour its intervals take (None: the colour of what the evidence line is about, as in evidence_translates)
EFFICACY_BLOCKS = [("stop_not_reached", "Stopped for efficacy: the target was never adequately reached", None),
                   ("stop_no_benefit", "Stopped for efficacy: the target was reached and the disease did not respond",
                    None)]
EFFICACY_ROWS = {"validated_at_entry": ("Validated at entry: a drug on the target approved for this disease", "target"),
                 "g3": ("Human genetics", "target"), "somatic": ("Tumour genetics", "target"),
                 "mouse_genetics": ("Mouse genetics shows the disease", "target"),
                 "expression": ("RNA change in diseased tissue", "target"),
                 "approved_other_disease": ("A drug on the target approved for another disease", "target"),
                 "area_measured": ("Drug binding measured", "drug"),
                 "lit_animal_disease": ("A non-genetic change to the target alters a disease model (the program's own drug)",
                                        "target"),
                 "lit_animal_healthy": ("Pharmacokinetics or target engagement measured in healthy animals", "drug"),
                 "lit_human_engagement": ("Drug shown to engage its target in people", "drug")}
# The safety lines (report.evidence_lines.SAFETY) against safety stops and, as a control, efficacy stops
SAFETY_BLOCKS = [("stop_safety", "Stopped for safety", ABOUT_COLORS["safety"]),
                 ("stop_efficacy", "Stopped for efficacy (control: safety evidence should not predict it)",
                  journal.MID)]
SAFETY_ROWS = {"liability": ("People rarely carry broken copies of the gene, or mice lacking it die before weaning",
                             "safety"),
               "ko_vital_organ": ("Mutant mice show any abnormality in a vital organ system", "safety"),
               "earlier_safety_stop": ("An earlier drug on the same target stopped for safety", "safety"),
               "poor_selectivity": ("The drug binds another protein within 10-fold of its target", "safety")}


@styled
def stop_ratios(blocks: list, lines: dict, name: str) -> None:
    """The adjusted risk ratio of each stop outcome of `blocks` with each evidence line of `lines` against without it,
    Phase 1-3 entries (report.evidence_analysis.stop_risk), drawn as evidence_translates draws approval: a filled dot
    is a 95% interval clear of 1, and an interval past the axis ends in an arrowhead. A line whose stops are what the
    outcome's label was read from (CIRCULAR), or with too few stops, says so in place of an interval."""
    df = pd.read_csv(os.path.join(OUT, "evidence_analysis", "stop_risk.csv"))
    df = df[df.estimated.eq(True)].set_index("column")
    shown = [c for c in lines if c in df.index]
    rows, y = [], 0.0  # (y, label, is heading, outcome, colour, line)
    for b, (outcome, heading, color) in enumerate(blocks):
        y -= 1.5 if b else 0
        rows.append((y, heading, True, outcome, color, None))
        for c in shown:
            y -= 1
            rows.append((y, lines[c][0], False, outcome, color or ABOUT_COLORS[lines[c][1]], c))
    fig, ax = journal.figure("double", 0.24 * len(rows) + 0.7)
    values = []
    for yi, _, heading, outcome, color, c in rows:
        if heading:
            continue
        rr, lo, hi = (df.at[c, f"{outcome}_{k}"] for k in ("rr", "lo", "hi"))
        if (c, outcome) in CIRCULAR or pd.isna(rr):
            ax.text(0, yi, "not testable" if (c, outcome) in CIRCULAR else "too few stops", ha="center",
                    va="center", fontsize=journal.FLOOR, style="italic")
        else:
            ratio_interval(ax, yi, rr, lo, hi, df.at[c, "exposed"], color)
        values.append({"outcome": outcome, "line": c, "rr": rr, "lo": lo, "hi": hi, "exposed": df.at[c, "exposed"],
                       "drawn": (c, outcome) not in CIRCULAR and pd.notna(rr)})
    ratio_axis(ax, "How often programs with the evidence stopped for that reason,\nrelative to those without (95% range)")
    ax.set_yticks([r[0] for r in rows], [textwrap.fill(r[1], 70 if r[2] else 52) for r in rows])
    for t, r in zip(ax.get_yticklabels(), rows):
        t.set_fontweight("bold" if r[2] else "normal")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(rows[-1][0] - 0.7, rows[0][0] + 0.7)
    journal.save(fig, trend_values(name), pd.DataFrame(values))


# The stop drill-down's segments: (key, label, colour, hatched); the first segment of each bar is the next bar's whole.
# Causes in report.style CAUSES; efficacy's reasons in its EFFICACY shades, darkest where the target is not causal,
# unresolved efficacy pale and hatched.
DRILL = [
    ("shown", "All Phase 2–3 stops", [
        ("efficacy", "Efficacy", journal.CAUSES["efficacy"], False),
        ("sponsor_decision", "Sponsor decision", journal.CAUSES["sponsor_decision"], False),
        ("positive_not_advanced", "Positive result, not taken forward", journal.CAUSES["positive_not_advanced"], False),
        ("operational", "Operational", journal.CAUSES["operational"], False),
        ("safety", "Safety", journal.CAUSES["safety"], False), ("unknown", "Unknown", journal.CAUSES["unknown"], True)]),
    ("efficacy", "Stopped for efficacy", [
        ("engaged_no_benefit", "Engaged the target, no benefit", journal.EFFICACY[0], False),
        ("not_engaged", "Never engaged", journal.EFFICACY[1], False),
        ("trial_design", "Trial couldn't answer", journal.EFFICACY[2], False),
        ("no_engagement_data", "Engagement never measured", journal.EFFICACY[3], True),
        ("not_examined", "Not examined", journal.LIGHT, False)]),
    ("engaged", "Engaged the target, no benefit", [
        ("not_causal", "The target goes along with the disease but does not cause it", journal.EFFICACY[0], False),
        ("wrong_patients", "Causal, wrong patients", journal.EFFICACY[2], False),
        ("drug_fell_short", "Causal, the drug fell short", journal.EFFICACY[1], False),
        ("wrong_time", "Causal, wrong time", journal.EFFICACY[2], False),
        ("trial_could_not_answer", "Trial couldn't answer", journal.EFFICACY[3], False),
        ("unresolved", "Unclear", journal.EFFICACY[3], True)]),
]
# Each stop cause by its name in every figure
CAUSE_NAMES = {k: label for k, label, *_ in DRILL[0][2]}


def fit_label(ax, renderer, text: str, width_px: float, max_lines: int = 3, **kw) -> str | None:
    """The label wrapped onto at most max_lines lines that fit in width_px, or None when no wrapping fits."""
    for chars in range(len(text), 3, -1):
        wrapped = textwrap.fill(text, chars, break_long_words=False)
        if wrapped.count("\n") >= max_lines:
            break
        probe = ax.text(0, 0, wrapped, **kw)
        fits = probe.get_window_extent(renderer).width <= width_px
        probe.remove()
        if fits:
            return wrapped
    return None


def drill_panel(ax, of_all: frozenset = frozenset()) -> pd.DataFrame:
    """Phase 2–3 stops among 2008–2019 entries broken down three times (report.stop_causes.drilldown): by cause, the
    efficacy stops by what the evidence shows about engagement, and the engaged-without-benefit stops by top-level group
    (report.engaged_modes.GROUPS), in the colours of DRILL. A segment too narrow for its label is named in a lane under its bar, which the funnel to
    the next bar leaves clear. Each (bar, segment) in of_all also carries its share of all stops with a Wilson 95%
    interval, beside its own share where that fits and otherwise under its label."""
    n = json.load(open(os.path.join(OUT, "stop_causes", "numbers.json")))["drilldown"]
    fig = ax.figure
    height, lane, gap, pad = 0.8, 0.42, 1.95, 0.008
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-(len(DRILL) - 1) * gap - height / 2 - lane, height / 2 + 0.45)
    ax.axis("off")
    renderer = fig.canvas.get_renderer()
    px = ax.get_window_extent(renderer).width / (ax.get_xlim()[1] - ax.get_xlim()[0])
    for i, (key, title, segments) in enumerate(DRILL):
        part = n[key]
        total = n["stops"] if key == "shown" else n[key]["stops"]
        y, x, outside = -i * gap, 0.0, []
        ax.text(0, y + height / 2 + 0.08, f"{title}  ({total:,})", color=journal.INK, fontsize=journal.BASE, fontweight="bold",
                va="bottom")
        for j, (k, label, color, hatched) in enumerate(segments):
            w = part[k]["n"] / total
            ax.barh(y, w - 0.003, left=x, height=height, color=color, hatch="////" if hatched else None,
                    edgecolor="white" if hatched else color, linewidth=0)
            ink = "white" if dark(color) else journal.INK
            room = (w - 2 * pad - 0.003) * px
            wrapped = fit_label(ax, renderer, label, room, fontsize=journal.FLOOR, linespacing=1.05)
            share = ax.text(0, 0, f"{w:.0%}", fontsize=journal.BASE, fontweight="bold")
            whole = ""
            if (key, k) in of_all:
                lo, hi = proportion_confint(part[k]["n"], n["stops"], method="wilson")
                whole = f"{part[k]['n'] / n['stops']:.1%} of all stops ({lo:.1%}–{hi:.1%})"
            if wrapped and share.get_window_extent(renderer).width <= room:
                box = dict(boxstyle="square,pad=0.15", fc=color, ec="none") if hatched else None
                ax.text(x + pad, y + 0.17, f"{w:.0%}", color=ink, fontsize=journal.BASE, fontweight="bold", va="center", bbox=box)
                if whole:
                    indent = (share.get_window_extent(renderer).width + 4) / px
                    probe = ax.text(0, 0, whole, fontsize=journal.FLOOR)
                    beside = probe.get_window_extent(renderer).width / px <= w - 2 * pad - indent
                    probe.remove()
                    if beside:
                        ax.text(x + pad + indent, y + 0.17, whole, color=ink, fontsize=journal.FLOOR, va="center")
                    else:
                        under = fit_label(ax, renderer, whole, room, max_lines=2, fontsize=journal.FLOOR,
                                          linespacing=1.05)
                        if under:
                            wrapped += "\n" + under
                        else:
                            outside.append((x + w / 2, whole))
                ax.text(x + pad, y - 0.02, wrapped, color=ink, fontsize=journal.FLOOR, va="top", linespacing=1.05, bbox=box)
            else:
                share_text = "<1%" if 0 < w < 0.005 else f"{w:.0%}"
                outside.append((x + w / 2, f"{label} {share_text}" + (f", {whole}" if whole else "")))
            share.remove()
            if j == 0:
                drilled = w
            x += w
        # Lane labels sit under their segments, nudged right where they would overlap, then back left to end in the bar.
        widths = []
        for _, text in outside:
            t = ax.text(0, 0, text, fontsize=journal.FLOOR)
            widths.append(t.get_window_extent(renderer).width / px)
            t.remove()
        lefts, right = [], 0.0
        for (centre, _), width in zip(outside, widths):
            lefts.append(max(centre - width / 2, right + 0.012))
            right = lefts[-1] + width
        limit = 1.0
        for m in reversed(range(len(outside))):
            lefts[m] = min(lefts[m], limit - widths[m])
            limit = lefts[m] - 0.012
        for (centre, text), left, width in zip(outside, lefts, widths):
            ax.plot([centre, centre, left + width / 2], [y - height / 2, y - height / 2 - 0.05, y - height / 2 - 0.2],
                    color=journal.INK, linewidth=0.5)
            ax.text(left, y - height / 2 - 0.23, text, color=journal.INK, fontsize=journal.FLOOR, va="top")
        if i < len(DRILL) - 1:
            bottom, top = y - height / 2, -(i + 1) * gap + height / 2 + 0.45
            drop = bottom - lane if outside else bottom
            ax.add_patch(matplotlib.patches.Polygon([(0, bottom), (drilled, bottom), (drilled, drop), (1, top), (0, top)],
                                                    closed=True, color=journal.EFFICACY[1], alpha=0.08, linewidth=0))
    return pd.DataFrame([{"bar": key, "segment": k, "n": n[key][k]["n"]} for key, _, segments in DRILL
                         for k, *_ in segments])


@styled
def why_stop():
    """The stop drill-down (drill_panel) as a figure of its own."""
    fig, ax = plt.subplots(figsize=(journal.DOUBLE, 100 * journal.MM), layout="constrained")
    journal.save(fig, trend_values("why_stop"), drill_panel(ax))


# Eras of drug discovery: (from, to, technology, unit of the biological hypothesis, examples).
ERAS = [
    (1820, 1935, "Observation, natural products, physiology", "Therapeutic effect or organismal phenotype",
     "Morphine, quinine, digitalis, aspirin"),
    (1900, 1965, "Quantitative pharmacology and biochemistry", "Receptor activity, enzyme, metabolic pathway",
     "Sulfonamides, receptor theory, enzyme inhibitors"),
    (1950, 1985, "Systematic medicinal chemistry", "Desired pharmacological mechanism",
     "β-blockers, H2 antagonists, antimetabolites"),
    (1970, 1995, "Recombinant DNA and molecular cloning", "Named gene and protein",
     "Recombinant insulin, cloned GPCRs, channels, kinases"),
    (1990, 2005, "Genomics, HTS, automation", "Target plus compound library",
     "Imatinib and kinase programs, genomic target portfolios"),
    (2000, 2015, "Human genetics and functional genomics", "Target–disease association",
     "GWAS, RNAi, CRISPR, dependency maps"),
    (2010, 2026, "Multimodal evidence and predictive modelling", "Target–indication–mechanism–patient context",
     "Open Targets, gnomAD, single-cell perturbation, AlphaFold"),
]


@styled
def history():
    """Eras of drug discovery (ERAS): each era's span as a bar, with its technology (bold), the unit of its biological
    hypothesis (italic) and examples beside it."""
    fig, ax = journal.figure("double", 95 * journal.MM)
    for i, (start, end, tech, unit, examples) in enumerate(ERAS):
        y = len(ERAS) - 1 - i
        ax.barh(y, end - start, left=start, height=0.5, color=journal.SKY, linewidth=0)
        ax.text(end + 3, y + 0.25, tech, va="center", fontsize=journal.FLOOR, fontweight="bold")
        ax.text(end + 3, y, unit, va="center", fontsize=journal.FLOOR, style="italic")
        ax.text(end + 3, y - 0.25, examples, va="center", fontsize=journal.FLOOR)
    ax.set_xlim(1820, 2140)
    ax.set_xticks(range(1850, 2030, 25))
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(ERAS) - 0.4)
    journal.save(fig, trend_values("history"),
                 pd.DataFrame(ERAS, columns=["start", "end", "technology", "unit", "examples"]))


def forest(ax, rows, lim=(0.25, 4)):
    """Dot and 95% interval per (y, estimate, lo, hi, color, filled) on a log2 axis with a line at 1."""
    for y, est, lo, hi, color, filled in rows:
        ax.plot([np.log2(max(lo, lim[0])), np.log2(min(hi, lim[1]))], [y, y], color=color, linewidth=1.0)
        ax.plot(np.log2(est), y, "o", markersize=3.5, color=color, markeredgewidth=0.75,
                markerfacecolor=color if filled else "white", markeredgecolor=color)
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    ticks = [t for t in (0.25, 0.5, 1, 2, 4) if lim[0] <= t <= lim[1]]
    ax.set_xticks(np.log2(ticks), [f"{t:g}×" for t in ticks])
    ax.set_xlim(np.log2(lim[0]), np.log2(lim[1]))
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


@styled
def prediction():
    """How well approval is predicted (a): held-out AUC with 95% intervals for the covariates, the covariates with the
    evidence lines and the evidence lines alone, under each split; and what each line contributes (b): the change in
    AUC when it is removed (report.section2 prediction_metrics, prediction_ablation)."""
    m = pd.read_csv(os.path.join(OUT, "section2", "prediction_metrics.csv"))
    ab = pd.read_csv(os.path.join(OUT, "section2", "prediction_ablation.csv")).sort_values("auc_drop")
    fig, (a1, a2) = journal.figure("double", 75 * journal.MM, ncols=2)
    names = {"covariates": "Area, modality, novelty, year", "covariates+evidence": "… plus the evidence lines",
             "evidence": "Evidence lines only"}
    colors = {"covariates": journal.NEUTRAL, "covariates+evidence": journal.BLUE, "evidence": journal.BLACK}
    ticks, labels, y, values = [], [], 0, []
    n2 = json.load(open(os.path.join(OUT, "section2", "numbers.json")))
    later = f"Later programs held out ({n2['prediction_split_year'] + 1}–{n2['prediction_window'][1]})"
    for split, title in (("grouped_cv", "Targets held out"), ("temporal", later)):
        d = m[m.split == split].set_index("features")
        labels.append(title)
        ticks.append(y)
        y -= 1
        for f in names:
            if f in d.index:
                r = d.loc[f]
                a1.plot([r.auc_lo, r.auc_hi], [y, y], color=colors[f], linewidth=1.0)
                a1.plot(r.auc, y, "o", color=colors[f], markersize=3.5)
                ticks.append(y)
                labels.append(names[f])
                values.append({"panel": "a", "split": split, "row": f, "value": r.auc, "lo": r.auc_lo,
                               "hi": r.auc_hi})
                y -= 1
        y -= 0.4
    a1.axvline(0.5, color=journal.INK, linewidth=0.5)
    a1.set_yticks(ticks, labels)
    for t, lab in zip(a1.get_yticklabels(), labels):
        t.set_fontweight("normal" if lab in names.values() else "bold")
    a1.set_xlim(0.45, 0.75)
    a1.set_xlabel("Held-out AUC of approval (95% CI); 0.5 = chance")
    yy = np.arange(len(ab))
    a2.plot([-ab.drop_hi, -ab.drop_lo], [yy, yy], color=journal.BLUE, linewidth=1.0)
    a2.plot(-ab.auc_drop, yy, "o", color=journal.BLUE, markersize=3.5)
    a2.axvline(0, color=journal.INK, linewidth=0.5)
    a2.set_yticks(yy, [textwrap.fill(label, 42) for label in ab.label])
    a2.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
    a2.set_xlabel("Change in AUC when the line\nis removed (95% CI)")
    values += [{"panel": "b", "split": None, "row": r.label, "value": -r.auc_drop, "lo": -r.drop_hi, "hi": -r.drop_lo}
               for r in ab.itertuples()]
    for ax in (a1, a2):
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    journal.letters(fig, {"a": a1, "b": a2})
    journal.save(fig, trend_values("prediction"), pd.DataFrame(values))


HYPOTHESES = [  # (key, short label, path to its estimate in section3/numbers.json, ratio field)
    ("H1", "Genetics for the disease vs none, outside oncology", ("h1", "g3"), "rr"),
    ("H2", "Same target: diseases its genetics points to vs its other diseases", ("h2",), "or"),
    ("H3", "Genetics and drug point the same way (per step)", ("h3", "trend"), "rr"),
    ("H4", "Genetics' effect on missed endpoints, per step from proximal to distal", ("h4", "fdaaa",
                                                                                     "interaction_per_step"), "rr"),
    ("H5", "Genetics lowers efficacy failure more than business failure", ("h5", "ratio_f_bizops_vs_f_efficacy"),
     "rr"),
    ("H6", "Safety risk of the target raises safety failure, outside oncology", ("h6", "safety"), "rr"),
    ("H7", "Oncology: mutation in the cancer matching the drug", ("h7",), "rr"),
]
MEASURES = {"H1": "risk ratio", "H2": "odds ratio", "H3": "risk ratio", "H4": "ratio of risk ratios",
            "H5": "ratio of risk ratios", "H6": "risk ratio", "H7": "risk ratio"}


@styled
def s3_hypotheses():
    """The seven registered hypotheses and, as a second family Holm-corrected on its own, N1-N3 of the
    plan amendment (US-developed programs); N2's two claims are drawn as two rows sharing its Holm p."""
    n = json.load(open(os.path.join(OUT, "section3", "numbers.json")))
    rows, labels, measures = [], [], []
    for i, (h, label, path, field) in enumerate(HYPOTHESES):
        r = n
        for k in path:
            r = r[k]
        holm_p = n["holm"].get(h, 1)
        rows.append((-i, r[field], r["lo"], r["hi"], journal.BLUE if holm_p < 0.05 else journal.MID, holm_p < 0.05))
        labels.append(f"{h}  {label}")
        measures.append(MEASURES[h])
    amendment = os.path.join(OUT, "evidence_analysis", "numbers.json")
    first_n = None
    if os.path.exists(amendment):
        a = json.load(open(amendment))
        y = rows[-1][0] - 1.8
        first_n = y
        for h, label, r in amendment_hypotheses(a):
            if r.get("rr") is None:
                continue
            ok = a["holm"].get(h, 1) < 0.05
            rows.append((y, r["rr"], r["lo"], r["hi"], journal.BLUE if ok else journal.MID, ok))
            labels.append(f"{h}  {label}")
            measures.append("risk ratio")
            y -= 1
    fig, ax = journal.figure("double", (6 * len(rows) + 30) * journal.MM)
    forest(ax, rows, lim=(0.25, 8))
    ax.set_xticks(np.log2([0.25, 0.5, 1, 2, 4, 8]), ["0.25×", "0.5×", "1×", "2×", "4×", "8×"])
    for (y, *_), m in zip(rows, measures):
        ax.text(np.log2(8) + 0.15, y, m, va="center", fontsize=journal.FLOOR)
    ax.set_yticks([r[0] for r in rows], labels)
    if first_n is not None:
        ax.text(np.log2(0.25), first_n + 0.9, "Added by the plan amendment before outcomes were seen:\n"
                "US-developed programs, Holm-corrected across the three", fontsize=journal.FLOOR, style="italic",
                va="center")
    ax.set_xlabel("Estimate (95% CI); blue: supported after Holm correction within its family")
    journal.save(fig, trend_values("s3_hypotheses"),
                 pd.DataFrame([{"label": lab, "measure": m, "estimate": est, "lo": lo, "hi": hi, "supported": ok}
                               for lab, m, (_, est, lo, hi, _, ok) in zip(labels, measures, rows)]))


def amendment_hypotheses(a: dict) -> list[tuple[str, str, dict]]:
    return [("N1", "Small molecules: at least 10-fold selective", a["N1"]),
            ("N2", "Small molecules: drug-like (at most one Rule-of-5 violation)", a["N2"]["drug_like"]),
            ("N2", "Neurology and psychiatry: brain-penetrant properties", a["N2"]["brain_penetrant"]),
            ("N3", "Outside oncology: potent (100 nM), genetics and drug-likeness held fixed", a["N3"])]


# Origins of a target-disease pair that are no kind of evidence, under their own heading after the kinds
UNSETTLED_ORIGINS = {"phenotypic_screen": "Phenotypic screen: the drug came before any target hypothesis",
                     "unclear": "Unclear: no source settles it", "disputed": "Disputed: the two checkers disagree",
                     "not_reached": "Never answered"}
MIN_ORIGIN_ENTRIES = 20  # origins with fewer entries are left off the chart; the table lists them


@styled
def target_origin_not_causal():
    """The share of Phase 2–3 entries that stopped because the target was not causal for the disease, by what first
    proposed the target for the disease (report.target_origin), under one heading per broad category of the evidence
    list in its order, then the origins that are no kind of evidence. Validated at entry is drawn for reference; it is
    not an origin the test compares. The groups O1 compares are blue, the rest grey; the line is the Wilson 95%
    interval. An origin that is the record the not-causal rule reads (report.target_origin.CIRCULAR_ORIGINS) is marked
    and footnoted."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "by_origin.csv")).set_index("origin")
    t = t[t.entries >= MIN_ORIGIN_ENTRIES]
    compared = {"human_genetics", "diseased_tissue", "observational_biomarker"}
    blocks = [(title, [(k.key, k.label.split(":")[0]) for k in KINDS.values() if k.category == c and k.key in t.index])
              for c, title in CATEGORIES.items()]
    blocks.append(("No kind of evidence", [(k, label) for k, label in UNSETTLED_ORIGINS.items() if k in t.index]))
    rows, headings, y = [], [], 0.0
    for title, members in (b for b in blocks if b[1]):
        y -= 0.4 if rows else 0
        headings.append((y, title))
        y -= 1
        for key, label in members:
            rows.append((y, key, label + (" †" if key in CIRCULAR_ORIGINS else "")))
            y -= 1
    fig, ax = journal.figure("double", (3.4 * (len(rows) + len(headings)) + 22) * journal.MM)
    right = float(t.not_causal_hi.max()) * 100 + 2
    values = []
    for yi, key, label in rows:
        r = t.loc[key]
        color = journal.BLUE if key in compared else journal.MID
        ax.plot([r.not_causal_lo * 100, r.not_causal_hi * 100], [yi, yi], color=color, linewidth=1.0)
        ax.plot(r.mode_not_causal * 100, yi, "o", markersize=3.5, color=color)
        ax.text(right, yi, f"{r.mode_not_causal:.0%}  (n={r.entries:,.0f})", va="center", fontsize=journal.FLOOR)
        ax.text(-0.02, yi, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
        values.append({"origin": key, "label": label, "not_causal": r.mode_not_causal, "lo": r.not_causal_lo,
                       "hi": r.not_causal_hi, "entries": r.entries, "compared": key in compared})
    for yh, title in headings:
        ax.text(-0.02, yh, title, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, right)
    ax.set_ylim(rows[-1][0] - 0.7, headings[0][0] + 0.7)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(decimals=0))
    ax.set_xlabel("Entries that stopped because the target was not causal for the disease (95% range)")
    if any(k in CIRCULAR_ORIGINS for _, k, _ in rows):
        ax.annotate("† An approval for another disease is the record that labels most of these stops \"not causal\" "
                    "(the target worked only elsewhere), so this origin is shown apart from the comparison.",
                    (0, 0), xycoords="axes fraction", xytext=(0, -24), textcoords="offset points", va="top",
                    fontsize=journal.FLOOR)
    journal.save(fig, trend_values("target_origin_not_causal"), pd.DataFrame(values))

# Settled origins counted in every share's denominator but drawn in no chart: five targets, as Fig. 2 leaves them out
UNDRAWN_ORIGINS = ("curated_pathway",)


def origin_blocks() -> list[tuple[str, list[tuple[str, str, str]]]]:
    """The settled origins as the target-origin charts draw them: one (heading, [(label, origin, color)]) block per
    FRAMEWORK_GROUPS group in its GROUP_COLORS colour, as Fig. 2 draws them, then the molecule found with no target
    hypothesis in neutral grey."""
    return [(title, [(SHORT_NAMES[o], o, GROUP_COLORS[title]) for o in origins]) for title, origins in FRAMEWORK_GROUPS] + [
        ("No target hypothesis", [("Molecule found first", "phenotypic_screen", journal.NEUTRAL)])]


def origin_share_panel(ax) -> pd.DataFrame:
    """Settled targets (drug groups) by what first proposed the target for the disease (report.target_origin
    origin_counts), as bars under one heading per broad category of the evidence list (each origin under its kind,
    pipeline.target_origin.ORIGIN_KIND) in its group's colour (origin_color), then the origin that is no
    evidence about the target in neutral grey; each bar with its count and share of the settled pairs."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "origin_counts.csv")).set_index("origin")
    n = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["origins"]
    rows, headings, y = [], [], 0.0
    for title, members in origin_blocks():
        y -= 0.6 if rows else 0
        headings.append((y, title))
        y -= 1
        for label, key, _ in members:
            rows.append((y, label, int(t.targets.get(key, 0)), origin_color(key)))
            y -= 1
    settled = n["settled"]
    for yi, label, k, color in rows:
        ax.barh(yi, k, height=0.62, color=color, linewidth=0)
        share = k / settled
        ax.text(k + settled * 0.003, yi, f"{k:,}  ({share:.0%})" if share >= 0.005 else f"{k:,}  (<1%)",
                va="center", fontsize=journal.FLOOR)
        ax.text(-0.02, yi, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
    for yh, title in headings:
        ax.text(-0.02, yh, title, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
    ax.set_yticks([])
    ax.set_xlim(0, max(r[2] for r in rows) * 1.22)
    ax.set_ylim(rows[-1][0] - 0.7, headings[0][0] + 0.7)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Targets (the genes one drug acts on in a disease, counted once)")
    return pd.DataFrame([{"origin": label, "targets": k, "share": k / settled} for _, label, k, _ in rows])


def origin_share_rows() -> int:
    """The bars and headings origin_share_panel draws, which set the figure's height."""
    return sum(len(members) + 1 for _, members in origin_blocks())


@styled
def target_origin_share():
    """The origin counts (origin_share_panel) as a figure of their own."""
    fig, ax = journal.figure("double", origin_share_rows() * 5.2 * journal.MM + 18 * journal.MM)
    journal.save(fig, trend_values("target_origin_share"), origin_share_panel(ax))


# The trend, outlook and funnel figures are drawn in the journal style of report.style (issue #213)
TREND_MIN_TARGETS = 60  # origins drawn in the trend charts: at least this many targets across the window
# Okabe-Ito colour of each broad category of the evidence list (pipeline.target_origin.ORIGIN_KIND)
# Names short enough for 7 pt labels at column width
SHORT_NAMES = {"human_genetics": "Human genetics", "tumour_genetics": "Tumour genetics",
               "diseased_tissue": "Diseased tissue", "human_cell_perturbation": "Primary human cells",
               "cell_line_perturbation": "Cell lines", "mouse_genetics": "Mouse genetics",
               "animal_model_pharmacology": "Animal-model pharmacology",
               "observational_biomarker": "Blood or imaging marker", "clinical_observation": "Clinical observation",
               "earlier_drug_other_disease": "Approved for another disease"}


def origin_color(origin: str) -> str:
    """The colour of the FRAMEWORK_GROUPS group the origin is in (GROUP_COLORS); neutral for an origin in none."""
    return next((GROUP_COLORS[title] for title, origins in FRAMEWORK_GROUPS if origin in origins), journal.NEUTRAL)


def spread(ys: list[float], gap: float) -> list[float]:
    """Label positions at least `gap` apart, each as near its own value as that allows: pushed apart upwards, then
    the whole run shifted back down by its mean displacement."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = list(ys)
    for a, b in zip(order, order[1:]):
        out[b] = max(out[b], out[a] + gap)
    shift = sum(o - y for o, y in zip(out, ys)) / len(ys)
    lowest = min(ys) - out[order[0]]
    return [o - min(shift, -lowest if lowest < 0 else shift) for o in out]


def trend_origins(t: pd.DataFrame) -> list[str]:
    """The origins the trend charts draw: at least TREND_MIN_TARGETS targets in the window, smallest first."""
    total = t.groupby("origin").targets.sum()
    return total[total.ge(TREND_MIN_TARGETS)].sort_values().index.tolist()


def origin_lines(t: pd.DataFrame, value: str, ax, label_gap: float) -> None:
    """One line per origin of trend_origins over the years of `t` (report.target_origin.trend_by_year): human
    genetics in black, the rest in neutral grey, each labelled in black at its end."""
    ends = []
    for origin in trend_origins(t):
        r = t[t.origin.eq(origin)].sort_values("year")
        lead = origin == "human_genetics"
        ax.plot(r.year, r[value], color=journal.BLACK if lead else journal.NEUTRAL, linewidth=1.75 if lead else 1.0,
                marker="o", markersize=2.5, zorder=3 if lead else 2)
        ends.append((float(r[value].iloc[-1]), origin))
    last = int(t.year.max())
    for y, (_, origin) in zip(spread([y for y, _ in ends], label_gap), ends):
        ax.text(last + 0.35, y, SHORT_NAMES.get(origin, origin), va="center", fontsize=journal.FLOOR,
                fontweight="bold" if origin == "human_genetics" else "normal")
    years = sorted(t.year.unique())
    ax.set_xticks(years[::2], [str(y) for y in years[::2]])
    ax.set_xlim(years[0] - 0.3, last + 0.2)
    ax.set_ylim(0, None)
    ax.set_xlabel("Year the target was first tested in Phase 2 or 3")


def trend_values(name: str) -> str:
    return os.path.join(FIG, name)


def yield_bars(t: pd.DataFrame, ax, years: int) -> None:
    """Per origin with at least TREND_MIN_TARGETS targets, the share approved within `years` (period all), with its
    95% range and count; bars in the origin's category colour, most often approved at the top."""
    a = t[t.period.eq("all") & t.targets.ge(TREND_MIN_TARGETS)].sort_values("approved_share")
    for i, r in enumerate(a.itertuples()):
        color, share = origin_color(r.origin), r.approved_share * 100
        ax.barh(i, share, height=0.65, color=color)
        inside = "white" if color == journal.BLACK else journal.INK  # the range stays visible across a black bar
        ax.plot([r.lo * 100, min(r.hi * 100, share)], [i, i], color=inside, linewidth=0.75)
        ax.plot([share, r.hi * 100], [i, i], color=journal.INK, linewidth=0.75)
        ax.text(r.hi * 100 + 0.6, i, f"{r.approved_share:.0%} ({r.approved} of {r.targets})", va="center",
                fontsize=journal.FLOOR)
    ax.set_yticks(range(len(a)), [SHORT_NAMES.get(o, o) for o in a.origin])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, a.hi.max() * 100 * 2.05)  # room inside the axes for the count labels at single-column width
    ax.set_xticks([0, 10, 20])
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel(f"Approved within {years} years")


@styled
def target_origin_yield():
    """Two panels: (a) each origin's share of targets approved within the trend's follow-up (yield_bars); (b) those
    approvals summed over the years of first entry (report.target_origin.trend_by_year)."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend.csv"))
    by_year = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend_by_year.csv"))
    years = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["trend"]["years"]
    fig, (a, b) = journal.figure("double", 80 * journal.MM, ncols=2, width_ratios=[1, 1.15])
    yield_bars(t, a, years)
    origin_lines(by_year, "cumulative_approved", b, 2.6)
    b.set_ylabel(f"Targets approved within {years} years, summed")
    b.set_xticks(sorted(by_year.year.unique())[::4])
    journal.letters(fig, {"a": a, "b": b})
    values = pd.concat([t[t.period.eq("all")][["origin", "targets", "approved", "approved_share", "lo", "hi"]]
                        .assign(panel="a"),
                        by_year[["origin", "year", "cumulative_approved"]].assign(panel="b")], ignore_index=True)
    journal.save(fig, trend_values("target_origin_yield"), values)


# Where panel a's labels sit where points crowd: origin -> (x offset in targets, y offset in points, alignment)
SUPPLY_LABELS = {"cell_line_perturbation": (-14, 0, "right"), "observational_biomarker": (30, 5.2, "left"),
                 "human_cell_perturbation": (14, -0.2, "left"), "mouse_genetics": (14, -0.9, "left"),
                 "clinical_observation": (14, -0.4, "left"), "human_genetics": (14, 0.6, "left")}
SUPPLY_OUTCOMES = {"solved_by_one_drug": ("One drug", journal.BLUE), "solved_by_stacking": ("Several drugs", journal.SKY),
                   "unsolved_with_drugs": ("Neither yet", journal.NEUTRAL)}


@styled
def target_supply():
    """Three panels for the outlook: (a) each origin's targets first tested 2008-2019 against the share approved
    within the trend's follow-up (report.target_origin.trend, period all), with 95% ranges; (b) those approvals
    summed over the years of first entry (trend_by_year); (c) the diseases with approved drugs and comparable
    controlled evidence, by whether one drug, several together or neither yet reaches the goal for half of patients
    (report.single_target universe, outcome_50)."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend.csv"))
    by_year = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend_by_year.csv"))
    u = pd.read_csv(os.path.join(OUT, "single_target", "universe.csv"))
    years = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["trend"]["years"]
    fig = plt.figure(figsize=(journal.DOUBLE, 150 * journal.MM), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.25, 1])
    a, b, c = fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])

    pts = t[t.period.eq("all") & t.targets.ge(TREND_MIN_TARGETS)]
    for r in pts.itertuples():
        color = origin_color(r.origin)
        a.plot([r.targets, r.targets], [r.lo * 100, r.hi * 100], color=color, linewidth=0.75)
        a.plot(r.targets, r.approved_share * 100, "o", markersize=6 if r.origin == "human_genetics" else 4.5,
               color=color, markeredgecolor="white", markeredgewidth=0.5, zorder=3)
        dx, dy, ha = SUPPLY_LABELS.get(r.origin, (14, 0, "left"))
        if abs(dy) > 2:  # a label moved clear of the crowd points back to its dot
            a.plot([r.targets, r.targets + dx - 2], [r.approved_share * 100, r.approved_share * 100 + dy - 0.4],
                   color=journal.INK, linewidth=0.5)
        a.text(r.targets + dx, r.approved_share * 100 + dy, SHORT_NAMES.get(r.origin, r.origin), va="center", ha=ha,
               fontsize=journal.FLOOR, fontweight="bold" if r.origin == "human_genetics" else "normal")
    a.set_xlim(0, pts.targets.max() * 1.3)
    a.set_ylim(0, pts.hi.max() * 100 * 1.05)
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    a.set_xlabel("Targets first proposed this way, first tested in Phase 2 or 3 in 2008–2019")
    a.set_ylabel(f"Approved within {years} years")

    origin_lines(by_year, "cumulative_approved", b, 3.4)
    b.set_ylabel(f"Approved within {years} years, summed")

    counts = u.outcome_50.value_counts()
    total = int(sum(counts.get(k, 0) for k in SUPPLY_OUTCOMES))
    for i, (key, (label, color)) in enumerate(SUPPLY_OUTCOMES.items()):
        k = int(counts.get(key, 0))
        c.barh(-i, k, height=0.6, color=color)
        c.text(k + total * 0.015, -i, f"{k} ({k / total:.0%})", va="center", fontsize=journal.FLOOR)
    c.set_yticks([-i for i in range(len(SUPPLY_OUTCOMES))], [v[0] for v in SUPPLY_OUTCOMES.values()])
    c.tick_params(axis="y", length=0)
    c.spines["left"].set_visible(False)
    c.set_xlim(0, max(counts.get(k, 0) for k in SUPPLY_OUTCOMES) * 1.35)
    c.set_xlabel(f"Diseases with approved drugs ({total})")
    journal.letters(fig, {"a": a, "b": b, "c": c})
    values = pd.concat([pts[["origin", "targets", "approved_share", "lo", "hi"]].assign(panel="a"),
                        by_year[["origin", "year", "cumulative_approved"]].assign(panel="b"),
                        pd.DataFrame({"outcome": list(SUPPLY_OUTCOMES), "diseases": [int(counts.get(k, 0))
                                                                                   for k in SUPPLY_OUTCOMES],
                                      "panel": "c"})])
    journal.save(fig, trend_values("target_supply"), values)


FUNNEL_FIRST = {"genetic": "Genetic diseases in OMIM", "tried": "Diseases with an industry drug trial"}
FUNNEL_SHADES = [journal.LIGHT, "#a9cbe6", "#4d9bd6", journal.BLUE]  # neutral first, then deepening blue to solved


@styled
def disease_funnel():
    """Two funnels of diseases (report.disease_funnel): (a) OMIM-catalogued genetic diseases and (b) diseases drugs
    were tried for, each bar in (b) split into its genetic diseases (blue, the tried diseases of a grouped as the
    atlas groups them) and the rest (grey). Each stage is a centred bar scaled to its funnel's first, with its count
    and share of the first; a shaded band joins each stage to the next, labelled with the share lost at that step."""
    t = pd.read_csv(os.path.join(OUT, "disease_funnel", "funnel.csv"))
    fig, axes = journal.figure("double", 125 * journal.MM, nrows=2)
    h = 0.55
    for ax, (key, letter) in zip(axes, (("genetic", "a"), ("tried", "b"))):
        f = t[t.funnel.eq(key)].reset_index(drop=True)
        top = f.diseases.iloc[0]
        widths = (f.diseases / top).tolist()
        for i, (r, w) in enumerate(zip(f.itertuples(), widths)):
            left = (1 - w) / 2
            if key == "genetic":
                ax.barh(-i, w, left=left, height=h, color=journal.BLUE if i else journal.LIGHT)
            else:
                g = r.genetic / top
                ax.barh(-i, g, left=left, height=h, color=journal.BLUE)
                ax.barh(-i, w - g, left=left + g, height=h, color=journal.NEUTRAL)
            share = "" if i == 0 else f" ({w:.1%})" if w < 0.1 else f" ({w:.0%})"
            extra = f", {r.genetic} genetic" if key == "tried" else ""
            ax.text(1.02, -i, f"{r.diseases:,}{share}{extra}", va="center", fontsize=journal.FLOOR)
            ax.text(-0.02, -i, FUNNEL_FIRST[key] if i == 0 else r.stage, va="center", ha="right")
            if i:
                w0, y0, y1 = widths[i - 1], -(i - 1) - h / 2, -i + h / 2
                ax.fill([(1 - w0) / 2, (1 + w0) / 2, (1 + w) / 2, (1 - w) / 2], [y0, y0, y1, y1],
                        color=journal.LIGHT, linewidth=0, zorder=0)
                lost = 1 - f.diseases.iloc[i] / f.diseases.iloc[i - 1]
                ax.text(0.5 + max(w0, w) / 2 + 0.015, (y0 + y1) / 2, f"−{lost:.0%}", va="center",
                        fontsize=journal.FLOOR)
        ax.set_xlim(0, 1)
        ax.set_ylim(-len(f) + 0.5, 0.5)
        ax.axis("off")
    tried = t[t.funnel.eq("tried")].iloc[0]
    tried_genetic = t[t.funnel.eq("genetic")].iloc[1]
    top_b = tried.diseases
    # the genetic diseases tried in a are the blue part of b's first bar, grouped as the atlas groups them
    a_x, b_x = 0.5, tried.genetic / top_b / 2  # b's first bar spans the full width; its genetic part starts at 0
    con = matplotlib.patches.ConnectionPatch((a_x, -1 - h / 2), (b_x, h / 2), "data", "data", axesA=axes[0],
                                             axesB=axes[1], color=journal.BLUE, linewidth=0.75, linestyle="--")
    fig.add_artist(con)
    axes[1].text(tried.genetic / top_b + 0.02, 0.62, f"the {tried_genetic.diseases} genetic diseases tried in a, grouped as "
                 f"{tried.genetic} diseases", fontsize=journal.FLOOR, va="bottom")
    journal.letters(fig, dict(zip("ab", axes)))
    journal.save(fig, trend_values("disease_funnel"), t)


# Rows of the disease landscape: the row's name, then its segments (label, statuses or targets, colour); the first
# segment of each row but the last is the part the next row zooms into
LANDSCAPE_ROWS = [
    ("All diseases in MONDO", [("Drug tried", "tried", journal.BLUE), ("Never tried", "never_tried", journal.LIGHT)]),
    ("Drug tried", [("FDA-approved drug", "approved", journal.BLUE),
                    ("None approved", "tried_not_approved", journal.LIGHT)]),
    ("FDA-approved drug", [("Judged on comparable trials", "judged", journal.BLUE),
                           ("Not judged", "approved_not_judged", journal.LIGHT)]),
    ("Judged", [("Solved: one drug", "one_target", journal.BLUE), ("Solved: several drugs", "several_drugs", journal.SKY),
                ("Unsolved: different patients", "different_patients", journal.ORANGE),
                ("Unsolved: several targets", "several_targets", journal.VERMILION),
                ("Unsolved: can't tell", "cant_tell", journal.NEUTRAL),
                ("Unsolved: one approved pathway", "one_pathway", journal.LIGHT)])]


LABEL_WIDTH = 0.0072  # share of the landscape's width one 8 pt character takes at double-column width


def landscape_segment(t: pd.DataFrame, key: str) -> pd.DataFrame:
    """The terms of report.disease_landscape a LANDSCAPE_ROWS segment holds."""
    judged = t.status.isin(["solved_one_drug", "solved_stacking", "unsolved"])
    sets = {"tried": t.status.ne("never_tried"), "approved": judged | t.status.eq("approved_not_judged"),
            "judged": judged}
    return t[sets[key]] if key in sets else t[t.status.eq(key)] if key in set(t.status) else t[t.targets.eq(key)]


@styled
def disease_landscape():
    """Every MONDO disease term (report.disease_landscape) in four rows, each the share of the row above's first
    segment: tried or not; approved or not; judged or not; and, of the judged, solved by one drug, by several drugs, or
    unsolved by why. The hatched part of each segment is its terms with a defined genetic cause (genetic: monogenic
    or mendelian_heterogeneous); a shaded band carries each row's first segment down to the next row. Segments too narrow to hold their
    label are named above the bar, each beside a square of its colour."""
    t = pd.read_csv(os.path.join(OUT, "disease_landscape", "terms.csv"))
    fig, ax = journal.figure("double", 120 * journal.MM)
    h, gap = 0.42, 1.0
    dark = (journal.BLUE, journal.VERMILION)
    values = []
    for i, (name, segs) in enumerate(LANDSCAPE_ROWS):
        y = -i * gap
        parts = [(label, landscape_segment(t, key), color) for label, key, color in segs]
        total = sum(len(p) for _, p, _ in parts)
        ax.text(-0.015, y, f"{name}\n{total:,}", ha="right", va="center", fontsize=journal.BASE,
                fontweight="bold")
        x, small = 0.0, []
        for j, (label, p, color) in enumerate(parts):
            w, g = len(p) / total, p.genetic.sum() / total
            ax.barh(y, w, left=x, height=h, color=color, linewidth=0)
            ax.barh(y, g, left=x, height=h, color="none", hatch="////", linewidth=0,
                    edgecolor="white" if color in dark else "#7a7a7a")
            text = f"{label}  {len(p):,} ({w:.0%})" if w >= 0.005 else f"{label}  {len(p):,} (<1%)"
            if w - g > LABEL_WIDTH * len(text) + 0.016:  # the label fits inside the bar beside the hatching
                ax.text(x + g + 0.008, y, text, va="center", fontsize=journal.FLOOR,
                        color=journal.INK)
            else:
                small.append((text, color))
            values.append({"row": name, "segment": label, "terms": len(p), "genetic": int(p.genetic.sum())})
            if j == 0 and i < len(LANDSCAPE_ROWS) - 1:
                y0, y1 = y - h / 2, y - gap + h / 2
                ax.fill([x, x + w, 1, 0], [y0, y0, y1, y1], color=journal.LIGHT, linewidth=0, zorder=0, alpha=0.6)
            x += w
        for k, (text, color) in enumerate(small):  # narrow segments named above the bar, two to a line, colour-keyed
            tx, ty = 0.42 * (k % 2), y + h / 2 + 0.11 + 0.16 * (k // 2)
            ax.add_patch(matplotlib.patches.Rectangle((tx, ty - 0.05), 0.012, 0.1, color=color, linewidth=0))
            ax.text(tx + 0.018, ty, text, va="center", fontsize=journal.FLOOR)
    key = matplotlib.patches.Patch(facecolor=journal.NEUTRAL, hatch="////", edgecolor="#7a7a7a", linewidth=0,
                                   label="Hatched: defined genetic cause (monogenic, or Mendelian with several genes)")
    ax.legend(handles=[key], loc="upper left", bbox_to_anchor=(0, -0.02), handlelength=1.6, fontsize=journal.FLOOR)
    ax.set_xlim(0, 1)
    ax.set_ylim(-(len(LANDSCAPE_ROWS) - 1) * gap - 0.35, 0.75)
    ax.axis("off")
    journal.save(fig, trend_values("disease_landscape"), pd.DataFrame(values))


GENETIC_ROWS = {c: CLASS_NAMES[c] for c in ("chromosomal", "monogenic", "mendelian_heterogeneous",
                                              "complex_with_monogenic_forms", "complex", "acquired")}
# report.disease_landscape TARGET_ROLES: what each program's drug acts on in its disease
ROLE_COLORS = {"disease target": journal.VERMILION, "general target": journal.ORANGE,
               "no single target": journal.PURPLE, "pathogen": journal.GREEN, "unknown": journal.LIGHT}


@styled
def genetic_cause():
    """(a) Monogenic diseases (report.disease_landscape genetics monogenic): all, with any drug program, with an
    FDA-approved drug, and solved; (b) for the programs on diseases of each class with a drug program, the share whose
    drug acts on a target in the disease's cause, a general target, no single target, a pathogen or is unknown
    (ROLE_COLORS), with each class's programs."""
    n = json.load(open(os.path.join(OUT, "disease_landscape", "numbers.json")))["genetics"]["monogenic"]
    k = pd.read_csv(os.path.join(OUT, "disease_landscape", "drug_kinds.csv"))
    k = k[k.by.eq("target_role") & k.genetics.isin(GENETIC_ROWS)]
    fig, (a, b) = journal.figure("double", 95 * journal.MM, ncols=2, gridspec_kw={"width_ratios": [1, 1.25]})
    total = sum(n.values())
    stages = [("All monogenic diseases", total), ("Any drug program", total - n["never_tried"]),
              ("FDA-approved drug", n["solved_one_drug"] + n["solved_stacking"] + n["unsolved"] +
               n["approved_not_judged"]), ("Solved", n["solved_one_drug"] + n["solved_stacking"])]
    for i, (label, v) in enumerate(stages):
        a.barh(-i, v, height=0.6, color=journal.LIGHT if i == 0 else journal.BLUE)
        a.text(v + total * 0.02, -i, f"{v:,}" + ("" if i == 0 else f" ({v / total:.1%})"), va="center",
               fontsize=journal.FLOOR)
    a.set_yticks([-i for i in range(len(stages))], [s for s, _ in stages])
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.set_xlim(0, total * 1.45)
    a.set_xlabel("MONDO diseases")
    rows = list(GENETIC_ROWS)
    for i, g in enumerate(rows):
        x = k[k.genetics.eq(g)].set_index("kind").programs
        left = 0.0
        for kind, color in ROLE_COLORS.items():
            w = x.get(kind, 0) / x.sum()
            b.barh(-i, w, left=left, height=0.6, color=color, linewidth=0)
            if w >= 0.08:
                b.text(left + w / 2, -i, f"{w:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                       color=journal.INK)
            left += w
        b.text(1.02, -i, f"{int(x.sum()):,}", va="center", fontsize=journal.FLOOR)
    b.set_yticks([-i for i in range(len(rows))], [GENETIC_ROWS[g] for g in rows])
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    b.set_xlim(0, 1)
    b.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    b.set_xlabel("Share of drug programs")
    b.legend(handles=[matplotlib.patches.Patch(color=c, label=kind[0].upper() + kind[1:])
                      for kind, c in ROLE_COLORS.items()], loc="upper right", bbox_to_anchor=(1.0, -0.22),
             ncols=2, fontsize=journal.FLOOR, handlelength=1.0)
    journal.letters(fig, {"a": a, "b": b})
    journal.save(fig, trend_values("genetic_cause"), k)


MIN_ROLE_PROGRAMS = 100  # classes with fewer drug programs are left out of the target-role panel
MAP_STATUS = [("Never tried", ("never_tried",), journal.LIGHT), ("Tried, none approved", ("tried_not_approved",),
              journal.NEUTRAL), ("Approved, not solved", ("approved",), journal.SKY), ("Solved", ("solved",), journal.BLUE)]


def origin_scatter(ax, t: pd.DataFrame, years: int) -> pd.DataFrame:
    """Each origin's targets first tested 2008-2019 against the share approved within `years`, with 95% ranges
    (report.target_origin.trend, period all); returns the points drawn."""
    pts = t[t.period.eq("all") & t.targets.ge(TREND_MIN_TARGETS)]
    for r in pts.itertuples():
        color = origin_color(r.origin)
        ax.plot([r.targets, r.targets], [r.lo * 100, r.hi * 100], color=color, linewidth=0.75)
        ax.plot(r.targets, r.approved_share * 100, "o", markersize=5 if r.origin == "human_genetics" else 4,
                color=color, markeredgecolor="white", markeredgewidth=0.5, zorder=3)
        dx, dy, ha = SUPPLY_LABELS.get(r.origin, (14, 0, "left"))
        if abs(dy) > 2:
            ax.plot([r.targets, r.targets + dx - 2], [r.approved_share * 100, r.approved_share * 100 + dy - 0.4],
                    color=journal.INK, linewidth=0.5)
        ax.text(r.targets + dx, r.approved_share * 100 + dy, SHORT_NAMES.get(r.origin, r.origin), va="center", ha=ha,
                fontsize=journal.FLOOR, fontweight="bold" if r.origin == "human_genetics" else "normal")
    ax.set_xlim(0, pts.targets.max() * 1.45)
    ax.set_ylim(0, pts.hi.max() * 100 * 1.05)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}%"))
    ax.set_xlabel("Targets first proposed this way (2008–2019)")
    ax.set_ylabel(f"Approved within {years} years")
    return pts


def map_panel(a) -> pd.DataFrame:
    """Every distinct human disease with a class (report.disease_landscape, distinct), one bar per class split by how
    far drugs have got with it or any of its subtypes (family_status, MAP_STATUS), with its diseases and the share ever
    tried."""
    t = pd.read_csv(os.path.join(OUT, "disease_landscape", "terms.csv"))
    rows = list(CLASS_NAMES)
    status_legend = [matplotlib.patches.Patch(color=col, label=lab) for lab, _, col in MAP_STATUS]
    values = []
    t = t[t.distinct]
    top = max(int(t.genetics.eq(g).sum()) for g in rows)
    for i, g in enumerate(rows):
        s_ = t[t.genetics.eq(g)].family_status
        left = 0
        for label, statuses, color in MAP_STATUS:
            v = int(s_.isin(statuses).sum())
            a.barh(-i, v, left=left, height=0.62, color=color, linewidth=0)
            values.append({"genetics": g, "status": label, "diseases": v})
            left += v
        tried = int(s_.ne("never_tried").sum())
        share = f"{tried / left:.0%}" if tried / left >= 0.005 else "<1%"
        a.text(left + top * 0.01, -i, f"{left:,} ({tried:,} tried, {share})", va="center", fontsize=journal.FLOOR)
    a.set_yticks([-i for i in range(len(rows))], [CLASS_NAMES[g] for g in rows])
    a.set_xlim(0, top * 1.3)
    a.set_xlabel("Distinct human diseases (MONDO, subtypes folded into their disease)")
    journal.counts(a.xaxis)
    a.legend(handles=status_legend, loc="center right", bbox_to_anchor=(1, 0.5), fontsize=journal.FLOOR,
             handlelength=1.0)
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    return pd.DataFrame(values)


def burden_status_panel(b) -> pd.DataFrame:
    """The DALYs of all classes together, then of each class, as shares by how far drugs have got (MAP_STATUS,
    report.disease_burden status.csv), each distinct disease carrying its estimated share of its WHO cause."""
    st = pd.read_csv(os.path.join(OUT, "disease_burden", "status.csv"))
    rows = list(CLASS_NAMES)
    shown = st[st.genetics.isin(rows)]
    bars = [("All diseases", shown.groupby("family_status").dalys.sum() / 1e6, 0.0)]
    bars += [(CLASS_NAMES[g], shown[shown.genetics.eq(g)].set_index("family_status").dalys / 1e6, -1.4 - i)
             for i, g in enumerate(rows)]
    for label, x, y in bars:
        total, left = float(x.sum()), 0.0
        for _, statuses, color in MAP_STATUS:
            w = float(x.reindex(list(statuses)).fillna(0).sum()) / total
            b.barh(y, w, left=left, height=0.62, color=color, linewidth=0)
            if w >= 0.07:
                b.text(left + w / 2, y, f"{w:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                       color=journal.INK)
            left += w
        b.text(1.01, y, f"{total:,.0f}", va="center", fontsize=journal.FLOOR)
    b.set_yticks([y for *_, y in bars], [label for label, *_ in bars])
    b.get_yticklabels()[0].set_fontweight("bold")
    b.axhline(-0.7, color=journal.NEUTRAL, linewidth=0.5)
    b.set_xlim(0, 1)
    b.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    b.set_xlabel("Share of DALYs by how far drugs have got, as in a (DALYs at right, millions, 2021)")
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    return st


def burden_route_panel(c, available: bool = True) -> pd.DataFrame:
    """Per origin, the DALYs of the distinct diseases its targets first tested 2008-2019 were tried in and of those
    where one led to an approval within the trend's years (report.disease_burden origins.csv); when available, also the
    DALYs of the diseases where its kind of evidence is available, where that is measured (for human genetics, strong
    germline evidence outside infection, dalys_strong)."""
    o = pd.read_csv(os.path.join(OUT, "disease_burden", "origins.csv"))
    by_year = pd.read_csv(os.path.join(OUT, "target_origin", "origin_trend_by_year.csv"))
    years = json.load(open(os.path.join(OUT, "target_origin", "numbers.json")))["trend"]["years"]
    o = o[o.origin.isin(trend_origins(by_year))].copy()
    o["could"] = o.dalys_strong.where(o.origin.eq("human_genetics"), o.dalys_could) if available else np.nan
    o = o.sort_values(["could", "dalys"], na_position="first")
    top = float(o[["dalys", "could"]].max().max()) / 1e6
    for i, r in enumerate(o.itertuples()):
        color = origin_color(r.origin)
        could = r.could / 1e6 if pd.notna(r.could) else None
        if could is not None:
            c.barh(i, could, height=0.62, color=color, alpha=0.18, linewidth=0)
        c.barh(i, r.dalys / 1e6, height=0.62, color=color, alpha=0.45, linewidth=0)
        c.barh(i, r.dalys_approved / 1e6, height=0.62, color=color, linewidth=0)
        end = max(could or 0, r.dalys / 1e6)
        label = f"tried in {r.dalys / 1e6:,.0f}, approved in {r.dalys_approved / 1e6:,.0f}"
        if could is not None:
            label += f", available in {could:,.0f}"
        c.text(end + top * 0.015, i, label, va="center", fontsize=journal.FLOOR)
    c.set_yticks(range(len(o)), [SHORT_NAMES.get(x, x) for x in o.origin])
    c.set_xlim(0, top * (1.75 if available else 1.45))
    c.set_xlabel("Disease burden, millions of DALYs (2021)")
    journal.counts(c.xaxis)
    shades = [(0.45, "Diseases where its targets were tried"), (1.0, f"…and led to an approved drug within {years} years")]
    if available:
        shades.insert(0, (0.18, "Diseases where this evidence is available"))
    c.legend(handles=[matplotlib.patches.Patch(color=journal.INK, alpha=a, label=lab) for a, lab in shades],
             loc="lower right", ncols=1, fontsize=journal.FLOOR, handlelength=1.0)
    c.tick_params(axis="y", length=0)
    c.spines["left"].set_visible(False)
    return o


def target_role_panel(d) -> pd.DataFrame:
    """What the drugs tried for each class act on (report.disease_landscape drug_kinds, target_role), with the
    programs at right; classes with fewer than MIN_ROLE_PROGRAMS programs are left out."""
    k = pd.read_csv(os.path.join(OUT, "disease_landscape", "drug_kinds.csv"))
    rows = list(CLASS_NAMES)
    mech = k[k.by.eq("target_role") & k.genetics.isin(rows)]
    programs = mech.groupby("genetics").programs.sum()
    role_rows = [g for g in rows if programs.get(g, 0) >= MIN_ROLE_PROGRAMS]
    for i, g in enumerate(role_rows):
        x = mech[mech.genetics.eq(g)].set_index("kind").programs
        left = 0.0
        for kind, color in ROLE_COLORS.items():
            w = x.get(kind, 0) / x.sum() if x.sum() else 0
            d.barh(-i, w, left=left, height=0.62, color=color, linewidth=0)
            if w >= 0.07:
                d.text(left + w / 2, -i, f"{w:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                       color=journal.INK)
            left += w
        d.text(1.01, -i, f"{int(x.sum()):,}", va="center", fontsize=journal.FLOOR)
    d.set_yticks([-i for i in range(len(role_rows))], [CLASS_NAMES[g] for g in role_rows])
    d.set_xlim(0, 1)
    d.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    d.set_xlabel("Share of drug programs (programs at right)")
    d.legend(handles=[matplotlib.patches.Patch(color=col, label=kind[0].upper() + kind[1:])
                      for kind, col in ROLE_COLORS.items()], loc="upper left", bbox_to_anchor=(0, -0.32),
             ncols=5, fontsize=journal.FLOOR, handlelength=1.0)
    d.tick_params(axis="y", length=0)
    d.spines["left"].set_visible(False)
    return mech


@styled
def future_directions():
    """The disease map, its burden and what drug programs act on: (a) map_panel, (b) burden_status_panel, (c)
    burden_route_panel, (d) target_role_panel."""
    fig, (a, b, c, d) = journal.figure("double", 240 * journal.MM, nrows=4, height_ratios=[1, 1.1, 1, 0.8])
    values = pd.concat([map_panel(a).assign(panel="a"), burden_status_panel(b).assign(panel="b"),
                        burden_route_panel(c).assign(panel="c"), target_role_panel(d).assign(panel="d")])
    journal.letters(fig, {"a": a, "b": b, "c": c, "d": d})
    journal.save(fig, trend_values("future_directions"), values)

ORIGIN_AREA_PANELS = 12  # disease areas drawn, the largest by settled targets; "other" and "unmapped" are not areas
ORIGIN_AREA_COLS = 4


@styled
def target_origin_by_area():
    """What first proposed the target, one panel per disease area (report.target_origin origin_by_area): each settled
    origin's share of the area's settled targets (drug groups), in the rows of the share chart (origin_blocks) and the
    colours of their groups (origin_color). Targets validated at entry are their own status in origin_by_area and are
    not drawn. The ORIGIN_AREA_PANELS largest areas, largest first; the x scale is shared so panels compare."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "origin_by_area.csv"))
    blocks = origin_blocks()
    order = [(label, key) for _, members in blocks for label, key, _ in members]
    settled = t[t.origin.isin([k for _, k in order] + list(UNDRAWN_ORIGINS))]
    counts = settled.pivot_table(index="bio_area", columns="origin", values="targets", aggfunc="sum", fill_value=0)
    counts = counts.drop(index=["other", "unmapped"], errors="ignore")
    totals = counts.sum(axis=1).sort_values(ascending=False).head(ORIGIN_AREA_PANELS)
    shares = counts.loc[totals.index].div(totals, axis=0).reindex(columns=[k for _, k in order], fill_value=0)
    ys, y = [], 0.0
    for i, (_, members) in enumerate(blocks):
        y -= 0.6 if i else 0
        for _ in members:
            ys.append(y)
            y -= 1
    nrows = -(-len(totals) // ORIGIN_AREA_COLS)
    fig, axes = journal.figure("double", 240 * journal.MM, nrows=nrows, ncols=ORIGIN_AREA_COLS, sharex=True,
                               sharey=True, squeeze=False)
    right = float(shares.max().max()) * 1.35
    values = []
    for ax, area in zip(axes.flat, totals.index):
        for yi, (_, key) in zip(ys, order):
            v = shares.at[area, key]
            ax.barh(yi, v, height=0.7, color=origin_color(key), linewidth=0)
            if v >= 0.005:
                ax.text(v + right * 0.02, yi, f"{v:.0%}", va="center", fontsize=journal.FLOOR)
            values.append({"area": area, "origin": key, "share": v, "area_targets": int(totals[area])})
        ax.set_title(f"{stratum_name(area)} ({totals[area]:,})", loc="left", fontsize=journal.FLOOR,
                     fontweight="bold", pad=3)
        ax.set_xlim(0, right)
        ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(xmax=1, decimals=0))
        ax.tick_params(axis="x", labelbottom=True)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    for ax in axes.flat[len(totals):]:
        ax.set_visible(False)
    axes.flat[0].set_yticks(ys, [label for label, _ in order])
    axes.flat[0].set_ylim(ys[-1] - 0.7, 0.7)
    fig.supxlabel("Share of the area's new targets with a settled origin (drug groups, not validated at entry; "
                  "targets in brackets)", fontsize=journal.BASE)
    journal.save(fig, trend_values("target_origin_by_area"), pd.DataFrame(values))

ROUTE_OUTCOMES = {"approved": ("Approved", journal.BLUE), "mode_not_causal": ("Stopped: target not causal", journal.VERMILION)}
ROUTE_LIM = (0.25, 4)


@styled
def target_origin_routes():
    """For each route of target selection and the genetic routes pooled (report.target_origin.route_contrasts), the
    unadjusted risk ratio of approval and of a not-causal stop against every other settled origin (routes_forest)."""
    routes_forest(pd.read_csv(os.path.join(OUT, "target_origin", "route_contrasts.csv")), "target_origin_routes")


def routes_forest(t: pd.DataFrame, stem: str) -> None:
    """Two marks per route (ROUTE_OUTCOMES) with each ratio and range written at right, rows by approval, the pooled
    genetics row shaded at the top. A filled dot is a 95% range clear of 1; a range past the axis ends in an
    arrowhead. Routes with no estimate for either outcome are left out and named in the footnote; the pooled row is
    drawn only when both genetic routes are."""
    rr = t.pivot(index="route", columns="outcome", values="rr")
    shown = rr.dropna(how="all").index
    if "genetics" in shown and not {"human_genetics", "tumour_genetics"} <= set(shown):
        shown = shown.drop("genetics")  # pooled over one estimable route it only repeats that route
    missing = [r for r in rr.index if r not in shown and r != "genetics"]
    order = [r for r in ["genetics", *rr.loc[shown].drop("genetics", errors="ignore").approved
                         .sort_values(ascending=False, na_position="last").index] if r in shown]
    names = {"genetics": "Genetics, human or tumour (pooled)", **SHORT_NAMES}
    lim = tuple(np.log2(ROUTE_LIM))
    fig, ax = journal.figure("double", (6 * len(order) + 30) * journal.MM)
    if "genetics" in order:
        ax.axhspan(-0.5, 0.5, color=journal.LIGHT, linewidth=0, zorder=0)
    values = []
    for i, route in enumerate(order):
        y = -i
        for j, (outcome, (_, color)) in enumerate(ROUTE_OUTCOMES.items()):
            r = t[t.route.eq(route) & t.outcome.eq(outcome)].iloc[0]
            yo = y + (0.16 if j == 0 else -0.16)
            values.append({"route": route, "outcome": outcome, "rr": r.rr, "lo": r.lo, "hi": r.hi})
            if pd.isna(r.rr):
                ax.text(lim[1] + 0.12, yo, "not estimable", va="center", fontsize=journal.FLOOR)
                continue
            ax.plot([np.log2(max(r.lo, ROUTE_LIM[0])), np.log2(min(r.hi, ROUTE_LIM[1]))], [yo, yo], color=color,
                    linewidth=0.9)
            for end, beyond, mark in ((lim[0], r.lo < ROUTE_LIM[0], "<"), (lim[1], r.hi > ROUTE_LIM[1], ">")):
                if beyond:
                    ax.plot(end, yo, mark, markersize=3, color=color, clip_on=False)
            ax.plot(np.log2(r.rr), yo, "o", markersize=3.5, color=color, markeredgewidth=0.8,
                    markerfacecolor=color if r.lo > 1 or r.hi < 1 else "white", markeredgecolor=color)
            ax.text(lim[1] + 0.12, yo, f"{r.rr:.2f}× ({r.lo:.2f}–{r.hi:.2f})", va="center", fontsize=journal.FLOOR)
    ax.set_yticks([-i for i in range(len(order))], [names[r] for r in order])
    if order and order[0] == "genetics":
        ax.get_yticklabels()[0].set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=journal.INK, linewidth=0.5)
    ticks = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(np.log2(ticks), [f"{x:g}×" for x in ticks])
    ax.set_xlim(*lim)
    ax.set_ylim(-len(order) + 0.4, 0.6)
    ax.set_xlabel("Relative to targets chosen any other way (unadjusted risk ratio, 95% range)")
    ax.legend(handles=[matplotlib.lines.Line2D([], [], color=color, marker="o", markersize=3.5, linewidth=0.9,
                                               label=label) for label, color in ROUTE_OUTCOMES.values()],
              loc="lower left", bbox_to_anchor=(0, 1.0), ncols=2, fontsize=journal.FLOOR, frameon=False)
    note = ("Programs that stopped although the target was causal count as not stopping for a non-causal target. "
            "Filled: the 95% range excludes 1.")
    if missing:
        note += " Too few targets to estimate: " + ", ".join(names[r] for r in missing) + "."
    ax.annotate(textwrap.fill(note, 150), (0, 0), xycoords="axes fraction", xytext=(0, -24),
                textcoords="offset points", va="top", fontsize=journal.FLOOR)
    journal.save(fig, trend_values(stem), pd.DataFrame(values))

ROUTE_STRATA = (("route_contrasts_by_class.csv", "class"), ("route_contrasts_by_area.csv", "area"))


GRID_COLS = 3


@styled
def target_origin_routes_grid(name: str, kind: str):
    """routes_forest within each stratum of `name` (report.target_origin route_contrasts_by_class or _by_area) as one
    figure of small panels, GRID_COLS across, every panel with the same rows on a shared axis and the
    origin names in the first column: the unadjusted risk ratio of approval (blue) and of a not-causal stop
    (vermilion), filled where the 95% range excludes 1, an arrowhead where it runs past the axis. Strata with no
    estimable route are left out."""
    # rows, top to bottom: the pooled genetic routes, then the origins in the order and groups of FRAMEWORK_GROUPS
    GRID_ROUTES = ["genetics", *(o for _, origins in FRAMEWORK_GROUPS for o in origins)]
    t = pd.read_csv(os.path.join(OUT, "target_origin", name))
    strata = [(st, g) for st, g in sorted(t.groupby("stratum"), key=stratum_order)
              if st not in ("unmapped", "other") and g.rr.notna().any()]
    rows = int(np.ceil(len(strata) / GRID_COLS))
    fig, axes = journal.figure("double", (rows * 58 + 14) * journal.MM, nrows=rows, ncols=GRID_COLS, sharex=True,
                               sharey=True, squeeze=False)
    fig.get_layout_engine().set(h_pad=0.2)  # room above each row for its panel letters
    lim = np.log2(ROUTE_LIM)
    names = {"genetics": "Genetics, pooled", **SHORT_NAMES}
    colors = {"approved": journal.BLUE, "mode_not_causal": journal.VERMILION}
    for i, ax in enumerate(axes.flat):
        if i >= len(strata):
            ax.set_visible(False)
            continue
        stratum, g = strata[i]
        g = g.set_index(["route", "outcome"])
        for y, route in enumerate(GRID_ROUTES):
            for j, (outcome, color) in enumerate(colors.items()):
                if (route, outcome) not in g.index or pd.isna(g.loc[(route, outcome), "rr"]):
                    continue
                r = g.loc[(route, outcome)]
                yo = -y + (0.16 if j == 0 else -0.16)
                ax.plot([np.log2(max(r.lo, ROUTE_LIM[0])), np.log2(min(r.hi, ROUTE_LIM[1]))], [yo, yo],
                        color=color, linewidth=0.75)
                for end, beyond, mark in ((lim[0], r.lo < ROUTE_LIM[0], "<"), (lim[1], r.hi > ROUTE_LIM[1], ">")):
                    if beyond:
                        ax.plot(end, yo, mark, markersize=2.5, color=color, clip_on=False)
                ax.plot(np.log2(r.rr), yo, "o", markersize=3, color=color, markeredgewidth=0.75,
                        markerfacecolor=color if (r.lo > 1 or r.hi < 1) else "white")
        ax.axvline(0, color=journal.INK, linewidth=0.5)
        ax.axhspan(-0.5, 0.5, color=journal.LIGHT, linewidth=0, zorder=0)
        ax.set_title(f"{stratum_name(stratum)} ({int(g.stratum_entries.iloc[0]):,})", loc="left",
                     fontsize=journal.FLOOR, fontweight="bold", pad=3)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    ticks = [0.25, 0.5, 1, 2, 4]
    for ax in axes.flat:
        ax.tick_params(axis="x", labelbottom=True)
        ax.set_xlim(*lim)
        ax.set_xticks(np.log2(ticks), [f"{x:g}" for x in ticks])
        ax.set_ylim(-len(GRID_ROUTES) + 0.5, 0.6)
        ax.set_yticks([-y for y in range(len(GRID_ROUTES))], [names[r] for r in GRID_ROUTES])
    fig.supxlabel("Unadjusted risk ratio against targets chosen any other way, within the stratum (entries in brackets)",
                  fontsize=journal.BASE)
    fig.legend(handles=[matplotlib.lines.Line2D([], [], color=c, marker="o", markersize=3, linewidth=0.75, label=l)
                        for l, c in (("Approved", journal.BLUE), ("Stopped: target not causal", journal.VERMILION))],
               loc="outside upper center", ncols=2, fontsize=journal.FLOOR, frameon=False)
    journal.letters(fig, dict(zip("abcdefghijklmnop", [ax for ax in axes.flat if ax.get_visible()])))
    journal.save(fig, trend_values(f"target_origin_routes_{kind}_grid"), t)


STRATUM_NAMES = {**render.STRATUM_NAMES, **CLASS_NAMES, "grouping": "Disease groupings",
                 "hematology": "Haematology"}  # the paper's British spelling


def stratum_order(group: tuple[str, pd.DataFrame]) -> tuple[int, int]:
    """Sort key for a (stratum, rows) group: disease classes in CLASS_NAMES order, then other strata by entries, most
    first."""
    stratum, g = group
    order = list(CLASS_NAMES)
    return order.index(stratum) if stratum in order else len(order), -int(g.stratum_entries.iloc[0])


def stratum_name(stratum: str) -> str:
    """A disease class by its outlook-figure name, a modality or disease area by its report name or its own name in
    sentence case."""
    return STRATUM_NAMES.get(stratum, stratum.replace("_", " ").capitalize())
STRATUM_ROUTE = "genetics"


@styled
def target_origin_routes_strata():
    """The pooled genetics row of target_origin_routes within each disease class (route_contrasts_by_class.csv) and
    each disease area (route_contrasts_by_area.csv): the unadjusted risk ratio of approval and of a not-causal stop for
    entries whose target came from human or tumour genetics against every other settled origin, in the stratum. A
    filled mark's 95% range excludes 1; a stratum without an estimate (too few genetic targets or no events in an arm)
    is named with its genetic entries."""
    blocks = [("By disease class", pd.read_csv(os.path.join(OUT, "target_origin", "route_contrasts_by_class.csv"))),
              ("By disease area", pd.read_csv(os.path.join(OUT, "target_origin", "route_contrasts_by_area.csv")))]
    colors = {"approved": journal.BLUE, "mode_not_causal": journal.VERMILION}
    lim = np.log2(ROUTE_LIM)
    rows, y = [], 0.0
    for title, t in blocks:
        t = t[t.route.eq(STRATUM_ROUTE) & ~t.stratum.isin(["unmapped", "other"])]
        rows.append((y, title, None))
        y -= 1
        for stratum, g in sorted(t.groupby("stratum"), key=stratum_order):
            rows.append((y, stratum_name(stratum), g.set_index("outcome")))
            y -= 1
        y -= 0.4
    fig, ax = journal.figure("double", (0.36 * len(rows) + 1.3) * 25.4 * journal.MM)
    for yi, label, g in rows:
        if g is None:
            continue
        n = int(g.exposed_entries.iloc[0]) if g.exposed_entries.notna().any() else 0
        if g.rr.isna().all():
            ax.text(lim[0] + 0.05, yi, f"too few genetic targets to estimate ({n} entr{'y' if n == 1 else 'ies'})", va="center",
                    fontsize=journal.FLOOR)
        for j, (outcome, color) in enumerate(colors.items()):
            r = g.loc[outcome]
            if pd.isna(r.rr):
                continue
            yo = yi + (0.15 if j == 0 else -0.15)
            ax.plot([np.log2(max(r.lo, ROUTE_LIM[0])), np.log2(min(r.hi, ROUTE_LIM[1]))], [yo, yo], color=color,
                    linewidth=1.0)
            for end, beyond, mark in ((lim[0], r.lo < ROUTE_LIM[0], "<"), (lim[1], r.hi > ROUTE_LIM[1], ">")):
                if beyond:
                    ax.plot(end, yo, mark, markersize=3.5, color=color, clip_on=False)
            clear = r.lo > 1 or r.hi < 1
            ax.plot(np.log2(r.rr), yo, "o", markersize=4, color=color, markeredgewidth=0.9,
                    markerfacecolor=color if clear else "white")
        if g.rr.notna().any():
            ax.text(lim[1] + 0.1, yi, f"n={n}", va="center", fontsize=journal.FLOOR)
    ax.set_yticks([yi for yi, *_ in rows], [label for _, label, _ in rows])
    for tick, (_, _, g) in zip(ax.get_yticklabels(), rows):
        if g is None:
            tick.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=journal.INK, linewidth=0.75)
    ticks = [0.25, 0.5, 1, 2, 4]
    ax.set_xticks(np.log2(ticks), [f"{x:g}×" for x in ticks])
    ax.set_xlim(*lim)
    ax.set_ylim(rows[-1][0] - 0.6, 0.6)
    ax.set_xlabel("Genetic origin against any other origin, within the stratum (unadjusted risk ratio, 95% range)")
    ax.legend(handles=[matplotlib.lines.Line2D([], [], color=c, marker="o", markersize=4, linewidth=1.0, label=l)
                       for l, c in (("Approved", journal.BLUE), ("Stopped: target not causal", journal.VERMILION))],
              loc="upper right", fontsize=journal.FLOOR, frameon=False)
    journal.save(fig, trend_values("target_origin_routes_strata"),
                 pd.concat([t.assign(block=title) for title, t in blocks]))



# The origins of the evidence-framework figure, grouped by what the evidence tests about the target-disease link
FRAMEWORK_GROUPS = [("Tests causation in people", ("human_genetics", "tumour_genetics", "clinical_observation")),
                    ("Shows association in patients", ("diseased_tissue", "observational_biomarker")),
                    ("Perturbs the target outside the patient", ("human_cell_perturbation", "cell_line_perturbation")),
                    ("Tests it in another species", ("mouse_genetics", "animal_model_pharmacology")),
                    ("Borrows a drug from another disease", ("earlier_drug_other_disease",))]
# Each group's colour, in every figure that shows kinds of evidence
GROUP_COLORS = dict(zip([title for title, _ in FRAMEWORK_GROUPS],
                        [journal.BLACK, journal.ORANGE, journal.BLUE, journal.GREEN, journal.PURPLE]))
# report.single_target why_not_one_drug for a disease no drug brings to the goal: (key, label, colour)
NOT_ONE_DRUG = [("different_patients", "Different patients need different targets", journal.ORANGE),
                ("several_targets", "Each patient needs several targets", journal.PURPLE),
                ("cant_tell", "Several kinds of drug approved, no data comparing them", journal.NEUTRAL),
                ("not_assessed", "Only one kind of drug approved, nothing to compare", journal.LIGHT)]


def origin_ratio_panel(a) -> pd.DataFrame:
    """The unadjusted risk ratio of approval for each origin against targets chosen any other way (report.target_origin
    route_contrasts), grouped by what the evidence tests (FRAMEWORK_GROUPS)."""
    t = pd.read_csv(os.path.join(OUT, "target_origin", "route_contrasts.csv"))
    t = t[t.outcome.eq("approved")].set_index("route")
    values = []
    lim = np.log2(ROUTE_LIM)
    y, ticks, labels, bold = 0.0, [], [], []
    for title, origins in FRAMEWORK_GROUPS:
        ticks.append(y)
        labels.append(title)
        bold.append(True)
        y -= 1
        for origin in origins:
            r = t.loc[origin]
            clear = r.lo > 1 or r.hi < 1
            color = journal.BLUE if r.lo > 1 else journal.VERMILION if r.hi < 1 else journal.INK
            a.plot([np.log2(r.lo), np.log2(r.hi)], [y, y], color=color, linewidth=1.0)
            a.plot(np.log2(r.rr), y, "o", markersize=4, color=color, markerfacecolor=color if clear else "white",
                   markeredgewidth=0.9)
            a.text(lim[1] + 0.08, y, f"{r.rr:.2f}× ({r.lo:.2f}–{r.hi:.2f})", va="center", fontsize=journal.FLOOR)
            ticks.append(y)
            labels.append(SHORT_NAMES.get(origin, origin))
            bold.append(False)
            values.append({"origin": origin, "rr": r.rr, "lo": r.lo, "hi": r.hi})
            y -= 1
        y -= 0.3
    a.set_yticks(ticks, labels)
    for tick, b_ in zip(a.get_yticklabels(), bold):
        tick.set_fontweight("bold" if b_ else "normal")
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.axvline(0, color=journal.INK, linewidth=0.75)
    xt = [0.25, 0.5, 1, 2, 4]
    a.set_xticks(np.log2(xt), [f"{x:g}" for x in xt])
    a.set_xlim(*lim)
    a.set_ylim(y + 0.6, 0.6)
    a.set_xlabel("Approval against targets chosen any other way (ratio)")
    return pd.DataFrame(values)


def not_one_drug_panel(b) -> pd.DataFrame:
    """The diseases with approved drugs and comparable controlled evidence, by whether one drug, several together or
    neither yet brings half of patients to the treatment goal (report.single_target universe outcome_50), then one bar
    of the diseases no drug brings to the goal, split by why (why_not_one_drug, NOT_ONE_DRUG)."""
    u = pd.read_csv(os.path.join(OUT, "single_target", "universe.csv"))
    values = []
    counts = u.outcome_50.value_counts()
    judged = int(sum(counts.get(k, 0) for k in SUPPLY_OUTCOMES))
    unsolved = u[u.outcome_50.eq("unsolved_with_drugs")].why_not_one_drug.value_counts()
    bars = [("One drug reaches the goal", int(counts.get("solved_by_one_drug", 0)), journal.BLUE),
            ("Only a combination reaches the goal", int(counts.get("solved_by_stacking", 0)), journal.SKY),
            ("No drug reaches the goal", int(counts.get("unsolved_with_drugs", 0)), "#595959")]
    for i, (label, k, color) in enumerate(bars):
        b.barh(-i, k, height=0.6, color=color, linewidth=0)
        b.text(k + judged * 0.015, -i, f"{k} ({k / judged:.0%})", va="center", fontsize=journal.FLOOR)
        values.append({"group": label, "diseases": k})
    # why no drug reaches the goal: one bar of the same diseases, split by why_not_one_drug (NOT_ONE_DRUG)
    y, left, n = -len(bars) - 0.7, 0.0, bars[-1][1]
    for key, label, color in NOT_ONE_DRUG:
        k = int(unsolved.get(key, 0))
        b.barh(y, k, left=left, height=0.6, color=color, linewidth=0.5, edgecolor="white")
        if k >= 20:
            b.text(left + k / 2, y, str(k), ha="center", va="center", fontsize=journal.FLOOR)
        values.append({"group": label, "diseases": k})
        left += k
    found = {key: int(unsolved.get(key, 0)) for key, *_ in NOT_ONE_DRUG}
    b.text(n + judged * 0.015, y, f"different patients {found['different_patients']}, "
           f"several targets {found['several_targets']}", va="center", fontsize=journal.FLOOR)
    b.plot([0, 0], [-len(bars) + 1 - 0.3, y - 0.3], color=journal.INK, linewidth=0.5)
    b.plot([n, n], [-len(bars) + 1 - 0.3, y + 0.3], color=journal.NEUTRAL, linewidth=0.5, linestyle=":")
    b.set_yticks([*(-i for i in range(len(bars))), y], [*(label for label, *_ in bars), f"Why no drug reaches it ({n})"])
    b.get_yticklabels()[-1].set_fontstyle("italic")
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    b.set_xlim(0, 160)
    b.set_xlabel(f"Diseases with approved drugs ({judged})")
    b.legend(handles=[matplotlib.patches.Patch(color=color, label=label) for _, label, color in NOT_ONE_DRUG],
             loc="upper left", bbox_to_anchor=(0, -0.32), ncols=1, fontsize=journal.FLOOR, frameon=False,
             handlelength=1.0)
    return pd.DataFrame(values)


@styled
def evidence_framework():
    """What makes target evidence predictive: (a) origin_ratio_panel, (b) not_one_drug_panel."""
    fig, (a, b) = journal.figure("double", 175 * journal.MM, nrows=2, height_ratios=[2.3, 1.15])
    values = pd.concat([origin_ratio_panel(a).assign(panel="a"), not_one_drug_panel(b).assign(panel="b")])
    journal.letters(fig, {"a": a, "b": b})
    journal.save(fig, trend_values("evidence_framework"), values)

ATLAS = os.path.join(frame.REPO, "analyses", "model-system-atlas", "lessons")
GLANCE = os.path.join(frame.REPO, "analyses", "model-system-atlas", "glance.csv")
# The efficacy headline of an atlas tile, read with the direction its headline model pointed and, for a matched yes,
# what the class's definitive efficacy evidence then showed (lessons/direction.py): (key, label, colour)
ATLAS_EFFICACY = [("yes_definitive", "Said it would work; definitive efficacy confirmed", journal.BLUE),
                  ("yes_early", "Said it would work; early readout agreed, class later stopped or still pending",
                   journal.SKY),
                  ("no_held", "Said it would not work, and it did not", journal.PURPLE),
                  ("contra", "Prediction failed, including early readouts a definitive trial reversed",
                   journal.VERMILION),
                  ("retro", "Model published after the patient result", journal.NEUTRAL),
                  ("untested", "Never compared", journal.LIGHT)]
ATLAS_BOOT, ATLAS_SEED = 2000, 20261206  # resamples of disease-mechanism pairs for panel b's intervals
# Each atlas model family (analyses/model-system-atlas/lessons/families.py) under the kind of the evidence list it is
# (pipeline.evidence_kinds), so panel b reads in the categories of the target-origin charts; a xenograft is a drug-like
# change in an animal disease model; families with no kind on the list (drug exposure and toxicology) pool apart
ATLAS_KIND = {"target_lof_genetics": "human_genetics", "pharmacogenetic_stratification": "human_genetics",
              "pharmacological_challenge_human": "clinical_observation", "allergen_challenge_human": "clinical_observation",
              "cross_indication": "clinical_observation", "expression_classifier": "diseased_tissue",
              "patient_material_ex_vivo": "human_cell_perturbation", "donor_primary_human": "human_cell_perturbation",
              "cell_line_assay": "cell_line_perturbation", "biochemical_assay": "cell_line_perturbation",
              "target_knockout": "mouse_genetics", "humanised_mouse": "mouse_genetics",
              **{f: "animal_model_pharmacology" for f in (
                  "inflammatory_disease_model", "genetic_disease_model", "metabolic_disease_model", "xenograft_cell_line",
                  "xenograft_pdx", "behaviour_cns_model", "syngeneic_tumour", "infected_or_chimeric_liver",
                  "nonrodent_disease_model", "organ_pharmacology_animal", "gemm_tumour")},
              **{f: "drug_properties" for f in ("tox_repeat_dose", "qsp_mechanistic", "pkpd_occupancy_animal",
                                                "poppk_exposure_response")}}
# Kinds drawn in panel b: at least this many compared efficacy tracks whose model said yes
MIN_KIND_TRACKS = 8


def efficacy_headlines() -> pd.DataFrame:
    """Each atlas tile's efficacy headline (glance.csv) with whether a member of its class is approved for the disease by any regulator
    (lessons engagement_vs_efficacy) and its kind of ATLAS_EFFICACY: a matched headline whose model said no is no_held;
    one whose model said yes takes what the class's definitive efficacy evidence showed (lessons efficacy_outcome,
    direction.py outcome), a definitive trial that failed counting as a failed prediction."""
    g = pd.read_csv(GLANCE, keep_default_na=False)
    g = g[g.question.eq("efficacy")].drop_duplicates("slug")[["slug", "status", "modality", "track_id"]]
    d = pd.read_csv(os.path.join(ATLAS, "efficacy_direction.csv"), keep_default_na=False)
    d = d.drop_duplicates(["slug", "track_id"]).set_index(["slug", "track_id"]).direction
    later = pd.read_csv(os.path.join(ATLAS, "efficacy_outcome.csv")).set_index("slug").outcome
    approved = pd.read_csv(os.path.join(ATLAS, "engagement_vs_efficacy.csv")).set_index("slug").approved
    yes = {"definitive": "yes_definitive", "surrogate_only": "contra", "stopped_other": "yes_early",
           "pending": "yes_early"}
    kind = ["no_held" if s == "same" and d.get((slug, k)) == "no" else yes[later[slug]] if s == "same" else s
            for slug, s, k in zip(g.slug, g.status, g.track_id)]
    return g.assign(kind=kind, approved=g.slug.map(approved))


def kind_rates(seed: int = ATLAS_SEED) -> pd.DataFrame:
    """Per evidence-list kind (ATLAS_KIND), the compared efficacy tracks whose model said the drug would work
    (lessons families.csv) and how many held, with a 95% interval from resampling disease-mechanism pairs."""
    f = pd.read_csv(os.path.join(ATLAS, "families.csv"))
    f = f[f.question.eq("efficacy") & f.final.isin(["same", "contra"]) & f.pred.eq("yes")]
    f = f.assign(kind=f.family.map(ATLAS_KIND), held=f.final.eq("same"))
    rng = np.random.default_rng(seed)
    rows = []
    for kind, g in f.groupby("kind"):
        by = g.groupby("slug").held.agg(["sum", "size"])
        draws = rng.integers(0, len(by), size=(ATLAS_BOOT, len(by)))
        share = by["sum"].to_numpy()[draws].sum(axis=1) / by["size"].to_numpy()[draws].sum(axis=1)
        rows.append({"kind": kind, "matched": int(g.held.sum()), "n": len(g), "pairs": len(by),
                     "lo": float(np.quantile(share, 0.025)), "hi": float(np.quantile(share, 0.975))})
    return pd.DataFrame(rows).set_index("kind")


def atlas_headline_panel(a, by_outcome: bool = True) -> pd.DataFrame:
    """The efficacy headline of each disease-mechanism tile of the model-system atlas (efficacy_headlines), all tiles
    and, when by_outcome, by whether a member of the class is approved for the disease by any regulator."""
    e = efficacy_headlines()
    values = []
    rows = [("All pairs", e)]
    if by_outcome:
        rows += [("Approved drug in the class", e[e.approved]), ("No approved drug yet", e[~e.approved])]
    for i, (label, x) in enumerate(rows):
        left = 0.0
        for kind, _, color in ATLAS_EFFICACY:
            w = float(x.kind.eq(kind).mean())
            a.barh(-i, w, left=left, height=0.6, color=color, linewidth=0)
            if w >= 0.07:
                a.text(left + w / 2, -i, f"{w:.0%}", ha="center", va="center", fontsize=journal.FLOOR,
                       color=journal.INK)
            left += w
            values.append({"group": label, "kind": kind, "tiles": int(x.kind.eq(kind).sum())})
        a.text(1.02, -i, f"{len(x)}", va="center", fontsize=journal.FLOOR)
    a.set_yticks([-i for i in range(len(rows))], [label for label, _ in rows])
    a.get_yticklabels()[0].set_fontweight("bold")
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.set_xlim(0, 1)
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    a.set_xlabel("Disease-mechanism pairs (number at right)")
    a.legend(handles=[matplotlib.patches.Patch(color=c, label=l) for _, l, c in ATLAS_EFFICACY], loc="upper left",
             bbox_to_anchor=(0, -0.3), ncols=2, fontsize=journal.FLOOR, frameon=False, handlelength=1.0)
    return pd.DataFrame(values)


def atlas_kind_panel(b) -> pd.DataFrame:
    """Per kind of the evidence list (ATLAS_KIND, under the headings of FRAMEWORK_GROUPS) with at least
    MIN_KIND_TRACKS compared efficacy tracks whose model said the drug would work, the share that held in patients,
    with its 95% interval from resampling disease-mechanism pairs (kind_rates)."""
    k = kind_rates()
    k = k[k.n.ge(MIN_KIND_TRACKS) & k.index.isin([x for _, kinds in FRAMEWORK_GROUPS for x in kinds])]
    values = []
    groups, names = FRAMEWORK_GROUPS, SHORT_NAMES
    y, ticks, labels, bold = 0.0, [], [], []
    for title, kinds in groups:
        shown = [x for x in kinds if x in k.index]
        if not shown:
            continue
        ticks.append(y)
        labels.append(title)
        bold.append(True)
        y -= 1
        for kind in shown:
            r = k.loc[kind]
            lo, hi = r.lo, r.hi
            b.plot([lo, hi], [y, y], color=journal.INK, linewidth=1.0)
            b.plot(r.matched / r.n, y, "o", markersize=4, color=journal.INK)
            b.text(1.03, y, f"{int(r.matched)} of {int(r.n)}", va="center", fontsize=journal.FLOOR)
            ticks.append(y)
            labels.append(names.get(kind, kind))
            bold.append(False)
            values.append({"kind": kind, "matched": int(r.matched), "tracks": int(r.n), "lo": lo,
                           "hi": hi})
            y -= 1
        y -= 0.3
    b.set_yticks(ticks, labels)
    for tick, b_ in zip(b.get_yticklabels(), bold):
        tick.set_fontweight("bold" if b_ else "normal")
    b.set_ylim(y + 0.6, 0.6)
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    b.set_xlim(0, 1)
    b.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    b.set_xlabel("Positive predictions that held in patients")
    return pd.DataFrame(values)


@styled
def model_efficacy():
    """What the efficacy predictions of preclinical models were worth: (a) atlas_headline_panel, (b)
    atlas_kind_panel."""
    fig, (a, b) = journal.figure("double", 160 * journal.MM, nrows=2, height_ratios=[0.6, 1.15])
    values = pd.concat([atlas_headline_panel(a).assign(panel="a"), atlas_kind_panel(b).assign(panel="b")])
    journal.letters(fig, {"a": a, "b": b})
    journal.save(fig, trend_values("model_efficacy"), values)


def main():
    history()
    approval_likelihood()
    if os.path.exists(os.path.join(OUT, "section2", "relative_success.csv")):
        genetic_strength()
        prediction()
    if os.path.exists(os.path.join(OUT, "section3", "commitment.csv")):
        sponsor_confound()
    if os.path.exists(os.path.join(OUT, "section2", "relative_success_by_area.csv")):
        genetics_by_area()
    if os.path.exists(os.path.join(OUT, "stop_causes", "numbers.json")):
        why_stop()
        stop_causes_by_phase()
        registered_vs_traced()
    if os.path.exists(os.path.join(OUT, "section3", "rules.csv")):
        s3_evidence_map()
        s3_specificity()
        s3_endpoints()
        s3_hypotheses()
    if os.path.exists(os.path.join(OUT, "evidence_analysis", "lines.csv")):
        evidence_translates()
    if os.path.exists(os.path.join(OUT, "evidence_analysis", "stop_risk.csv")):
        stop_ratios(EFFICACY_BLOCKS, EFFICACY_ROWS, "efficacy_risk")
        stop_ratios(SAFETY_BLOCKS, SAFETY_ROWS, "safety_risk")
    if os.path.exists(os.path.join(OUT, "target_origin", "by_origin.csv")):
        target_origin_not_causal()
    if os.path.exists(os.path.join(OUT, "target_origin", "origin_counts.csv")):
        target_origin_share()
    if os.path.exists(os.path.join(OUT, "target_origin", "origin_by_area.csv")):
        target_origin_by_area()
    if os.path.exists(os.path.join(OUT, "target_origin", "route_contrasts.csv")):
        target_origin_routes()
    if os.path.exists(os.path.join(OUT, "target_origin", "route_contrasts_by_class.csv")):
        target_origin_routes_strata()
        for name, kind in ROUTE_STRATA:
            target_origin_routes_grid(name, kind)
    if os.path.exists(os.path.join(OUT, "disease_landscape", "terms.csv")):
        disease_landscape()
    if os.path.exists(os.path.join(OUT, "disease_landscape", "drug_kinds.csv")):
        genetic_cause()
        if os.path.exists(os.path.join(OUT, "target_origin", "origin_trend.csv")) and os.path.exists(
                os.path.join(OUT, "disease_burden", "status.csv")):
            future_directions()
    if os.path.exists(os.path.join(ATLAS, "engagement_vs_efficacy.csv")):
        model_efficacy()
    if os.path.exists(os.path.join(OUT, "target_origin", "route_contrasts.csv")) and os.path.exists(
            os.path.join(OUT, "single_target", "universe.csv")):
        evidence_framework()
    if os.path.exists(os.path.join(OUT, "disease_funnel", "funnel.csv")):
        disease_funnel()
    if os.path.exists(os.path.join(OUT, "target_origin", "origin_trend_by_year.csv")):
        target_origin_yield()
        if os.path.exists(os.path.join(OUT, "single_target", "universe.csv")):
            target_supply()


if __name__ == "__main__":
    main()
