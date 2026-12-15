"""The lessons figures in the journal style of report.style.

atlas_lessons.*          a  tiles whose engagement headline matched, by efficacy headline: by class outcome, by the engagement
                            readout's tier and by area, each with the contradicted share and its Wilson 95 % interval
                         b  the typed safety contradictions by harm class, one count per (model system, harm, type):
                            silent on the harm, said there would be none, false alarm
atlas_lessons_families.* the family forests (efficacy yes-PPV and safety held), supplementary

Called by lessons.py figure; draws from the CSVs beside it. The caption carries each panel's message, so the figures
have no titles."""
from __future__ import annotations

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from report import style as journal  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from families import FAMILIES  # noqa: E402

HARM_LABEL = {"immune": "Immune-mediated", "liver": "Liver", "cardiovascular": "Cardiovascular",
              "metabolic_endocrine_bone": "Metabolic, endocrine, bone", "haematological": "Haematological",
              "gastrointestinal": "Gastrointestinal", "cns": "CNS", "skin": "Skin", "ocular": "Ocular",
              "respiratory": "Respiratory", "renal": "Renal", "musculoskeletal": "Musculoskeletal", "other": "Other"}
TYPE_STYLE = {"silent": (journal.VERMILION, None, "Silent on the harm"),
              "stated_safe": (journal.VERMILION, "////", "Said there would be no harm"),
              "false_alarm": (journal.ORANGE, None, "False alarm")}
EFF_STYLE = {"matched": (journal.BLUE, "Efficacy held"), "contradicted": (journal.VERMILION, "Efficacy failed"),
             "not_compared": (journal.LIGHT, "Efficacy never compared")}
GROUP_LABEL = {"outcome": "Class outcome", "tier": "Engagement readout", "area": "Disease area"}


def axes(ax) -> None:
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def bold_ticks(ax, ticks: list[float], labels: list[str], bold: list[bool]) -> None:
    ax.set_yticks(ticks, labels)
    for tick, b in zip(ax.get_yticklabels(), bold):
        tick.set_fontweight("bold" if b else "normal")


def engagement_panel(ax, es: pd.DataFrame, n_tiles: int) -> pd.DataFrame:
    """One 100 % stacked bar per row of the engagement summary, grouped, the failed share and its interval at the right."""
    y, ticks, labels, bold, values = 0.0, [], [], [], []
    for group in ["outcome", "tier", "area"]:
        ticks.append(y), labels.append(GROUP_LABEL[group]), bold.append(True)
        y -= 1
        for r in es[es.group == group].itertuples():
            x = 0.0
            for key, (color, _) in EFF_STYLE.items():
                n = getattr(r, key)
                if not n:
                    continue
                w = n / r.n
                ax.barh(y, w, left=x, height=0.7, color=color, edgecolor="white", linewidth=0.5)
                if w > 0.08:
                    ax.text(x + w / 2, y, str(n), fontsize=journal.FLOOR, ha="center", va="center",
                            color=journal.INK if key == "not_compared" else "white")
                x += w
            ax.text(1.03, y, f"{r.contradicted} of {r.n}  {100 * r.share:.0f}% ({100 * r.lo:.0f}–{100 * r.hi:.0f})",
                    fontsize=journal.FLOOR, ha="left", va="center")
            ticks.append(y), labels.append(r.label), bold.append(False)
            values.append({"panel": "a", "group": group, "label": r.label, "n": r.n, "matched": r.matched,
                           "contradicted": r.contradicted, "not_compared": r.not_compared, "lo": r.lo, "hi": r.hi})
            y -= 1
        y -= 0.3
    bold_ticks(ax, ticks, labels, bold)
    ax.text(1.03, 0.0, "Efficacy failed (95% CI)", fontsize=journal.FLOOR, ha="left", va="center", fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(y + 0.6, 0.6)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    n_held = int(es[es.group == "outcome"].n.sum())
    ax.set_xlabel(f"Pairs whose engagement prediction held ({n_held} of {n_tiles})")
    ax.legend(handles=[Patch(facecolor=c, label=l) for c, l in EFF_STYLE.values()], loc="upper left",
              bbox_to_anchor=(0, -0.09), ncols=3, fontsize=journal.FLOOR, handlelength=1.0)
    axes(ax)
    return pd.DataFrame(values)


def safety_panel(ax, u: pd.DataFrame, n_systems: int, n_tracks: int) -> pd.DataFrame:
    """Stacked counts per harm class from the unique (system, harm, type) rows."""
    counts = u.harm.value_counts()
    by_type = pd.crosstab(u.harm, u.type)
    values = []
    for i, harm in enumerate(counts.index):
        left = 0
        for key, (color, hatch, _) in TYPE_STYLE.items():
            n = int(by_type.loc[harm].get(key, 0))
            if n:
                ax.barh(-i, n, left=left, height=0.7, color=color, edgecolor="white", linewidth=0.5, hatch=hatch)
                left += n
            values.append({"panel": "b", "harm": harm, "type": key, "n": n})
        ax.text(left + 0.4, -i, str(left), fontsize=journal.FLOOR, ha="left", va="center")
    ax.set_yticks([-i for i in range(len(counts))], [HARM_LABEL[h] for h in counts.index])
    ax.set_ylim(-len(counts) + 0.4, 0.6)
    ax.set_xlim(0, counts.max() + 3)
    ax.set_xlabel(f"Safety predictions that failed: {n_systems} model systems ({n_tracks} predictions)")
    ax.legend(handles=[Patch(facecolor=c, hatch=h, edgecolor="white", label=l) for c, h, l in TYPE_STYLE.values()],
              loc="lower right", ncols=1, fontsize=journal.FLOOR, handlelength=1.0)
    axes(ax)
    return pd.DataFrame(values)


def draw(es: pd.DataFrame, n_tiles: int, u: pd.DataFrame, n_tracks: int, out: str) -> None:
    with plt.rc_context(journal.RC):
        fig, (a, b) = journal.figure("double", 175 * journal.MM, nrows=2, height_ratios=[1.45, 1])
        va = engagement_panel(a, es, n_tiles)
        vb = safety_panel(b, u, u.model_id.nunique(), n_tracks)
        journal.letters(fig, {"a": a, "b": b})
        journal.save(fig, out, pd.concat([va, vb]))
    print(f"wrote {out}.png/.pdf/.svg")


def forest(ax, r: pd.DataFrame, xlabel: str, gap: float = 0.03) -> pd.DataFrame:
    """Dot and interval per family, ranked families first, the rest below a rule; held of compared and pairs at right,
    gap of the axis clear of it."""
    ranked = r[r.rankable].sort_values(["ppv", "n_tiles"], ascending=[False, False])
    rest = r[~r.rankable].sort_values(["n_tiles", "ppv"], ascending=[False, False])
    rows = pd.concat([ranked, rest]).reset_index(drop=True)
    n_rank = len(ranked)
    ys, y = [], 0.0
    for i in range(len(rows)):
        if i == n_rank:
            y -= 0.7
        ys.append(y)
        y -= 1.0
    pooled = r.pooled.iloc[0]
    ax.axvline(pooled, color=journal.INK, lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax.text(pooled, 0.9, f"All families {pooled:.0%}", fontsize=journal.FLOOR, ha="center", va="bottom")
    values = []
    for (_, row), yy in zip(rows.iterrows(), ys):
        if row.rankable:
            ax.plot([row.lo, row.hi], [yy, yy], color=journal.INK, lw=1.0, solid_capstyle="butt", zorder=2)
            ax.plot(row.ppv, yy, "o", ms=4, color=journal.INK, zorder=3, clip_on=False)
        else:
            ax.plot(row.ppv, yy, "o", ms=4, markerfacecolor="white", markeredgecolor=journal.INK,
                    markeredgewidth=0.75, zorder=3, clip_on=False)
        ax.text(1 + gap, yy, f"{row.matched} of {row.n_tracks}  ({row.n_tiles} pair{'s' if row.n_tiles != 1 else ''})", fontsize=journal.FLOOR,
                ha="left", va="center")
        values.append({"family": row.family, "matched": row.matched, "tracks": row.n_tracks, "pairs": row.n_tiles,
                       "share": row.ppv, "lo": row.lo if row.rankable else None, "hi": row.hi if row.rankable else None})
    ax.set_yticks(ys, [FAMILIES[f][1] for f in rows.family])
    if n_rank < len(rows):
        yr = ys[n_rank] + 0.85
        ax.axhline(yr, color=journal.NEUTRAL, lw=0.5)
        ax.text(1 + gap, yr, "Fewer than 4 pairs", fontsize=journal.FLOOR, ha="left", va="center", style="italic")
    ax.set_xlim(0, 1)
    ax.set_ylim(min(ys) - 0.7, 1.9)
    ax.spines["bottom"].set_bounds(0, 1)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_xlabel(xlabel)
    axes(ax)
    return pd.DataFrame(values)


def draw_families(rates: pd.DataFrame, out: str) -> None:
    """Supplementary: the family forests. A family's rate follows the classes it served; the by-outcome CSV is the control."""
    eff, saf = rates[rates.q == "efficacy"], rates[rates.q == "safety"]
    with plt.rc_context(journal.RC):
        fig, (a, b) = journal.figure("double", 240 * journal.MM, nrows=2, height_ratios=[len(eff) + 3, len(saf) + 3])
        va = forest(a, eff, "Predictions that the drug would work that held in patients")
        vb = forest(b, saf, "Safety predictions that held in patients")
        journal.letters(fig, {"a": a, "b": b})
        journal.save(fig, out, pd.concat([va.assign(panel="a"), vb.assign(panel="b")]))
    print(f"wrote {out}.png/.pdf/.svg")
