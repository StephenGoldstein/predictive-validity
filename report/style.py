"""One style for every figure in the report and the atlas.

Nature's final-submission rules: 89 mm single or 183 mm double column, at most 247 mm tall; Helvetica or Arial;
text 5 to 7 pt (7 pt labels, 6 pt annotations); panel letters 8 pt bold, lower case and upright; lines 0.25 to 1 pt;
black text; no in-figure title or subtitle (the caption carries the message); top and right spines off; Okabe-Ito
colours; 300 dpi PNG, SVG with text as text, PDF with embedded editable fonts.

Across figures: a stop cause, an efficacy reason, a kind of evidence (report.figures GROUP_COLORS) and a disease class
(report.figures CLASS_NAMES) keep one colour, name and order wherever they appear; panel letters sit at the top left of
each panel, its labels included (letters); counts on an axis take thousands separators (counts).
"""
from __future__ import annotations

import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.text
import matplotlib.ticker
from matplotlib.figure import SubFigure
from matplotlib.transforms import Bbox

MM = 1 / 25.4
SINGLE, DOUBLE, MAX_HEIGHT = 89 * MM, 183 * MM, 247 * MM   # Nature Portfolio column widths and page height, inches
BASE, FLOOR, PANEL, MAX_FONT = 7, 6, 8, 10                # points: default body; floor; default panel; max allowed

INK = "#000000"
# Okabe-Ito, colour-blind safe
BLACK, ORANGE, SKY, GREEN, YELLOW, BLUE, VERMILION, PURPLE = (
    "#000000", "#e69f00", "#56b4e9", "#009e73", "#f0e442", "#0072b2", "#d55e00", "#cc79a7")
NEUTRAL, LIGHT, MID = "#bfbfbf", "#e6e6e6", "#8c8c8c"       # fills only, never text
ACCENT = BLUE
# Efficacy and the reasons within it in shades of one orange, darkest where the target is not causal, so lightness
# carries the order; the other stop causes in colours of their own; unknown light and hatched.
EFFICACY = ("#a63603", "#e6550d", "#fd8d3c", "#fdd0a2")
CAUSES = {"efficacy": EFFICACY[1], "safety": PURPLE, "sponsor_decision": BLUE, "positive_not_advanced": SKY,
          "operational": MID, "unknown": LIGHT}

RC = {
    "font.family": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": BASE,
    "axes.labelsize": BASE, "axes.titlesize": BASE, "xtick.labelsize": BASE, "ytick.labelsize": BASE,
    "legend.fontsize": BASE, "legend.frameon": False,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False, "lines.linewidth": 1.0, "patch.linewidth": 0.5, "hatch.linewidth": 0.75,
    "hatch.color": "white", "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300,
}


def apply() -> None:
    mpl.rcParams.update(RC)


def figure(width: str = "double", height: float | None = None, **kw):
    """A figure at one of the two column widths, drawn at final size; height in inches, capped at the page."""
    w = DOUBLE if width == "double" else SINGLE
    kw.setdefault("layout", "constrained")
    return plt.subplots(figsize=(w, min(height or 0.55 * w, MAX_HEIGHT)), **kw)


def letters(fig, panels: dict) -> None:
    """Each panel's letter at the top left of the panel, its tick labels, headings and legend included: just above it
    where the figure has room, else at the figure's top edge. A panel is an Axes, a list of them or a subfigure. The
    layout is run first, at the resolution the figure is saved at, and then fixed, so the letters do not move it."""
    fig.set_dpi(RC["savefig.dpi"])
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    height = PANEL / 72 / fig.get_figheight()
    for text, panel in panels.items():
        axes = panel.axes if isinstance(panel, SubFigure) else panel if isinstance(panel, list) else [panel]
        box = Bbox.union([ax.get_tightbbox(renderer) for ax in axes]).transformed(fig.transFigure.inverted())
        fig.text(max(box.x0, 0), min(box.y1 + height, 1), text, fontsize=PANEL, fontweight="bold", ha="left", va="top",
                 color=INK)
    fig.set_layout_engine("none")


def counts(axis) -> None:
    """Thousands separators on an axis of counts."""
    axis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:,.0f}"))


def breaches(fig) -> list[str]:
    """Where the figure breaks the rules above: a width other than the two columns, a height over the page, a figure
    title, text outside FLOOR to PANEL points, or text neither black nor white (white only on dark fills)."""
    out = []
    w, h = fig.get_size_inches()
    if min(abs(w - SINGLE), abs(w - DOUBLE)) > 0.5 * MM:
        out.append(f"width {w / MM:.0f} mm, not 89 or 183 mm")
    if h > MAX_HEIGHT + 0.5 * MM:
        out.append(f"height {h / MM:.0f} mm, over {MAX_HEIGHT / MM:.0f} mm")
    if fig.get_suptitle():
        out.append(f"figure title {fig.get_suptitle()!r}")
    for t in fig.findobj(matplotlib.text.Text):
        text = t.get_text().strip()
        if not text or not t.get_visible():
            continue
        if not FLOOR <= t.get_fontsize() <= MAX_FONT:
            out.append(f"{text[:40]!r} at {t.get_fontsize():g} pt")
        if mpl.colors.to_hex(t.get_color()) not in (INK, "#ffffff"):
            out.append(f"{text[:40]!r} in {mpl.colors.to_hex(t.get_color())}")
    return out


def save(fig, stem: str, values=None) -> None:
    """PNG for the doc, SVG and PDF as the editable copies, and the plotted values as CSV for the numbers diff.
    No dates or random ids are written, so a figure whose data did not change is the same file. A figure that breaks
    the rules (breaches) is not written."""
    if problems := breaches(fig):
        plt.close(fig)
        raise ValueError(f"{os.path.basename(stem)} breaks the figure rules: " + "; ".join(problems))
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    stamp = {"png": {}, "svg": {"Date": None}, "pdf": {"CreationDate": None}}
    with plt.rc_context({"svg.hashsalt": os.path.basename(stem)}):
        for ext in ("png", "svg", "pdf"):
            fig.savefig(f"{stem}.{ext}", metadata=stamp[ext])
    if values is not None:
        values.to_csv(f"{stem}.values.csv", index=False)
    plt.close(fig)
