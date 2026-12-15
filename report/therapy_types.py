"""How each type of therapy has fared in inherited disease, where the target is known.

    python -m report.therapy_types

Programs are report.disease_landscape programs.csv rows on a disease whose class is inherited (monogenic, Mendelian
with several genes, chromosomal, Mendelian with the gene unknown), joined to preclin.dev_program for the first trial's
start and the highest phase reached, kept where at least one trial had an industry sponsor. For programs whose first
trial started 2008-2019, the share with an FDA approval for the disease, with a Wilson 95% interval; for those that
started from 2020, the highest phase reached and approvals so far. Gene editing is not a modality of its own in
preclin.moiety: edited cell and in vivo editing products fall under gene therapy or other cell therapy.

Writes report/output/therapy_types/{by_type.csv,numbers.json}.
"""
from __future__ import annotations

import json
import os

import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from report import frame

OUT = os.path.join(frame.REPO, "report", "output", "therapy_types")
INHERITED = ("monogenic", "mendelian_heterogeneous", "chromosomal", "mendelian_gene_unknown")
TYPES = {"gene_therapy": "Gene therapy", "antisense_oligonucleotide": "Antisense oligonucleotide",
         "sirna_rnai": "siRNA", "other_oligonucleotide": "Other oligonucleotide", "mrna": "mRNA",
         "protein": "Protein", "monoclonal_antibody": "Antibody", "peptide": "Peptide",
         "small_molecule": "Small molecule"}  # every other modality is "Other"
PERIODS = {"2008-2019": (2008, 2019), "2020-2026": (2020, 2026)}


def programs() -> pd.DataFrame:
    """Industry programs on inherited diseases with their therapy type, period and highest phase."""
    p = pd.read_csv(os.path.join(frame.REPO, "report", "output", "disease_landscape", "programs.csv"))
    d = frame.query("SELECT program_id, first_start, highest_phase, n_industry_trials FROM preclin.dev_program")
    p = p[p.genetics.isin(INHERITED)].merge(d, on="program_id")
    p = p[p.n_industry_trials.fillna(0) > 0]
    year = pd.to_datetime(p.first_start).dt.year
    period = pd.Series(pd.NA, index=p.index, dtype="object")
    for name, (lo, hi) in PERIODS.items():
        period[year.between(lo, hi)] = name
    return p.assign(therapy=p.modality.map(TYPES).fillna("Other"), period=period).dropna(subset=["period"])


def by_type(p: pd.DataFrame) -> pd.DataFrame:
    g = p.groupby(["period", "therapy"]).agg(
        programs=("program_id", "size"), drugs=("moiety_id", "nunique"), approved=("approved", "sum"),
        phase1=("highest_phase", lambda s: int((s <= 1).sum())), phase2=("highest_phase", lambda s: int((s == 2).sum())),
        phase3=("highest_phase", lambda s: int((s >= 3).sum()))).reset_index()
    lo, hi = proportion_confint(g.approved, g.programs, method="wilson")
    return g.assign(approved_share=g.approved / g.programs, lo=lo, hi=hi)


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    p = programs()
    t = by_type(p)
    t.to_csv(os.path.join(OUT, "by_type.csv"), index=False)
    numbers = {per: {"programs": int(len(x)), "approved": int(x.approved.sum())} for per, x in p.groupby("period")}
    json.dump(numbers, open(os.path.join(OUT, "numbers.json"), "w"), indent=1)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
