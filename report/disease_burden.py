"""Drug programs by what they act on, weighted by the burden of the diseases they were tried for.

    python -m report.disease_burden

Each program on a classified term (report.disease_landscape programs.csv) takes the GHE cause of its disease
(pipeline.disease_burden). A cause's DALYs are shared equally among the programs on its diseases, so each cause's burden
counts once however many programs it drew, and a class's row (genetics) weights each target role (target_role) by
the burden its programs carry. Programs on a disease GHE counts under no cause carry no weight; causes no program
reaches are counted apart, by GHE group.

The disease map weighted by burden (status.csv): each distinct disease (report.disease_landscape distinct) carries its
share of its cause's DALYs (pipeline.disease_burden shares: the diseases a model names as carrying the cause's burden
take their estimated share, the rest an even part of what is left), and each class's DALYs are split by how far drugs
have got with its diseases (family_status).

Burden by how targets were chosen (origins.csv): each drug group of the target-origin trend
(report.target_origin trend_targets.csv: targets first tested 2008-2019, with their origin and whether an approval
followed within the trend's years) is placed on its distinct disease (the disease itself when distinct, else the
smallest distinct disease above it), and per origin the DALYs of the distinct diseases its targets were tested in are
summed, each disease once, with those where one of its targets led to an approval apart. Beside them, the DALYs the
origin could address: the distinct diseases for which that kind of evidence already exists for at least one target
(REACH: Open Targets evidence by data source, and the animal disease models of the literature screen), each disease
counted once; an origin with no disease-wide record of its evidence has none.

Writes report/output/disease_burden/: origins.csv (per origin: distinct diseases and their DALYs, tested and with an
approval), status.csv (per genetics class and family_status: distinct diseases and
DALYs), roles.csv (per genetics class: DALYs carried, programs weighted, the
DALY-weighted share of each target role, and the unweighted share for comparison), causes.csv (per GHE cause: DALYs,
programs, the classes of its programs) and numbers.json.
"""
from __future__ import annotations

import json
import os

import pandas as pd

from pipeline.opentargets import GERMLINE_DATASOURCES
from pipeline.disease_burden import NONE, causes, cause_of, shares
from report import frame
from pipeline.disease_genetics import DESCENDANTS_SQL
from report.disease_landscape import COUNTED, OUT as LANDSCAPE, TARGET_ROLES

OUT = os.path.join(frame.REPO, "report", "output", "disease_burden")
TREND_TARGETS = os.path.join(frame.REPO, "report", "output", "target_origin", "trend_targets.csv")
# Where each origin's kind of evidence is recorded disease by disease: Open Targets data sources (ot_evidence, loaded
# by pipeline.opentargets, ClinVar to its pathogenic calls), or the animal disease models of the literature screen;
# with the disease classes it counts in (None for all) and the least Open Targets score a record needs: somatic drivers
# count for cancers only. human_genetics_strong keeps the genetic records scored at least STRONG_SCORE: every curated
# Mendelian gene-disease link (scored 1), and the fine-mapped GWAS genes, gene-burden results and ClinVar calls their
# sources are confident in, outside infectious disease, whose targets lie in the pathogen's genome.
STRONG_SCORE = 0.5
NOT_INFECTIOUS = tuple(c for c in COUNTED if c != "infectious")
REACH = {"human_genetics": ("ot", GERMLINE_DATASOURCES, None, 0.0),
         "human_genetics_strong": ("ot", GERMLINE_DATASOURCES, NOT_INFECTIOUS, STRONG_SCORE),
         "tumour_genetics": ("ot", ("cancer_gene_census", "intogen", "eva_somatic"), ("cancer",), 0.0),
         "mouse_genetics": ("ot", ("impc",), None, 0.0),
         "animal_model_pharmacology": ("models", (), None, 0.0)}
OT_DISEASES_SQL = """SELECT DISTINCT disease_id AS mondo_id FROM preclin.ot_evidence
                     WHERE datasource = ANY(%s) AND score >= %s"""
MODEL_DISEASES_SQL = "SELECT DISTINCT mondo_id FROM preclin.literature_model_disease WHERE mondo_id IS NOT NULL"
ROLES = list(TARGET_ROLES.values())


def weighted(p: pd.DataFrame, c: pd.DataFrame) -> pd.DataFrame:
    """Programs p (genetics, target_role, mondo_id) with code from cause_of: per genetics class, DALYs carried,
    programs with weight, and per role the DALY-weighted and unweighted shares."""
    p = p[p.code.ne(NONE)].merge(c[["code", "dalys"]], on="code")
    p = p.assign(weight=p.dalys / p.groupby("code").code.transform("size"))
    rows = []
    for g, x in p.groupby("genetics"):
        w = x.groupby("target_role").weight.sum()
        n = x.target_role.value_counts()
        rows.append({"genetics": g, "dalys": x.weight.sum(), "programs": len(x),
                     **{r: w.get(r, 0) / w.sum() for r in ROLES},
                     **{f"{r} (unweighted)": n.get(r, 0) / len(x) for r in ROLES}})
    return pd.DataFrame(rows).sort_values("dalys", ascending=False)


def by_status(t: pd.DataFrame, c: pd.DataFrame) -> pd.DataFrame:
    """Distinct terms t (genetics, family_status, code, share): per genetics class and family_status, the distinct
    diseases and the DALYs they carry, each its share of its cause's DALYs."""
    t = t[t.code.ne(NONE)].merge(c[["code", "dalys"]], on="code")
    t = t.assign(weight=t.dalys * t.share)
    return (t.groupby(["genetics", "family_status"]).agg(diseases=("mondo_id", "size"), dalys=("weight", "sum"))
            .reset_index())


def distinct_terms() -> pd.DataFrame:
    """The landscape's distinct diseases (report.disease_landscape terms.csv) with each one's GHE cause code (NONE when
    it has none) and share of that cause's DALYs (pipeline.disease_burden shares)."""
    t = pd.read_csv(os.path.join(LANDSCAPE, "terms.csv"))
    t = t[t.distinct].merge(shares(), on="mondo_id", how="left")
    return t.assign(code=t.code.fillna(NONE).astype(int))


def dalys_of(t: pd.DataFrame, c: pd.DataFrame) -> pd.Series:
    """Each distinct disease of t (distinct_terms) placed under a GHE cause: its share of the cause's DALYs."""
    x = t[t.code.ne(NONE)].merge(c[["code", "dalys"]], on="code")
    return pd.Series((x.dalys * x.share).to_numpy(), index=x.mondo_id)


def distinct_of(ids: set[str], distinct: set[str], descendants: pd.DataFrame) -> dict[str, str]:
    """Each MONDO id in ids mapped to itself when distinct, else to the distinct ancestor with the fewest descendants
    (descendants: mondo_id, descendant); ids under no distinct disease are left out."""
    size = descendants.groupby("mondo_id").size()
    anc = descendants[descendants.descendant.isin(ids - distinct) & descendants.mondo_id.isin(distinct)]
    anc = anc.assign(size=anc.mondo_id.map(size)).sort_values("size")
    return {**anc.drop_duplicates("descendant").set_index("descendant").mondo_id.to_dict(),
            **{m: m for m in ids & distinct}}


def by_origin(targets: pd.DataFrame, dalys: pd.Series) -> pd.DataFrame:
    """targets (origin, disease, approved) and each distinct disease's DALYs: per origin, the distinct diseases its
    targets were tested in and with an approval, and the DALYs of each, every disease counted once per origin."""
    t = targets.dropna(subset=["disease"]).assign(dalys=lambda x: x.disease.map(dalys).fillna(0.0))
    rows = []
    for origin, g in t.groupby("origin"):
        tested = g.drop_duplicates("disease")
        won = g[g.approved.astype(bool)].drop_duplicates("disease")
        rows.append({"origin": origin, "targets": len(g), "diseases": len(tested), "dalys": tested.dalys.sum(),
                     "diseases_approved": len(won), "dalys_approved": won.dalys.sum()})
    return pd.DataFrame(rows).sort_values("dalys", ascending=False)


def reach(genetics: pd.Series, descendants: pd.DataFrame, dalys: pd.Series) -> dict[str, dict]:
    """Per origin of REACH, the distinct diseases (genetics: distinct disease -> class) its kind of evidence exists
    for, in the classes it counts in (a subtype's evidence counts for the distinct disease it folds into), and their
    DALYs. An origin's reach is an upper bound: one record of the evidence for one target is enough."""
    out = {}
    for origin, (where, sources, classes, least) in REACH.items():
        ids = set(frame.query(OT_DISEASES_SQL, (list(sources), least)).mondo_id if where == "ot"
                  else frame.query(MODEL_DISEASES_SQL).mondo_id)
        reached = {d for d in distinct_of(ids, set(genetics.index), descendants).values()
                   if classes is None or genetics[d] in classes}
        out[origin] = {"diseases_could": len(reached), "dalys_could": float(dalys.reindex(list(reached)).fillna(0).sum())}
    return out


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    c = causes()
    p = pd.read_csv(os.path.join(LANDSCAPE, "programs.csv")).merge(cause_of(), on="mondo_id", how="left")
    p["code"] = p.code.fillna(NONE).astype(int)
    t = distinct_terms()
    status = by_status(t, c)
    status.to_csv(os.path.join(OUT, "status.csv"), index=False)
    dalys = dalys_of(t, c)
    tt = pd.read_csv(TREND_TARGETS)
    descendants = frame.query(DESCENDANTS_SQL)
    to_distinct = distinct_of(set(tt.mondo_id), set(t.mondo_id), descendants)
    origins = by_origin(tt.assign(disease=tt.mondo_id.map(to_distinct)), dalys)
    could = pd.DataFrame.from_dict(reach(t.set_index("mondo_id").genetics, descendants, dalys), orient="index")
    origins = origins.merge(could, left_on="origin", right_index=True, how="left")
    strong = could.loc["human_genetics_strong"]
    origins.loc[origins.origin.eq("human_genetics"), ["diseases_strong", "dalys_strong"]] = (
        strong.diseases_could, strong.dalys_could)
    origins.to_csv(os.path.join(OUT, "origins.csv"), index=False)
    roles = weighted(p, c)
    roles.to_csv(os.path.join(OUT, "roles.csv"), index=False)
    reached = p[p.code.ne(NONE)].groupby("code").agg(programs=("program_id", "size"),
                                                     classes=("genetics", lambda s: "; ".join(sorted(set(s)))))
    per_cause = c.merge(reached, on="code", how="left").fillna({"programs": 0, "classes": ""})
    per_cause.to_csv(os.path.join(OUT, "causes.csv"), index=False)
    total = float(c.dalys.sum())
    untouched = per_cause[per_cause.programs.eq(0)]
    n = {"dalys_total": total, "dalys_reached": float(per_cause[per_cause.programs.gt(0)].dalys.sum()),
         "dalys_placed": float(dalys.sum()),
         "dalys_placed_outside_infection": float(dalys[t.set_index("mondo_id").genetics.reindex(dalys.index)
                                                       .ne("infectious")].sum()),
         "programs": len(p), "programs_no_cause": int(p.code.eq(NONE).sum()),
         "distinct_no_cause": int(t.code.eq(NONE).sum()), "distinct": len(t),
         "causes": len(c), "causes_reached": int(per_cause.programs.gt(0).sum()),
         "untouched_by_group": {str(g): float(v) for g, v in untouched.groupby(
             untouched.group.fillna("").str.split(" > ").str[0]).dalys.sum().sort_values(ascending=False).items()}}
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(n, f, indent=1)
    print(status.pivot_table(index="genetics", columns="family_status", values="dalys", fill_value=0)
          .div(1e6).round(1).to_string())
    print(origins.assign(dalys=origins.dalys / 1e6, dalys_approved=origins.dalys_approved / 1e6,
                         dalys_could=origins.dalys_could / 1e6).round(1)
          .to_string(index=False))
    print(roles.round(3).to_string(index=False))
    print(json.dumps({k: v for k, v in n.items() if k != "untouched_by_group"}, indent=1))
    print(untouched.sort_values("dalys", ascending=False).head(15)[["cause", "dalys"]].to_string(index=False))


if __name__ == "__main__":
    main()
