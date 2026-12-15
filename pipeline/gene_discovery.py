"""Who first found each gene of the inherited diseases: the first published report that germline variants in the gene
cause the disease, and the group that made it.

    python -m pipeline.gene_discovery trace    # LLM with web search: the first report of every pair -> llm_decision
    python -m pipeline.gene_discovery verify   # PubMed record of each cited paper; the table -> preclin.gene_discovery
    python -m pipeline.gene_discovery recheck  # LLM with web search: each pair traced at medium or low confidence
                                               #   searched again for an earlier report; run verify again after it
    python -m pipeline.gene_discovery repair   # LLM with web search: the PubMed record of each pair verify left
                                               #   unresolved; run verify again after it
    python -m pipeline.gene_discovery institutions  # LLM: each institution's standard name, merged within each
                                                    #   country; run verify again after it
    python -m pipeline.gene_discovery summary  # counts by institution type, country and decade

The pairs are every gene curated as the cause of a disease of class monogenic or mendelian_heterogeneous
(preclin.disease_class): OMIM, HPO and Orphanet genes (preclin.curated_disease_genetics, gene_known) and MONDO's causal
genes (preclin.mondo_causal_gene). A pair whose gene is also curated for one of the disease's MONDO subtypes is the same
discovery, made on the subtype, so it is traced once there and the broader term takes its answer (inherited_from).

Orphanet's own citations are not used: in a seeded check of 40 pairs its earliest cited paper was the first report in 29
and a later confirmation in 11 (e.g. MSH6 in Lynch syndrome, cited 2015, first reported 1997), so each pair is traced
afresh. The model searches PubMed and the web for the paper that first identified the gene as the cause (for a disease
first mapped to a locus, the paper that found the gene) and reports its senior author's institution, country and kind
of institution. verify finds each traced paper in PubMed: the traced PMID when PubMed's title for it matches the traced
title, else the PMID a title search finds (a traced PMID can point to another paper), and records whether its title or
abstract names the gene by its symbol, a previous symbol, an alias or its full name (HGNC).
"""
from __future__ import annotations

import argparse
import difflib
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter

import pandas as pd
from psycopg2.extras import execute_values

from pipeline import llm
from report import frame

CLASSES = ("monogenic", "mendelian_heterogeneous")
PAIRS_SQL = """WITH cls AS (SELECT mondo_id FROM preclin.disease_class WHERE class = ANY(%s)),
               g AS (SELECT c.mondo_id, unnest(c.genes) AS symbol FROM preclin.curated_disease_genetics c
                     JOIN cls USING (mondo_id) WHERE c.status = 'gene_known'
                     UNION SELECT m.mondo_id, m.symbol FROM preclin.mondo_causal_gene m JOIN cls USING (mondo_id))
               SELECT DISTINCT g.mondo_id, g.symbol, t.label, left(t.definition, 500) AS definition
               FROM g JOIN preclin.ontology_term t ON t.ontology = 'MONDO' AND t.term_id = g.mondo_id"""
SUBTYPES_SQL = """SELECT ancestor_id, term_id FROM preclin.ontology_ancestor
                  WHERE ontology = 'MONDO' AND ancestor_id = ANY(%s) AND term_id = ANY(%s)"""
INSTITUTION_TYPES = ("university", "hospital", "government_institute", "nonprofit_institute", "company", "consortium")

SYSTEM = """You find who first identified a gene as the cause of an inherited disease: the first published report that germline variants in the gene cause the disease. Not a later confirmation, a review, or a report of a further family. If the disease was first linked to a chromosomal locus and the gene found later, the answer is the paper that identified the gene. If the gene was first reported for a broader or overlapping condition and the disease named here is the same condition under another name, give that first report.

Search PubMed and the web (OMIM's allelic variant references, GeneReviews and the original papers are good sources). Use at most a handful of searches.

Return:
- pmid: the paper's PubMed ID, digits only ("" only if it has none).
- year: its year of publication.
- title: its title.
- senior_author: the last (senior) author, as "Initials Surname".
- institution: the senior author's institution at the time, as named in the paper.
- country: the institution's country.
- institution_type: university (including university medical schools and university hospitals), hospital (a hospital or medical centre not part of a university), government_institute (a national or state research institute such as the NIH, INSERM or RIKEN), nonprofit_institute (an independent research institute or foundation, such as the Broad Institute or the Wellcome Sanger Institute), company, or consortium (a multi-institution collaboration the paper is credited to).
- confidence: high (the paper states the gene as the cause and nothing earlier is known), medium, or low.
- evidence: one sentence on why this is the first report."""
SCHEMA = {"type": "object",
          "properties": {"pmid": {"type": "string"}, "year": {"type": "integer"}, "title": {"type": "string"},
                         "senior_author": {"type": "string"}, "institution": {"type": "string"},
                         "country": {"type": "string"}, "institution_type": {"type": "string",
                                                                              "enum": list(INSTITUTION_TYPES)},
                         "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
                         "evidence": {"type": "string"}},
          "required": ["pmid", "year", "title", "senior_author", "institution", "country", "institution_type",
                       "confidence", "evidence"],
          "additionalProperties": False}
TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 5}]


def validate(_p: dict, out: dict) -> None:
    if out["pmid"] and not out["pmid"].isdigit():
        raise ValueError(f"pmid {out['pmid']!r} is not digits")
    if not 1900 <= out["year"] <= 2026:
        raise ValueError(f"year {out['year']}")
    if not out["institution"].strip() or not out["country"].strip():
        raise ValueError("no institution or country")


def render(p: dict) -> str:
    definition = f"\nDefinition: {p['definition']}" if p.get("definition") else ""
    return f"Gene: {p['symbol']}\nDisease: {p['disease']} ({p['mondo_id']}){definition}"


TASK = llm.Task(name="gene_discovery_source", prompt_version="v1", schema_version="v1", system=SYSTEM, schema=SCHEMA,
                render=render, validate=validate, subject_type="gene_disease", model="claude-opus-5-5",
                effort="medium", max_tokens=12000, tools=TOOLS)
METHOD = "gene_discovery_source@v1"


RECHECK_SYSTEM = SYSTEM.replace("Use at most a handful of searches.", """An earlier search named the paper below as the first report but was not sure of it. Check it: search for any earlier paper that identified the gene as the cause (OMIM's earliest allelic variant reference, GeneReviews' molecular genetics section, the named paper's own introduction and the reviews that cite it), and confirm the named paper only when nothing earlier is found. Use up to ten searches.""")
RECHECK_TOOLS = [{"type": "web_search_20260209", "name": "web_search", "max_uses": 10}]


def render_recheck(p: dict) -> str:
    e = p["earlier"]
    return (render(p) + f"\nNamed as the first report ({e['confidence']} confidence): {e['title']} ({e['year']}), "
            f"PMID {e['pmid'] or 'none'}, {e['institution']}, {e['country']}.\nWhy: {e['evidence']}")


RECHECK_TASK = llm.Task(name="gene_discovery_recheck", prompt_version="v1", schema_version="v1",
                        system=RECHECK_SYSTEM, schema=SCHEMA, render=render_recheck, validate=validate,
                        subject_type="gene_disease", model="claude-opus-5-5", effort="high", max_tokens=16000,
                        tools=RECHECK_TOOLS)


def traced() -> dict[str, tuple[int, dict]]:
    """Each traced pair's answer, key -> (llm_decision_id, output): the recheck's where one was made, else the trace's."""
    out = {}
    for task in (TASK, RECHECK_TASK):
        d = llm.latest_decisions(task.name, task.prompt_version)
        out.update({k: (i, o) for k, i, o in zip(d.key, d.llm_decision_id, d.parsed_output)})
    return out


REPAIR_SYSTEM = """You find a paper's record in PubMed. You are given a gene, a disease and a paper that was named as the first report that the gene causes the disease, with a PubMed ID that may be wrong and a title that may be paraphrased. Search PubMed for the paper and return its PubMed ID and its title exactly as PubMed gives it. If the named paper is not in PubMed but another paper in PubMed is the first report, return that one; if none can be found, return pmid "" and title ""."""
REPAIR_SCHEMA = {"type": "object", "properties": {"pmid": {"type": "string"}, "title": {"type": "string"}},
                 "required": ["pmid", "title"], "additionalProperties": False}


def render_repair(p: dict) -> str:
    return (f"Gene: {p['symbol']}\nDisease: {p['disease']}\nNamed paper: {p['title']} ({p['year']}), "
            f"PMID given: {p['pmid'] or 'none'}")


REPAIR_TASK = llm.Task(name="gene_discovery_pmid", prompt_version="v1", schema_version="v1", system=REPAIR_SYSTEM,
                       schema=REPAIR_SCHEMA, render=render_repair, subject_type="gene_disease",
                       model="claude-opus-5-5", effort="medium", max_tokens=8000, tools=TOOLS)


INSTITUTION_SYSTEM = """You give the standard name of the institution a scientific paper's senior author worked at. You are given the institution as the paper or a summary named it (often with a department, lab or city) and its country. Return the institution's current official English name at the level a reader would cite: the university (a university's medical school, hospital or department takes the university's name), an independent hospital or research institute not part of a university, or, for a government research institute, its national agency (any NIH institute or branch is "National Institutes of Health"; INSERM, CNRS and the Max Planck institutes keep their own names, e.g. "Max Planck Institute for Molecular Genetics"). A university hospital that is a separate legal entity with its own name (e.g. "Radboud University Medical Center", "King Faisal Specialist Hospital and Research Centre") keeps that name. Where several institutions are listed, take the first. Do not abbreviate."""
INSTITUTION_SCHEMA = {"type": "object", "properties": {"name": {"type": "string"}}, "required": ["name"],
                      "additionalProperties": False}


def render_institution(p: dict) -> str:
    return f"Institution as named: {p['institution']}\nCountry: {p['country']}"


INSTITUTION_TASK = llm.Task(name="gene_discovery_institution", prompt_version="v1", schema_version="v1",
                            system=INSTITUTION_SYSTEM, schema=INSTITUTION_SCHEMA, render=render_institution,
                            subject_type="institution", model="claude-sonnet-5", effort="low", max_tokens=400)
MERGE_SYSTEM = """You merge institution names that refer to the same institution. You are given the standard names given to the institutions of one country's scientific papers. Some refer to the same institution under different spellings or levels (e.g. "Radboud University Nijmegen Medical Centre" and "Radboud University Medical Center"; "King Faisal Specialist Hospital and Research Center" and "King Faisal Specialist Hospital and Research Centre"). Return every name that should be merged, with the one name it should take, the most complete current name of the group. Names that are distinct institutions stay apart: different universities, or a university and an independent institute in the same city. Return only names that change."""
MERGE_SCHEMA = {"type": "object",
                "properties": {"merges": {"type": "array", "items": {
                    "type": "object", "properties": {"name": {"type": "string"}, "into": {"type": "string"}},
                    "required": ["name", "into"], "additionalProperties": False}}},
                "required": ["merges"], "additionalProperties": False}


def render_merge(p: dict) -> str:
    return f"Country: {p['country']}\nNames:\n" + "\n".join(f"- {n}" for n in p["names"])


def validate_merge(p: dict, out: dict) -> None:
    names = set(p["names"])
    for m in out["merges"]:
        if m["name"] not in names or m["into"] not in names:
            raise ValueError(f"merges a name not in the list: {m}")


MERGE_TASK = llm.Task(name="gene_discovery_institution_merge", prompt_version="v1", schema_version="v1",
                      system=MERGE_SYSTEM, schema=MERGE_SCHEMA, render=render_merge, validate=validate_merge,
                      subject_type="country", model="claude-opus-5-5", effort="medium", max_tokens=32000)


def pairs() -> pd.DataFrame:
    """Every (mondo_id, symbol) pair of CLASSES, with inherited_from: the subtype it takes its answer from, or null for a
    pair traced itself (the most specific term of its gene)."""
    p = frame.query(PAIRS_SQL, (list(CLASSES),))
    ids = list(p.mondo_id.unique())
    sub = frame.query(SUBTYPES_SQL, (ids, ids))
    sub = sub.merge(p[["mondo_id", "symbol"]], left_on="term_id", right_on="mondo_id")[["ancestor_id", "term_id",
                                                                                       "symbol"]]
    sub = sub[sub.ancestor_id.ne(sub.term_id)]
    broader = set(zip(sub.ancestor_id, sub.symbol))  # pairs with a subtype curated with the same gene
    leaves = sub[[(t, s) not in broader for t, s in zip(sub.term_id, sub.symbol)]]  # inherit from the deepest
    first = leaves.sort_values("term_id").drop_duplicates(["ancestor_id", "symbol"])
    inherit = {(a, s): t for a, t, s in zip(first.ancestor_id, first.term_id, first.symbol)}
    p["inherited_from"] = [inherit.get((m, s)) for m, s in zip(p.mondo_id, p.symbol)]
    return p


def key(mondo_id: str, symbol: str) -> str:
    return f"{mondo_id}|{symbol}"


def trace(_args) -> None:
    p = pairs()
    own = p[p.inherited_from.isna()]
    items = {key(r.mondo_id, r.symbol): {"mondo_id": r.mondo_id, "symbol": r.symbol, "disease": r.label,
                                         **({"definition": r.definition} if isinstance(r.definition, str) else {})}
             for r in own.itertuples()}
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, METHOD, "First report of each inherited disease's gene", SYSTEM,
                          ["preclin.disease_class", "preclin.curated_disease_genetics", "preclin.mondo_causal_gene",
                           "web search"],
                          {"task": TASK.name, "model": TASK.model, "effort": TASK.effort, "tools": TOOLS})
        conn.commit()
    decided = llm.decisions(llm.run(TASK, items))
    print(f"pairs={len(p)} traced={len(items)} decided={len(decided)}")


def pubmed(pmids: list[str]) -> dict[str, dict]:
    """Year, title and title-plus-abstract text of each PMID from PubMed (efetch), in batches."""
    out = {}
    for i in range(0, len(pmids), 200):
        data = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids[i:i + 200]), "retmode": "xml"}).encode()
        for attempt in range(5):
            try:
                root = ET.fromstring(urllib.request.urlopen(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi", data, timeout=120).read())
                break
            except Exception:
                time.sleep(2 * (attempt + 1))
        else:
            raise RuntimeError(f"PubMed efetch failed for batch {i}")
        for a in root.iter("PubmedArticle"):
            year = a.findtext(".//PubDate/Year") or (a.findtext(".//PubDate/MedlineDate") or "")[:4]
            text = " ".join("".join(x.itertext()) for x in a.findall(".//ArticleTitle") + a.findall(".//AbstractText"))
            title = "".join("".join(x.itertext()) for x in a.findall(".//ArticleTitle"))
            out[a.findtext(".//PMID")] = {"year": int(year) if year.isdigit() else None, "title": title,
                                          "text": text}
        time.sleep(0.4)
    return out


TITLE_MATCH = 0.85  # title similarity at which a PubMed record is the traced paper


def same_title(a: str, b: str) -> float:
    """How alike two titles are, 0 to 1: the larger of their character similarity, their word overlap, and 1 when one
    contains the other (PubMed often appends a consortium or subtitle)."""
    norm = lambda t: " ".join(re.sub(r"[^a-z0-9 ]", " ", (t or "").lower()).split())
    x, y = norm(a), norm(b)
    if not x or not y:
        return 0.0
    if x in y or y in x:
        return 1.0
    wx, wy = set(x.split()), set(y.split())
    return max(difflib.SequenceMatcher(None, x, y).ratio(), len(wx & wy) / len(wx | wy))


def esearch(term: str) -> list[str]:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmax": 20, "retmode": "json"})
    for attempt in range(5):
        try:
            time.sleep(0.4)
            return json.loads(urllib.request.urlopen(url, timeout=60).read())["esearchresult"]["idlist"]
        except Exception:
            time.sleep(2 * (attempt + 1))
    return []


def search_title(title: str) -> list[str]:
    """PMIDs PubMed finds for a traced title: the title as a phrase, then its eight and then four longest words."""
    words = sorted({w for w in re.findall(r"[A-Za-z0-9]+", title) if len(w) > 3}, key=len, reverse=True)
    terms = [f'"{re.sub(r"[^A-Za-z0-9 ]", " ", title).strip()}"[ti]'] + [
        " AND ".join(f"{w}[ti]" for w in words[:n]) for n in (8, 4) if words]
    found = []
    for term in terms:
        found += [p for p in esearch(term) if p not in found]
        if found:
            break
    return found


PARAPHRASE_MATCH = 0.6  # a looser title match, accepted when the record also names the gene


def resolve(dec: dict[str, tuple], names: dict[str, set[str]]) -> dict[str, tuple[str | None, str, dict | None]]:
    """Each traced decision's paper in PubMed: (pmid, pmid_check, record). pmid_check is traced when PubMed's record for
    the traced PMID has the traced title (TITLE_MATCH), or a paraphrase of it (PARAPHRASE_MATCH) and names the gene;
    corrected when a title search finds the paper under another PMID; and unresolved when neither does."""
    cited = sorted({o["pmid"] for _, o in dec.values() if o["pmid"]})
    pm = pubmed(cited)
    out, retry = {}, {}
    for k, (_, o) in dec.items():
        rec = pm.get(o["pmid"]) if o["pmid"] else None
        symbol = k.split("|")[1]
        sim = same_title(o["title"], rec["title"]) if rec else 0
        if rec and (sim >= TITLE_MATCH or (sim >= PARAPHRASE_MATCH and any(
                n in rec["text"].upper() for n in names.get(symbol, {symbol.upper()})))):
            out[k] = (o["pmid"], "traced", rec)
        else:
            retry[k] = o
    found = {k: search_title(o["title"]) for k, o in retry.items()}
    cand = pubmed(sorted({p for ps in found.values() for p in ps}))
    rep = llm.latest_decisions(REPAIR_TASK.name, REPAIR_TASK.prompt_version)
    rep = {k: o for k, o in zip(rep.key, rep.parsed_output) if o["pmid"]}
    rec_rep = pubmed(sorted({o["pmid"] for k, o in rep.items() if k in retry}))
    for k, o in retry.items():
        best = max(((same_title(o["title"], cand[p]["title"]), p) for p in found[k] if p in cand), default=(0, None))
        r = rep.get(k)
        if best[0] >= TITLE_MATCH:
            out[k] = (best[1], "corrected", cand[best[1]])
        elif r and r["pmid"] in rec_rep and same_title(r["title"], rec_rep[r["pmid"]]["title"]) >= TITLE_MATCH:
            out[k] = (r["pmid"], "corrected", rec_rep[r["pmid"]])  # the repair's record, checked by its own title
        else:
            out[k] = (None, "unresolved", None)
    return out


HGNC_SQL = "SELECT symbol, name, prev_symbols, alias_symbols FROM preclin.hgnc_gene"


def gene_names() -> dict[str, set[str]]:
    """Each HGNC symbol's names in upper case: the symbol, its previous symbols and aliases, and its full name, so a
    paper that names the gene as it was called then still counts."""
    h = frame.query(HGNC_SQL)
    return {s: {x.upper() for x in [s, n, *(p or []), *(a or [])] if isinstance(x, str) and len(x) > 2}
            for s, n, p, a in zip(h.symbol, h.name, h.prev_symbols, h.alias_symbols)}


def verify(_args) -> None:
    """preclin.gene_discovery from the latest decisions (traced): each traced pair with its paper resolved in PubMed
    (resolve), and each broader pair with the answer of the subtype it inherits from."""
    p = pairs()
    dec = traced()
    names = gene_names()
    found = resolve(dec, names)
    standard = institution_names()
    rows = []
    for r in p.itertuples():
        src = key(r.inherited_from, r.symbol) if isinstance(r.inherited_from, str) else key(r.mondo_id, r.symbol)
        if src not in dec:
            continue
        i, o = dec[src]
        pmid, check, rec = found[src]
        named = (any(n in rec["text"].upper() for n in names.get(r.symbol, {r.symbol.upper()}))
                 if rec else None)
        year = rec["year"] if rec and rec["year"] else o["year"]
        rows.append((r.mondo_id, r.symbol, r.inherited_from if isinstance(r.inherited_from, str) else None,
                     pmid, o["pmid"] or None, check, named, year, rec["title"] if rec else o["title"],
                     o["senior_author"], o["institution"],
                     standard.get(institution_key(o["institution"], o["country"])), o["country"],
                     o["institution_type"], o["confidence"], int(i), METHOD))
    with llm.connect() as conn, conn.cursor() as cur:
        cur.execute("DELETE FROM preclin.gene_discovery")
        execute_values(cur, """INSERT INTO preclin.gene_discovery (mondo_id, symbol, inherited_from, pmid, traced_pmid,
                                 pmid_check, gene_named, year, title, senior_author, institution, institution_name,
                                 country, institution_type, confidence, llm_decision_id, method_id) VALUES %s""",
                       rows)
        conn.commit()
    print(f"pairs={len(p)} stored={len(rows)} pmid_check={dict(Counter(r[5] for r in rows))} "
          f"gene_named={dict(Counter(r[6] for r in rows))}")


def recheck(_args) -> None:
    """Search again for an earlier report of each pair the trace answered at medium or low confidence (RECHECK_TASK)."""
    p = pairs()
    own = p[p.inherited_from.isna()].set_index(p[p.inherited_from.isna()].apply(
        lambda r: key(r.mondo_id, r.symbol), axis=1))
    d = llm.latest_decisions(TASK.name, TASK.prompt_version)
    items = {k: {"mondo_id": own.mondo_id[k], "symbol": own.symbol[k], "disease": own.label[k],
                 **({"definition": own.definition[k]} if isinstance(own.definition[k], str) else {}), "earlier": o}
             for k, o in zip(d.key, d.parsed_output) if k in own.index and o["confidence"] != "high"}
    with llm.connect() as conn, conn.cursor() as cur:
        llm.record_method(cur, "gene_discovery_recheck@v1", "First report of each inherited disease's gene, searched "
                          "again where the trace was not sure", RECHECK_SYSTEM, [METHOD, "web search"],
                          {"task": RECHECK_TASK.name, "model": RECHECK_TASK.model, "effort": RECHECK_TASK.effort,
                           "tools": RECHECK_TOOLS})
        conn.commit()
    decided = llm.decisions(llm.run(RECHECK_TASK, items))
    print(f"rechecked={len(items)} decided={len(decided)} "
          f"confidence={dict(Counter(o['confidence'] for _, _, o in decided))}")


def repair(_args) -> None:
    """Ask again for the PubMed record of each traced pair verify left unresolved (REPAIR_TASK)."""
    g = frame.query("""SELECT d.mondo_id, d.symbol, d.year, d.title, d.traced_pmid, t.label
                       FROM preclin.gene_discovery d JOIN preclin.ontology_term t
                         ON t.ontology = 'MONDO' AND t.term_id = d.mondo_id
                       WHERE d.inherited_from IS NULL AND d.pmid_check = 'unresolved'""")
    items = {key(r.mondo_id, r.symbol): {"symbol": r.symbol, "disease": r.label, "title": r.title, "year": int(r.year),
                                         "pmid": r.traced_pmid if isinstance(r.traced_pmid, str) else ""}
             for r in g.itertuples()}
    decided = llm.decisions(llm.run(REPAIR_TASK, items))
    print(f"unresolved={len(items)} decided={len(decided)}")


def institution_key(institution: str, country: str) -> str:
    return f"{country}|{institution}"


def institutions(_args) -> None:
    """The standard name of every traced institution (INSTITUTION_TASK), then the names of each country merged where
    they are one institution (MERGE_TASK); verify writes them to institution_name."""
    pairs_ = {(o["institution"], o["country"]) for _, o in traced().values()}
    items = {institution_key(i, c): {"institution": i, "country": c} for i, c in pairs_}
    std = {k: o["name"] for k, _, o in llm.decisions(llm.run(INSTITUTION_TASK, items))}
    by_country = {}
    for k, name in std.items():
        by_country.setdefault(k.split("|", 1)[0], set()).add(name)
    merge_items = {c: {"country": c, "names": sorted(ns)} for c, ns in by_country.items() if len(ns) > 1}
    merged = llm.decisions(llm.run(MERGE_TASK, merge_items))
    print(f"institutions={len(items)} names={len(set(std.values()))} "
          f"merges={sum(len(o['merges']) for _, _, o in merged)}")


def institution_names() -> dict[str, str]:
    """(country|institution as traced) -> its standard name after merging, from the latest decisions."""
    std = llm.latest_decisions(INSTITUTION_TASK.name, INSTITUTION_TASK.prompt_version)
    std = {k: o["name"] for k, o in zip(std.key, std.parsed_output)}
    m = llm.latest_decisions(MERGE_TASK.name, MERGE_TASK.prompt_version)
    into = {(c, x["name"]): x["into"] for c, o in zip(m.key, m.parsed_output) for x in o["merges"]}
    return {k: into.get((k.split("|", 1)[0], n), n) for k, n in std.items()}


def summary(_args) -> None:
    g = frame.query("SELECT * FROM preclin.gene_discovery WHERE inherited_from IS NULL")
    print(f"discoveries={len(g)} genes={g.symbol.nunique()}")
    print(g.institution_type.value_counts().to_string())
    print(g.pmid_check.value_counts().to_string())
    print(g.gene_named.value_counts(dropna=False).to_string())
    print(g.confidence.value_counts().to_string())
    print(g.country.value_counts().head(12).to_string())
    print((g.year // 10 * 10).value_counts().sort_index().to_string())
    print(g.institution_name.value_counts().head(25).to_string())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    sub.add_parser("trace").set_defaults(fn=trace)
    sub.add_parser("verify").set_defaults(fn=verify)
    sub.add_parser("recheck").set_defaults(fn=recheck)
    sub.add_parser("repair").set_defaults(fn=repair)
    sub.add_parser("institutions").set_defaults(fn=institutions)
    sub.add_parser("summary").set_defaults(fn=summary)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
