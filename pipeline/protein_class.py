"""The family, cell location, binding pocket, disorder and tissue expression of every human protein-coding gene
-> preclin.protein_class.

    python -m pipeline.protein_class pockets   # fpocket over the AlphaFold human proteome -> .cache/alphafold
    python -m pipeline.protein_class load

Downloads UniProt's reviewed human entries and the Human Protein Atlas once into
.cache/uniprot and .cache/hpa, named by release, which is recorded in
preclin.evidence_source_release; later loads read the newest cached copy. Each HGNC
gene takes the first of its UniProt accessions that is a reviewed human entry. The
family and location follow from UniProt's curated keywords, EC numbers and family
names alone (FAMILY_RULES, location), so they hold whether or not anyone has made a
drug for the protein.

pockets reads the AlphaFold human proteome archive (ALPHAFOLD, downloaded by hand
into .cache/alphafold: 5 GB; its models are extracted once into MODELS), removes each model's residues of pLDDT below
CONFIDENT, so a pocket needs a confidently predicted fold, runs fpocket (on PATH)
on the rest and keeps the best druggability score of its pockets, with the share of
residues below DISORDERED; a protein split into fragments takes the best pocket of
any. A model built from structures would favour the proteins someone already tried
to drug, which AlphaFold's predicted models do not. load reads the scores when
they have been computed.
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import os
import shutil
import subprocess
import tarfile
import tempfile
from concurrent.futures import ProcessPoolExecutor
from email.utils import parsedate_to_datetime

import pandas as pd

import requests
from psycopg2.extras import execute_values

from pipeline import llm

URL = ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&format=tsv"
       "&fields=accession,gene_primary,keywordid,ec,protein_families")
CACHE = os.path.join(llm.REPO, ".cache", "uniprot")
HPA_URLS = {"proteinatlas": "https://www.proteinatlas.org/download/proteinatlas.tsv.zip",
            "consensus": "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"}
HPA_CACHE = os.path.join(llm.REPO, ".cache", "hpa")
SPECIFICITY = {"Tissue enriched": "tissue_enriched", "Group enriched": "group_enriched",
               "Tissue enhanced": "tissue_enhanced", "Low tissue specificity": "low_specificity",
               "Not detected": "not_detected"}
ALPHAFOLD = os.path.join(llm.REPO, ".cache", "alphafold", "UP000005640_9606_HUMAN_v6.tar")
ALPHAFOLD_URL = "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/UP000005640_9606_HUMAN_v6.tar"
MODELS = os.path.join(llm.REPO, ".cache", "alphafold", "pdb")
POCKETS = os.path.join(llm.REPO, ".cache", "alphafold", "pockets_v6.csv")
CONFIDENT, DISORDERED = 70, 50  # pLDDT: the fold a pocket needs; below which a residue is disordered
MIN_RESIDUES = 30  # a model with fewer confident residues has no pocket

GPCR, ION_CHANNEL, KINASE, TRANSPORT, DNA_BINDING, TRANSCRIPTION, RECEPTOR = (
    "KW-0297", "KW-0407", "KW-0418", "KW-0813", "KW-0238", "KW-0805", "KW-0675")
LIGANDS = {"KW-0372", "KW-0202", "KW-0339"}  # hormone, cytokine, growth factor
TRANSMEMBRANE, GPI_ANCHOR, CELL_MEMBRANE, SECRETED = "KW-0812", "KW-0336", "KW-1003", "KW-0964"

# The family of a protein is the first rule it meets, from the most specific to the broadest: a receptor tyrosine
# kinase is a kinase, a nuclear receptor is not counted with the other transcription factors, and a transporter
# is a membrane protein that carries something across it.
FAMILY_RULES = [
    ("gpcr", lambda kw, ec, fam: GPCR in kw),
    ("ion_channel", lambda kw, ec, fam: ION_CHANNEL in kw),
    ("nuclear_receptor", lambda kw, ec, fam: "nuclear hormone receptor family" in fam),
    ("kinase", lambda kw, ec, fam: KINASE in kw),
    ("enzyme", lambda kw, ec, fam: bool(ec)),
    ("transporter", lambda kw, ec, fam: TRANSPORT in kw and TRANSMEMBRANE in kw),
    ("transcription_factor", lambda kw, ec, fam: DNA_BINDING in kw and TRANSCRIPTION in kw),
    ("receptor", lambda kw, ec, fam: RECEPTOR in kw),
    ("ligand", lambda kw, ec, fam: bool(LIGANDS & kw)),
]


def family(kw: set[str], ec: str, fam: str) -> str:
    return next((name for name, rule in FAMILY_RULES if rule(kw, ec, fam.lower())), "other")


def location(kw: set[str]) -> str:
    """cell_surface: anchored in the plasma membrane by a transmembrane segment or GPI, so an antibody can reach it;
    secreted: released from the cell and not membrane-bound; intracellular: everything else, including proteins on
    the inner face of the plasma membrane (KRAS) and in organelle membranes. A DNA-binding protein acts in the nucleus,
    whatever minor isoform reaches the membrane (ESR1)."""
    if DNA_BINDING in kw:
        return "intracellular"
    if CELL_MEMBRANE in kw and (TRANSMEMBRANE in kw or GPI_ANCHOR in kw):
        return "cell_surface"
    if SECRETED in kw and TRANSMEMBRANE not in kw:
        return "secreted"
    return "intracellular"


def fetch() -> str:
    os.makedirs(CACHE, exist_ok=True)
    r = requests.get(URL, timeout=600)
    r.raise_for_status()
    path = os.path.join(CACHE, f"uniprot_human_{r.headers['X-UniProt-Release']}.tsv")
    if not os.path.exists(path):
        open(path, "wb").write(r.content)
    return path


def pocket(path: str) -> tuple[str, int, int, float]:
    """(UniProt accession, residues, disordered residues, best fpocket druggability score) of one AlphaFold model."""
    lines = gzip.decompress(open(path, "rb").read()).decode().splitlines()
    atoms = [ln for ln in lines if ln.startswith("ATOM")]
    plddt = {ln[22:27]: float(ln[60:66]) for ln in atoms if ln[12:16].strip() == "CA"}
    keep = [ln for ln in atoms if plddt.get(ln[22:27], 0) >= CONFIDENT]
    best = 0.0
    if sum(v >= CONFIDENT for v in plddt.values()) >= MIN_RESIDUES:
        with tempfile.TemporaryDirectory() as tmp:
            confident = os.path.join(tmp, "m.pdb")
            open(confident, "w").write("\n".join(keep + ["END"]) + "\n")
            subprocess.run(["fpocket", "-f", confident], capture_output=True, check=True)
            info = os.path.join(tmp, "m_out", "m_info.txt")
            scores = [float(ln.split(":")[1]) for ln in open(info) if ln.strip().startswith("Druggability Score")] \
                if os.path.exists(info) else []
            best = max(scores, default=0.0)
    return os.path.basename(path).split("-")[1], len(plddt), sum(v < DISORDERED for v in plddt.values()), best


def models() -> list[str]:
    """The archive's PDB models, extracted once into MODELS."""
    if not os.path.isdir(MODELS):
        os.makedirs(MODELS + ".part", exist_ok=True)
        with tarfile.open(ALPHAFOLD, "r|") as t:
            for m in t:
                if m.name.endswith(".pdb.gz"):
                    open(os.path.join(MODELS + ".part", m.name), "wb").write(t.extractfile(m).read())
        os.rename(MODELS + ".part", MODELS)
    return sorted(glob.glob(os.path.join(MODELS, "*.pdb.gz")))


def pockets(_args) -> None:
    if shutil.which("fpocket") is None:
        raise SystemExit("fpocket is not on PATH")
    with ProcessPoolExecutor() as pool:
        rows = list(pool.map(pocket, models(), chunksize=16))
    d = pd.DataFrame(rows, columns=["uniprot_id", "residues", "disordered", "pocket_score"])
    d = d.groupby("uniprot_id").agg(residues=("residues", "sum"), disordered=("disordered", "sum"),
                                    pocket_score=("pocket_score", "max")).reset_index()
    d.assign(disordered_fraction=d.disordered / d.residues).to_csv(POCKETS, index=False)
    print(f"AlphaFold models={len(rows)} proteins={len(d)} druggable={(d.pocket_score >= 0.5).sum()}")


def hpa() -> tuple[str, str, pd.DataFrame]:
    """(release, path of the atlas file, one row per Ensembl gene with max_ntpm and tissue_specificity) from the Human
    Protein Atlas, each file
    downloaded once into HPA_CACHE named by its Last-Modified date."""
    os.makedirs(HPA_CACHE, exist_ok=True)
    paths = {}
    for key, url in HPA_URLS.items():
        cached = sorted(glob.glob(os.path.join(HPA_CACHE, f"{key}_*.tsv.zip")))
        if not cached:
            r = requests.get(url, timeout=600)
            r.raise_for_status()
            day = parsedate_to_datetime(r.headers["Last-Modified"]).date().isoformat()
            cached = [os.path.join(HPA_CACHE, f"{key}_{day}.tsv.zip")]
            open(cached[0], "wb").write(r.content)
        paths[key] = cached[-1]
    atlas = pd.read_csv(paths["proteinatlas"], sep="\t", usecols=["Ensembl", "RNA tissue specificity"])
    level = pd.read_csv(paths["consensus"], sep="\t").groupby("Gene").nTPM.max()
    d = atlas.assign(tissue_specificity=atlas["RNA tissue specificity"].map(SPECIFICITY),
                     max_ntpm=atlas.Ensembl.map(level)).rename(columns={"Ensembl": "ensembl_id"})
    release = os.path.basename(paths["proteinatlas"])[len("proteinatlas_"):-len(".tsv.zip")]
    d = d.drop_duplicates("ensembl_id").set_index("ensembl_id")[["max_ntpm", "tissue_specificity"]]
    return release, paths["proteinatlas"], d


def load(_args) -> None:
    cached = sorted(glob.glob(os.path.join(CACHE, "uniprot_human_*.tsv")))
    path = cached[-1] if cached else fetch()
    release = os.path.basename(path)[len("uniprot_human_"):-len(".tsv")]
    with open(path, encoding="utf-8") as f:
        entries = {e["Entry"]: e for e in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}
    with llm.connect() as conn, conn.cursor() as cur:
        cur.execute("""SELECT symbol, ensembl_id, uniprot_ids FROM preclin.hgnc_gene
                       WHERE locus_group = 'protein-coding gene' ORDER BY symbol""")
        genes = cur.fetchall()
    rows = []
    for symbol, ensembl, accessions in genes:
        acc = next((a for a in accessions if a in entries), None)
        if acc is None:
            continue
        e = entries[acc]
        kw = set(e["Keyword ID"].split("; ")) - {""}
        rows.append((symbol, ensembl, acc, family(kw, e["EC number"], e["Protein families"]), location(kw)))
    hpa_release, hpa_path, expression = hpa()
    pocket_of = pd.read_csv(POCKETS).set_index("uniprot_id") if os.path.exists(POCKETS) else None
    with llm.connect() as conn, conn.cursor() as cur:
        rid = llm.register_release(cur, "uniprot_human_reviewed", release, URL, llm.sha256_file(path),
                                   {"n_entries": len(entries), "n_genes": len(rows)})
        hid = llm.register_release(cur, "hpa_proteinatlas", hpa_release, HPA_URLS["proteinatlas"],
                                   llm.sha256_file(hpa_path), {"n_genes": len(expression)})
        aid = None if pocket_of is None else llm.register_release(
            cur, "alphafold_human_proteome", "v6", ALPHAFOLD_URL, llm.sha256_file(POCKETS),
            {"n_proteins": len(pocket_of), "confident_plddt": CONFIDENT, "disordered_plddt": DISORDERED})
        full = []
        for symbol, ensembl, acc, fam, loc in rows:
            x = expression.loc[ensembl] if ensembl in expression.index else None
            pk = pocket_of.loc[acc] if pocket_of is not None and acc in pocket_of.index else None
            full.append((symbol, ensembl, acc, fam, loc, rid,
                         None if pk is None else float(pk.pocket_score),
                         None if pk is None else float(pk.disordered_fraction),
                         None if x is None or pd.isna(x.max_ntpm) else float(x.max_ntpm),
                         None if x is None or pd.isna(x.tissue_specificity) else x.tissue_specificity,
                         aid, hid))
        cur.execute("DELETE FROM preclin.protein_class")
        execute_values(cur, """INSERT INTO preclin.protein_class (symbol, ensembl_id, uniprot_id, family, location,
                                 source_release_id, pocket_score, disordered_fraction, max_ntpm, tissue_specificity,
                                 alphafold_release_id, hpa_release_id) VALUES %s""", full, page_size=5000)
        conn.commit()
    print(f"UniProt {release}: entries={len(entries)} genes={len(rows)} of {len(genes)} protein-coding; "
          f"HPA {hpa_release}; pockets {'none yet' if pocket_of is None else len(pocket_of)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("pockets").set_defaults(fn=pockets)
    sub.add_parser("load").set_defaults(fn=load)
    args = parser.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
