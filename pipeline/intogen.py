"""IntOGen's cancer driver genes -> preclin.cancer_driver.

    python -m pipeline.intogen load

Downloads IntOGen's driver compendium (CC0) once into .cache/intogen, named by its
release; later loads read the newest cached copy. One row per driver gene: its role
(ROLES; the role IntOGen gives it in most of its cohorts, ambiguous on a tie, since
a few cohorts call BRAF loss of function), the cancer types it drives and the largest
share of a cohort's tumours mutated in it.
"""
from __future__ import annotations

import argparse
import glob
import io
import os
import zipfile

import pandas as pd
import requests
from psycopg2.extras import execute_values

from pipeline import llm

RELEASE = "2024-06-18"
URL = "https://www.intogen.org/download?file=IntOGen-Drivers-20240920.zip"
CACHE = os.path.join(llm.REPO, ".cache", "intogen")
ROLES = {"Act": "activating", "LoF": "loss_of_function", "ambiguous": "ambiguous"}


def fetch() -> str:
    os.makedirs(CACHE, exist_ok=True)
    r = requests.get(URL, timeout=600)
    r.raise_for_status()
    path = os.path.join(CACHE, f"Compendium_Cancer_Genes_{RELEASE}.tsv")
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        name = next(n for n in z.namelist() if n.endswith("Compendium_Cancer_Genes.tsv"))
        open(path, "wb").write(z.read(name))
    return path


def majority(roles: pd.Series) -> str:
    n = roles.value_counts()
    return "ambiguous" if len(n) > 1 and n.iat[0] == n.iat[1] else n.index[0]


def load(_args) -> None:
    cached = sorted(glob.glob(os.path.join(CACHE, "Compendium_Cancer_Genes_*.tsv")))
    path = cached[-1] if cached else fetch()
    release = os.path.basename(path)[len("Compendium_Cancer_Genes_"):-len(".tsv")]
    d = pd.read_csv(path, sep="\t")
    d = d[d.IS_DRIVER]
    g = d.groupby("SYMBOL").agg(role=("ROLE", majority), cancer_types=("CANCER_TYPE", "nunique"),
                                max_sample_share=("%_SAMPLES_COHORT", "max"))
    rows = [(s, ROLES[r.role], int(r.cancer_types), float(r.max_sample_share)) for s, r in g.iterrows()]
    with llm.connect() as conn, conn.cursor() as cur:
        rid = llm.register_release(cur, "intogen_drivers", release, URL, llm.sha256_file(path),
                                   {"n_genes": len(rows)})
        cur.execute("DELETE FROM preclin.cancer_driver")
        execute_values(cur, """INSERT INTO preclin.cancer_driver (symbol, role, cancer_types, max_sample_share,
                                 source_release_id) VALUES %s""", [(*r, rid) for r in rows])
        conn.commit()
    print(f"IntOGen {release}: drivers={len(rows)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("load").set_defaults(fn=load)
    args = parser.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
