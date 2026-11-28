# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = [
#     "bionty==2.4.2",
#     "lamin-utils==0.16.4",
#     "lamindb-core==2.7.0",
#     "lamindb-setup==1.25.2",
#     "pandas==2.3.3",
#     "pyarrow==24.0.0",
# ]
# ///
"""Resolve cell-type labels to Cell Ontology (CL) and UBERON terms with bionty.

Usage: uv run --script scripts/python/run_bionty_ontology.py <labels.csv> <out.csv>

<labels.csv> has columns `source` (atlas or reference name), `label` and
`curated_id` (the ontoProc-curated term of
data/dictionaries/pijuan_sala_celltype_map.csv, may be empty).

`bionty.base` gives the public ontologies without a LaminDB instance, as in
GastroDeconv2FateMap/Python/01_02_add_standardised_cell_ontologies.py; the
latest releases bundled with bionty 2.4.2 are used and their versions are
written to the output.

Per label, the query variants are the label, the label with abbreviations
expanded (NMP, PGC, ExE, YS, EMP, MEP, FHF, SHF, Def.), the singular form and
"<variant> cell". The first hit wins, each step over all variants:
  1. `standardize()` on CL names and synonyms (case-insensitive) -> exact_cl;
  2. `standardize()` on UBERON names and synonyms -> exact_uberon;
  3. `search()` in CL (substring, best hit) -> search_cl;
  4. `search()` in UBERON -> search_uberon;
  otherwise none.
Output columns: source, label, curated_id, bionty_id, bionty_name,
match_type, query, curated_in_bionty (curated id present in the bionty
release), curated_name_bionty, curated_parents_bionty, cl_version,
uberon_version.
"""

import re
import sys

import pandas as pd
from bionty.base import CellType, Tissue

ABBREV = {
    r"\bNMPs?\b": "neuromesodermal progenitor",
    r"\bPGC\b": "primordial germ cell",
    r"\bExE\b": "extraembryonic",
    r"\bYS\b": "yolk sac",
    r"\bEMP\b": "erythro-myeloid progenitor",
    r"\bMEP\b": "megakaryocyte-erythroid progenitor cell",
    r"\bFHF\b": "first heart field",
    r"\bSHF\b": "second heart field",
    r"\bDef\.": "definitive",
}


def variants(label: str) -> list[str]:
    """Query variants of one label, most literal first, without duplicates."""
    base = re.sub(
        r"\s+\d+$", "", label.strip()
    )  # "Erythroid1" stays, "Blood progenitors 1" -> "Blood progenitors"
    expanded = base
    for pat, rep in ABBREV.items():
        expanded = re.sub(pat, rep, expanded)
    out = []
    for v in (label, base, expanded):
        for w in (v, re.sub(r"s$", "", v)):
            for x in (w, f"{w} cell"):
                x = " ".join(x.split())
                if x and x.casefold() not in [o.casefold() for o in out]:
                    out.append(x)
    return out


def exact(ont, query: str):
    mapper = ont.standardize([query], return_mapper=True, mute=True)
    if not mapper:
        return None
    name = next(iter(mapper.values()))
    df = ont.to_dataframe().reset_index()
    hit = df.loc[df["name"] == name]
    return None if hit.empty else hit.iloc[0]


def search(ont, query: str):
    hits = ont.search(query, limit=1)
    return None if hits.empty else hits.reset_index().iloc[0]


def main(in_csv: str, out_csv: str) -> None:
    labels = pd.read_csv(in_csv, keep_default_na=False)
    cl = CellType(source="cl")
    ub = Tissue(source="uberon")

    def by_id(ont):
        df = ont.to_dataframe()
        return df.set_index("ontology_id") if "ontology_id" in df.columns else df

    cl_df = by_id(cl)
    ub_df = by_id(ub)
    rows = []
    for rec in labels.itertuples(index=False):
        found = (None, "none", "")
        steps = (
            ("exact_cl", cl, exact),
            ("exact_uberon", ub, exact),
            ("search_cl", cl, search),
            ("search_uberon", ub, search),
        )
        for kind, ont, fun in steps:
            for q in variants(rec.label):
                hit = fun(ont, q)
                if hit is not None:
                    found = (hit, kind, q)
                    break
            if found[0] is not None:
                break
        hit, kind, q = found
        cur = rec.curated_id
        ref = cl_df if cur.startswith("CL:") else ub_df
        in_b = bool(cur) and cur in ref.index
        rows.append(
            {
                "source": rec.source,
                "label": rec.label,
                "curated_id": cur,
                "bionty_id": "" if hit is None else hit["ontology_id"],
                "bionty_name": "" if hit is None else hit["name"],
                "match_type": kind,
                "query": q,
                "curated_in_bionty": in_b,
                "curated_name_bionty": ref.loc[cur, "name"] if in_b else "",
                "curated_parents_bionty": ";".join(ref.loc[cur, "parents"])
                if in_b
                else "",
                "cl_version": cl.version,
                "uberon_version": ub.version,
            }
        )
    pd.DataFrame(rows).to_csv(out_csv, index=False)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
