"""Module to assign goslim_aggr labels to a list of protein IDs using the UniProt SPARQL endpoint."""

import io
import time

import pandas as pd
from SPARQLWrapper import CSV, SPARQLWrapper


def load_slim_terms(slim_tsv_path: str) -> list[str]:
    """Read slim GO terms from the goslim_aggr TSV as obo:GO_XXXXXXX."""
    slim_table = pd.read_csv(slim_tsv_path, sep="\t")
    return slim_table["?x"].str.extract(r"(GO_\d+)")[0].radd("obo:").tolist()


def assign_categories_with_go_terms(
    protein_ids: list[str], slim_terms: list[str]
) -> pd.DataFrame:
    """Assign goslim_aggr labels to a list of protein IDs using the UniProt SPARQL endpoint."""
    protein_values = " ".join(f"uniprotkb:{pid}" for pid in protein_ids)
    slim_values = " ".join(slim_terms)
    sparql_query = f"""
        PREFIX obo:       <http://purl.obolibrary.org/obo/>
        PREFIX rdfs:      <http://www.w3.org/2000/01/rdf-schema#>
        PREFIX up:        <http://purl.uniprot.org/core/>
        PREFIX uniprotkb: <http://purl.uniprot.org/uniprot/>

        SELECT DISTINCT ?accession ?go_id ?go_label
        WHERE {{
        VALUES ?protein {{ {protein_values} }}
        VALUES ?go_term {{ {slim_values} }}
        ?protein up:classifiedWith ?protein_go_term .
        ?protein_go_term rdfs:subClassOf* ?go_term .
        ?go_term rdfs:label ?go_label .
        BIND(REPLACE(STR(?go_term), "^.*/GO_", "GO:") AS ?go_id)
        BIND(STRAFTER(STR(?protein), "http://purl.uniprot.org/uniprot/") AS ?accession)
        }}
    """

    sparql = SPARQLWrapper("https://sparql.uniprot.org/sparql/")
    sparql.agent = "UniprotScript/1.0 (oytun.demirbilek@bogazici.edu.tr)"
    sparql.setReturnFormat(CSV)
    sparql.setTimeout(120)  # client-side timeout, in seconds

    sparql.setQuery(sparql_query)

    results = sparql.queryAndConvert()
    df = pd.read_csv(io.BytesIO(results))
    print(df)
    return df


slim_terms = load_slim_terms("./datasets/goslim_agr.tsv")

df_chunks = []
for chunk in pd.read_csv(
    "./datasets/deeploc_dataset_uniref50_check.csv",
    # index_col=0,
    chunksize=200,
):
    protein_ids = chunk["ACC"].tolist()
    category_chunk = assign_categories_with_go_terms(
        protein_ids=protein_ids, slim_terms=slim_terms
    )
    df_chunks.append(category_chunk)
    time.sleep(3)

categorydf = pd.concat(df_chunks, ignore_index=True)
categorydf = categorydf.sort_values(["accession", " go_id"])
categorydf.to_csv("./deeploc_goterms_goslim_agr.csv", index=False)
