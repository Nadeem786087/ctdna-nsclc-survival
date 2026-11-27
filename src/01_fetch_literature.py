import os
import time
import pandas as pd
from Bio import Entrez

# Always identify yourself to NCBI Entrez API
Entrez.email = "muhmmad.nadeem.bioinfo@gmail.com"

SEARCH_QUERIES = {
    "nsclc_ctdna_ml_survival": (
        '("non-small cell lung cancer" OR "NSCLC") AND ("ctDNA" OR "circulating tumor DNA") '
        'AND ("survival" OR "prognosis") AND ("machine learning" OR "deep learning" OR "nomogram") '
        'AND ("2023"[Date - Publication] : "2026"[Date - Publication])'
    ),
    "ctdna_chip_confounding": (
        '("circulating tumor DNA" OR "ctDNA") AND ("clonal hematopoiesis" OR "CHIP") '
        'AND ("prognostic" OR "survival") AND ("2022"[Date - Publication] : "2026"[Date - Publication])'
    ),
    "ctdna_vaf_burden": (
        '("circulating tumor DNA" OR "ctDNA") AND ("variant allele frequency" OR "VAF" OR "tumor fraction") '
        'AND ("overall survival") AND ("2023"[Date - Publication] : "2026"[Date - Publication])'
    )
}

def fetch_pubmed_articles(query: str, category: str, max_results: int = 35) -> list[dict]:
    handle = Entrez.esearch(db="pubmed", term=query, retmax=max_results, sort="relevance")
    record = Entrez.read(handle)
    handle.close()
    id_list = record.get("IdList", [])

    if not id_list:
        return []

    time.sleep(0.5)
    fetch_handle = Entrez.efetch(db="pubmed", id=",".join(id_list), retmode="xml")
    articles = Entrez.read(fetch_handle)["PubmedArticle"]
    fetch_handle.close()

    parsed_rows = []
    for art in articles:
        medline = art["MedlineCitation"]
        article_data = medline["Article"]
        pmid = str(medline["PMID"])
        title = str(article_data.get("ArticleTitle", ""))
        journal = str(article_data.get("Journal", {}).get("Title", ""))

        pub_date = article_data.get("Journal", {}).get("JournalIssue", {}).get("PubDate", {})
        year = str(pub_date.get("Year", pub_date.get("MedlineDate", "Unknown")))

        abstract_parts = article_data.get("Abstract", {}).get("AbstractText", [])
        abstract = " ".join([str(part) for part in abstract_parts])

        parsed_rows.append({
            "Category": category,
            "PMID": pmid,
            "Year": year,
            "Journal": journal,
            "Title": title,
            "Abstract": abstract,
            "Cohort_Size_Notes": "",
            "Model_Type": "",
            "Reported_C_Index_AUC": "",
            "CHIP_Filtered": "",
            "Key_Limitation": ""
        })
    return parsed_rows

if __name__ == "__main__":
    os.makedirs("literature", exist_ok=True)
    all_records = []

    for cat, q in SEARCH_QUERIES.items():
        print(f"[*] Querying PubMed for: {cat}...")
        try:
            rows = fetch_pubmed_articles(q, cat, max_results=35)
            all_records.extend(rows)
            print(f"    -> Retrieved {len(rows)} articles.")
        except Exception as e:
            print(f"    [!] Error fetching {cat}: {e}")
        time.sleep(1.0)

    df = pd.DataFrame(all_records).drop_duplicates(subset=["PMID"])
    output_path = "literature/pubmed_ctdna_review_matrix.csv"
    df.to_csv(output_path, index=False, encoding="utf-8-sig")
    print(f"\n[SUCCESS] Saved {len(df)} unique peer-reviewed articles to {output_path}")
