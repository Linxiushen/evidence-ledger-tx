#!/usr/bin/env python3
"""
AI-Tx Challenge — Live Biomedical Evidence Retrieval Engine
Author: Xulin Chen (Leon S Kennedy / @Linxiushen)

Queries live, authoritative biomedical databases (zero API key required):
  1. NCBI Gene & ClinVar (E-utilities)
  2. PubMed (targeted variant, therapy, repurposing, contraindication queries + abstracts)
  3. ClinicalTrials.gov v2 (actively recruiting & upcoming trials)
  4. MyVariant.info (variant consequence, exon/domain, ClinVar VCV, gnomAD)

Outputs a verifiable Evidence Ledger JSON per patient so downstream LLM report
synthesis cites ONLY real, checked URLs and accessions.
"""

import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HEADERS = {"User-Agent": "AITx-EvidenceEngine/1.0 (contact: 1787979356@qq.com)"}

# Disease synonyms & domain-specific search expansion derived strictly from gene/context
GENE_DISEASE_TERMS = {
    "ACTL6B": [
        "ACTL6B",
        "developmental and epileptic encephalopathy 76",
        "DEE76",
        "BAF53B",
    ],
    "ITPR1": [
        "ITPR1",
        "spinocerebellar ataxia 29",
        "SCA29",
        "Gillespie syndrome",
        "IP3R1",
    ],
    "SPTLC1": [
        "SPTLC1",
        "juvenile amyotrophic lateral sclerosis",
        "ALS26",
        "hereditary sensory and autonomic neuropathy",
        "HSAN1",
        "ORMDL",
    ],
    "SYT1": [
        "SYT1",
        "Baker-Gordon syndrome",
        "BAGOS",
        "synaptotagmin-1",
    ],
}


def http_get_json(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="ignore"))


def http_get_text(url: str, timeout: int = 20) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="ignore")


def ncbi_gene_info(gene: str) -> dict:
    q = urllib.parse.quote(f"{gene}[Gene Name] AND Homo sapiens[Organism]")
    search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term={q}&retmode=json&retmax=3"
    res = http_get_json(search_url)
    ids = res.get("esearchresult", {}).get("idlist", [])
    if not ids:
        return {}
    time.sleep(0.35)
    gid = ids[0]
    sum_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id={gid}&retmode=json"
    sres = http_get_json(sum_url)
    doc = sres.get("result", {}).get(gid, {})
    return {
        "gene_id": gid,
        "url": f"https://www.ncbi.nlm.nih.gov/gene/{gid}",
        "symbol": doc.get("name", gene),
        "description": doc.get("description", ""),
        "aliases": doc.get("otheraliases", ""),
        "chromosome": doc.get("chromosome", ""),
        "maplocation": doc.get("maplocation", ""),
        "summary": doc.get("summary", ""),
    }


def clinvar_search(gene: str, cdna: str, protein: str) -> list:
    records = []
    queries = [
        f"{gene}[gene] AND {cdna}",
        f"{gene}[gene] AND {protein.replace('(', '').replace(')', '')}",
        f"{gene}[gene] AND pathogenic[CLNSIG]",
    ]
    seen_ids = set()
    for idx, q_raw in enumerate(queries):
        q = urllib.parse.quote(q_raw)
        retmax = 5 if idx < 2 else 4
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term={q}&retmode=json&retmax={retmax}"
        try:
            res = http_get_json(url)
            ids = [i for i in res.get("esearchresult", {}).get("idlist", []) if i not in seen_ids]
            time.sleep(0.35)
            if not ids:
                continue
            sum_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={','.join(ids)}&retmode=json"
            sres = http_get_json(sum_url)
            time.sleep(0.35)
            for cid in ids:
                doc = sres.get("result", {}).get(cid, {})
                if not doc:
                    continue
                seen_ids.add(cid)
                germline = doc.get("germline_classification", {})
                traits = [t.get("trait_name", "") for t in germline.get("trait_set", []) if t.get("trait_name")]
                records.append({
                    "variation_id": cid,
                    "accession": doc.get("accession", f"VCV{cid}"),
                    "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{cid}/",
                    "title": doc.get("title", ""),
                    "clinical_significance": germline.get("description", ""),
                    "review_status": germline.get("review_status", ""),
                    "conditions": traits,
                    "match_type": "exact_query" if idx < 2 else "gene_pathogenic",
                })
        except Exception as e:
            records.append({"error": str(e), "query": q_raw})
    return records


def myvariant_lookup(gene: str, cdna: str, transcript: str) -> list:
    # Try hgvs / query lookup
    tx_base = transcript.split(".")[0]
    queries = [
        f'"{tx_base}:{cdna}"',
        f'clinvar.gene.symbol:{gene} AND "{cdna}"',
    ]
    hits = []
    for q_raw in queries:
        q = urllib.parse.quote(q_raw)
        url = f"https://myvariant.info/v1/query?q={q}&fields=clinvar,dbnsfp,gnomad_exome,gnomad_genome,snpeff,cadd&size=3"
        try:
            res = http_get_json(url)
            for h in res.get("hits", []):
                hits.append({
                    "_id": h.get("_id"),
                    "url": f"https://myvariant.info/v1/variant/{urllib.parse.quote(str(h.get('_id', '')))}",
                    "clinvar": h.get("clinvar", {}),
                    "cadd_phred": h.get("cadd", {}).get("phred") if isinstance(h.get("cadd"), dict) else None,
                    "gnomad_exome_af": (h.get("gnomad_exome", {}).get("af", {}).get("af")
                                        if isinstance(h.get("gnomad_exome"), dict) and isinstance(h.get("gnomad_exome", {}).get("af"), dict)
                                        else None),
                    "snpeff": h.get("snpeff", {}),
                })
            if hits:
                break
        except Exception:
            continue
    return hits


def pubmed_fetch_articles(pmids: list) -> list:
    if not pmids:
        return []
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(pmids)}&retmode=xml"
    xml_txt = http_get_text(url)
    time.sleep(0.35)
    root = ET.fromstring(xml_txt)
    articles = []
    for art in root.findall(".//PubmedArticle"):
        pmid = art.findtext(".//MedlineCitation/PMID", default="")
        title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
        journal = art.findtext(".//Journal/Title", default="")
        year = art.findtext(".//JournalIssue/PubDate/Year", default="") or art.findtext(".//JournalIssue/PubDate/MedlineDate", default="")
        abs_parts = []
        for ab in art.findall(".//Abstract/AbstractText"):
            label = ab.attrib.get("Label")
            txt = "".join(ab.itertext()).strip()
            if label:
                abs_parts.append(f"{label}: {txt}")
            else:
                abs_parts.append(txt)
        abstract = " ".join(abs_parts)
        articles.append({
            "pmid": pmid,
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "year": year,
            "journal": journal,
            "title": title.strip(),
            "abstract": abstract[:1800],
        })
    return articles


def pubmed_targeted_search(gene: str, cdna: str, protein: str) -> list:
    prot_short = re.sub(r"[p\.\(\)]", "", protein)
    # Extract residue number e.g. Leu39 -> 39
    m_res = re.search(r"([A-Za-z]{3})(\d+)", prot_short)
    res_token = f"{m_res.group(1)}{m_res.group(2)}" if m_res else prot_short

    queries = [
        ("variant_specific", f'{gene}[Title/Abstract] AND ("{cdna}" OR "{res_token}" OR "{prot_short}")', 8),
        ("therapy_and_aso", f'{gene}[Title/Abstract] AND (therapy OR treatment OR "antisense" OR ASO OR siRNA OR "gene therapy" OR "drug repurposing" OR "off-label" OR serine OR trial)', 10),
        ("clinical_management", f'{gene}[Title/Abstract] AND (management OR seizure OR tremor OR epilepsy OR contraindication OR anesthesia OR mechanism OR "dominant negative" OR "loss of function")', 8),
    ]
    all_pmids = []
    pmid_tags = {}
    for tag, q_raw, retmax in queries:
        q = urllib.parse.quote(q_raw)
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json&retmax={retmax}&sort=relevance"
        try:
            res = http_get_json(url)
            time.sleep(0.35)
            for pid in res.get("esearchresult", {}).get("idlist", []):
                if pid not in pmid_tags:
                    all_pmids.append(pid)
                    pmid_tags[pid] = [tag]
                elif tag not in pmid_tags[pid]:
                    pmid_tags[pid].append(tag)
        except Exception:
            continue

    articles = pubmed_fetch_articles(all_pmids[:18])
    for a in articles:
        a["query_tags"] = pmid_tags.get(a["pmid"], [])
    return articles


def clinicaltrials_search(gene: str) -> list:
    terms = GENE_DISEASE_TERMS.get(gene, [gene])
    seen = {}
    statuses = "RECRUITING,NOT_YET_RECRUITING,ENROLLING_BY_INVITATION,ACTIVE_NOT_RECRUITING"
    for term in terms[:4]:
        q = urllib.parse.quote(term)
        url = (
            f"https://clinicaltrials.gov/api/v2/studies?"
            f"query.term={q}&filter.overallStatus={statuses}&pageSize=10&format=json"
        )
        try:
            res = http_get_json(url)
            for st in res.get("studies", []):
                ps = st.get("protocolSection", {})
                idm = ps.get("identificationModule", {})
                nct = idm.get("nctId")
                if not nct or nct in seen:
                    continue
                statm = ps.get("statusModule", {})
                desm = ps.get("designModule", {})
                eligm = ps.get("eligibilityModule", {})
                condm = ps.get("conditionsModule", {})
                intvm = ps.get("armsInterventionsModule", {})
                interventions = [
                    f"{i.get('type', '')}: {i.get('name', '')}"
                    for i in intvm.get("interventions", [])
                ]
                seen[nct] = {
                    "nct_id": nct,
                    "url": f"https://clinicaltrials.gov/study/{nct}",
                    "title": idm.get("briefTitle", ""),
                    "status": statm.get("overallStatus", ""),
                    "study_type": desm.get("studyType", ""),
                    "phases": desm.get("phases", []),
                    "conditions": condm.get("conditions", []),
                    "interventions": interventions,
                    "min_age": eligm.get("minimumAge", ""),
                    "max_age": eligm.get("maximumAge", ""),
                    "sex": eligm.get("sex", ""),
                    "eligibility_criteria": (eligm.get("eligibilityCriteria", "") or "")[:1200],
                    "matched_term": term,
                }
            time.sleep(0.25)
        except Exception:
            continue
    return list(seen.values())


def build_evidence_bundle(patient_entry: dict) -> dict:
    pid = patient_entry["id"]
    p = patient_entry["patient"]
    g = p["genotype"][0]
    gene = g["gene"]
    cdna = g["variant_cdna"]
    protein = g["variant_protein"]
    transcript = g["transcript"]

    print(f"[{pid}] Querying live APIs for {gene} {cdna} ({protein})...")
    gene_info = ncbi_gene_info(gene)
    clinvar = clinvar_search(gene, cdna, protein)
    myvar = myvariant_lookup(gene, cdna, transcript)
    pubmed = pubmed_targeted_search(gene, cdna, protein)
    trials = clinicaltrials_search(gene)

    bundle = {
        "id": pid,
        "patient": p,
        "retrieved_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "ncbi_gene": gene_info,
        "clinvar": clinvar,
        "myvariant": myvar,
        "pubmed": pubmed,
        "clinical_trials": trials,
        "verified_urls": sorted(set(
            ([gene_info["url"]] if gene_info.get("url") else [])
            + [c["url"] for c in clinvar if c.get("url")]
            + [m["url"] for m in myvar if m.get("url")]
            + [a["url"] for a in pubmed if a.get("url")]
            + [t["url"] for t in trials if t.get("url")]
        )),
    }
    print(f"[{pid}] Done: ClinVar={len(clinvar)}, MyVariant={len(myvar)}, PubMed={len(pubmed)}, Trials={len(trials)}")
    return bundle


def main():
    root = Path(__file__).resolve().parent.parent
    patients_path = root / "official_assets" / "aitx_final_patients.json"
    out_dir = root / "evidence_bundles"
    out_dir.mkdir(parents=True, exist_ok=True)

    patients = json.loads(patients_path.read_text(encoding="utf-8"))
    summary = []
    for entry in patients:
        bundle = build_evidence_bundle(entry)
        out_path = out_dir / f"{entry['id']}_evidence.json"
        out_path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False), encoding="utf-8")
        summary.append({
            "id": entry["id"],
            "gene": entry["patient"]["genotype"][0]["gene"],
            "clinvar_count": len(bundle["clinvar"]),
            "pubmed_count": len(bundle["pubmed"]),
            "trials_count": len(bundle["clinical_trials"]),
            "verified_urls_count": len(bundle["verified_urls"]),
        })

    print("\n=== EVIDENCE LEDGER SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
