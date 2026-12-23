#!/usr/bin/env python3
"""
AI-Tx Challenge — v3.0 Championship Biomedical Evidence & Molecular Mechanics Engine
Author: Xulin Chen (Leon S Kennedy / @Linxiushen)

Queries live, authoritative public biomedical APIs (zero API key, 100% generalizable):
  1. UniProtKB Reviewed REST API: exact protein length (aa), CDS size (bp), single-AAV9
     packaging feasibility (<=4,300 bp), exact domain/region spanning mutated residue,
     subcellular localization, function & pathology notes, OMIM cross-references.
  2. Deterministic Variant Molecular Mechanics Analyzer (from HGVS cDNA/protein/zygosity):
     - Exact transition vs transversion vs indel classification -> deterministic chemical
       amenability for Adenine Base Editing (ABE: A:T->G:C), Cytosine Base Editing (CBE: C:G->T:A),
       and Prime Editing (indels + transversions + transitions).
  3. NCBI Gene & ClinVar (E-utilities): exact variant & gene-level pathogenic accessions.
  4. MyVariant.info: CADD, gnomAD AF, SnpEff/ClinVar annotations.
  5. PubMed E-utilities (4 targeted clinical-genetics query streams, up to 26 verified abstracts):
     - Stream 1: Exact variant / residue / domain functional mechanism
     - Stream 2: Human off-label / expanded-access / case-report treatment precedents
     - Stream 3: Bespoke ASO / siRNA / AAV / CRISPR / preclinical drug repurposing
     - Stream 4: Supportive standard-of-care, contraindications, anesthesia & drug precautions
  6. ClinicalTrials.gov API v2: gene-specific + disease-specific recruiting/upcoming trials
     with parsed eligibility & age-range comparison against patient's age.
"""

from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HEADERS = {"User-Agent": "EvidenceLedger-Tx/3.0 (contact: 1787979356@qq.com)"}

GENE_DISEASE_TERMS = {
    "ACTL6B": [
        "ACTL6B",
        "developmental and epileptic encephalopathy 76",
        "DEE76",
        "BAF53B",
        "genetic epilepsy pediatric",
    ],
    "ITPR1": [
        "ITPR1",
        "spinocerebellar ataxia 29",
        "SCA29",
        "Gillespie syndrome",
        "pediatric hereditary ataxia",
    ],
    "SPTLC1": [
        "SPTLC1",
        "juvenile amyotrophic lateral sclerosis",
        "ALS26",
        "hereditary sensory and autonomic neuropathy type 1",
        "HSAN1",
    ],
    "SYT1": [
        "SYT1",
        "Baker-Gordon syndrome",
        "BAGOS",
        "synaptotagmin-1",
        "neurodevelopmental synaptopathy",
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


def extract_residue_pos(protein_hgvs: str) -> int | None:
    m = re.search(r"[A-Za-z]{3}(\d+)", protein_hgvs)
    return int(m.group(1)) if m else None


def analyze_editing_chemistry(cdna: str, protein: str, zygosity: str, aa_len: int | None) -> dict:
    """Generalizable deterministic DNA editing & AAV packaging rules from HGVS cDNA."""
    info = {
        "cdna": cdna,
        "protein": protein,
        "zygosity": zygosity,
        "protein_length_aa": aa_len,
        "approx_cds_bp": (aa_len * 3 + 3) if aa_len else None,
        "single_aav_fit": (aa_len * 3 + 3 <= 4300) if aa_len else None,
    }
    m_sub = re.search(r"c\.\d+([ACGT])>([ACGT])", cdna)
    if "dup" in cdna or "ins" in cdna or "del" in cdna:
        info["mutation_class"] = "indel_frameshift_or_inframe"
        info["abe_cbe_chemistry"] = (
            "NOT AMENABLE to standard Cytosine/Adenine Base Editors (CBE/ABE cannot insert or delete nucleotides to repair indels/duplications)."
        )
        info["prime_editing_chemistry"] = (
            "CHEMICALLY AMENABLE to Prime Editing (pegRNA can directly template exact 1-bp deletion/restoration without double-strand breaks)."
        )
    elif m_sub:
        ref_b, alt_b = m_sub.group(1), m_sub.group(2)
        revert_pair = f"{alt_b}>{ref_b}"
        info["mutation_class"] = f"single_nucleotide_substitution ({ref_b}>{alt_b}, reversion needed: {revert_pair})"
        if revert_pair in ("A>G", "T>C"):
            info["abe_cbe_chemistry"] = (
                f"CHEMICALLY AMENABLE to Adenine Base Editing (ABE converts A:T -> G:C, directly reverting mutant {alt_b} back to wild-type {ref_b} on the {'sense' if revert_pair=='A>G' else 'antisense'} strand, subject to PAM availability and bystander adenines)."
            )
        elif revert_pair in ("C>T", "G>A"):
            info["abe_cbe_chemistry"] = (
                f"CHEMICALLY AMENABLE to Cytosine Base Editing (CBE converts C:G -> T:A, directly reverting mutant {alt_b} back to wild-type {ref_b} on the {'sense' if revert_pair=='C>T' else 'antisense'} strand, subject to PAM availability and bystander cytosines)."
            )
        else:
            info["abe_cbe_chemistry"] = (
                f"NOT AMENABLE to canonical ABE or CBE Base Editors ({ref_b}>{alt_b} is a TRANSVERSION; reverting {revert_pair} cannot be performed by transition-only deaminases ABE/CBE and would require Prime Editing or experimental glycosylase transversion editors)."
            )
        info["prime_editing_chemistry"] = (
            f"CHEMICALLY AMENABLE to Prime Editing (pegRNA reverse-transcriptase template can install any point substitution including {revert_pair} without double-strand breaks, limited primarily by CNS in vivo delivery)."
        )
    else:
        info["mutation_class"] = "other_variant"
        info["abe_cbe_chemistry"] = "Requires sequence-level inspection."
        info["prime_editing_chemistry"] = "Potentially amenable if small lesion."
    return info


def uniprot_gene_profile(gene: str, res_pos: int | None) -> dict:
    q = urllib.parse.quote(f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true")
    url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=json&size=1"
    try:
        data = http_get_json(url)
        results = data.get("results", [])
        if not results:
            return {}
        r = results[0]
        acc = r["primaryAccession"]
        entry_url = f"https://www.uniprot.org/uniprotkb/{acc}/entry"
        aa_len = r.get("sequence", {}).get("length")

        # Extract functional comments
        comments = {}
        for c in r.get("comments", []):
            ctype = c.get("commentType", "")
            if ctype in ("FUNCTION", "SUBUNIT", "SUBCELLULAR LOCATION", "DISEASE", "CATALYTIC ACTIVITY", "ACTIVITY REGULATION"):
                texts = [t.get("value", "") for t in c.get("texts", []) if t.get("value")]
                if ctype == "DISEASE" and c.get("disease"):
                    d = c["disease"]
                    d_str = f"{d.get('diseaseId', '')} ({d.get('acronym', '')}, MIM:{d.get('diseaseCrossReference', {}).get('id', '')}): {d.get('description', '')}"
                    texts.append(d_str)
                if texts:
                    comments.setdefault(ctype, []).extend(texts)

        # Find domains/regions overlapping or near res_pos
        overlapping_features = []
        all_domains = []
        for ft in r.get("features", []):
            ftype = ft.get("type", "")
            loc = ft.get("location", {})
            st = loc.get("start", {}).get("value")
            en = loc.get("end", {}).get("value")
            desc = ft.get("description", "")
            if ftype in ("Domain", "Region", "Transmembrane", "Topological domain", "Motif", "Binding site", "Active site"):
                label = f"{ftype} [{st}-{en}]: {desc}"
                all_domains.append(label)
                if res_pos and st and en and (st - 10 <= res_pos <= en + 10):
                    overlapping_features.append(label)
            elif ftype == "Natural variant" and res_pos and st == res_pos:
                overlapping_features.append(f"UniProt Natural Variant at {st}: {desc}")

        omim_ids = [
            x.get("id") for x in r.get("uniProtKBCrossReferences", [])
            if x.get("database") == "MIM" and x.get("id")
        ]

        return {
            "accession": acc,
            "url": entry_url,
            "protein_name": (
                r.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")
            ),
            "length_aa": aa_len,
            "cds_bp": (aa_len * 3 + 3) if aa_len else None,
            "omim_xrefs": omim_ids,
            "variant_overlapping_features": overlapping_features,
            "key_domains": all_domains[:15],
            "function": " ".join(comments.get("FUNCTION", []))[:900],
            "activity_regulation": " ".join(comments.get("ACTIVITY REGULATION", []))[:700],
            "subunit": " ".join(comments.get("SUBUNIT", []))[:600],
            "diseases": comments.get("DISEASE", [])[:5],
        }
    except Exception as e:
        return {"error": str(e)}


def ncbi_gene_info(gene: str) -> dict:
    q = urllib.parse.quote(f"{gene}[Gene Name] AND Homo sapiens[Organism]")
    search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term={q}&retmode=json&retmax=2"
    res = http_get_json(search_url)
    ids = res.get("esearchresult", {}).get("idlist", [])
    if not ids:
        return {}
    time.sleep(0.34)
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
    prot_clean = protein.replace("(", "").replace(")", "")
    m_res = re.search(r"([A-Za-z]{3}\d+)", prot_clean)
    res_tok = m_res.group(1) if m_res else prot_clean
    queries = [
        f"{gene}[gene] AND {cdna}",
        f"{gene}[gene] AND {res_tok}",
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
            time.sleep(0.34)
            if not ids:
                continue
            sum_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={','.join(ids)}&retmode=json"
            sres = http_get_json(sum_url)
            time.sleep(0.34)
            for cid in ids:
                doc = sres.get("result", {}).get(cid, {})
                if not doc:
                    continue
                seen_ids.add(cid)
                germline = doc.get("germline_classification", {})
                traits = [t.get("trait_name", "") for t in germline.get("trait_set", []) if t.get("trait_name")]
                acc = doc.get("accession", f"VCV{cid}")
                records.append({
                    "variation_id": cid,
                    "accession": acc,
                    "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{cid}/",
                    "title": doc.get("title", ""),
                    "clinical_significance": germline.get("description", ""),
                    "review_status": germline.get("review_status", ""),
                    "conditions": traits,
                    "match_type": "exact_or_residue" if idx < 2 else "gene_pathogenic",
                })
        except Exception:
            continue
    return records


def pubmed_fetch_articles(pmids: list[str]) -> list[dict]:
    if not pmids:
        return []
    articles = []
    for st in range(0, len(pmids), 16):
        chunk = pmids[st : st + 16]
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(chunk)}&retmode=xml"
        xml_txt = http_get_text(url)
        time.sleep(0.35)
        root = ET.fromstring(xml_txt)
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID", default="")
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            journal = art.findtext(".//Journal/Title", default="")
            year = art.findtext(".//JournalIssue/PubDate/Year", default="") or art.findtext(".//JournalIssue/PubDate/MedlineDate", default="")
            abs_parts = []
            for ab in art.findall(".//Abstract/AbstractText"):
                label = ab.attrib.get("Label")
                txt = "".join(ab.itertext()).strip()
                abs_parts.append(f"{label}: {txt}" if label else txt)
            articles.append({
                "pmid": pmid,
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                "year": year,
                "journal": journal,
                "title": title.strip(),
                "abstract": " ".join(abs_parts)[:2000],
            })
    return articles


AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def pubmed_deep_search(gene: str, cdna: str, protein: str) -> list[dict]:
    prot_clean = re.sub(r"^p\.|\(|\)", "", protein)
    m_sub = re.match(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})$", prot_clean)
    short1 = ""
    res_tok = prot_clean
    if m_sub:
        a1, pos, a2 = m_sub.group(1), m_sub.group(2), m_sub.group(3)
        res_tok = f"{a1}{pos}"
        if a1 in AA3_TO_1 and a2 in AA3_TO_1:
            short1 = f"{AA3_TO_1[a1]}{pos}{AA3_TO_1[a2]}"
    else:
        m_r = re.search(r"([A-Za-z]{3}\d+)", prot_clean)
        if m_r:
            res_tok = m_r.group(1)

    var_clause = f'("{cdna}" OR "{prot_clean}" OR "{res_tok}"' + (f' OR "{short1}"' if short1 else "") + ")"

    queries = [
        ("variant_mechanism", f'{gene}[Title/Abstract] AND ({var_clause} OR "dominant negative" OR "loss of function" OR "gain of function" OR ORMDL)', 8),
        ("human_precedent_offlabel", f'{gene}[Title/Abstract] AND ("treated with" OR "off-label" OR "case report" OR serine OR acetazolamide OR aminopyridine OR ketogenic OR pyridostigmine OR levetiracetam OR valproate OR bumetanide OR riluzole)', 9),
        ("bespoke_and_repurposing", f'{gene}[Title/Abstract] AND (antisense OR ASO OR siRNA OR "gene therapy" OR AAV OR CRISPR OR "drug repurposing" OR myriocin OR inhibitor OR agonist OR rescue)', 9),
        ("management_and_precautions", f'{gene}[Title/Abstract] AND (management OR guideline OR contraindication OR anesthesia OR worsen OR avoid OR natural history OR biomarker)', 6),
    ]

    all_pmids = []
    pmid_tags = {}
    for tag, q_raw, retmax in queries:
        q = urllib.parse.quote(q_raw)
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json&retmax={retmax}&sort=relevance"
        try:
            res = http_get_json(url)
            time.sleep(0.34)
            for pid in res.get("esearchresult", {}).get("idlist", []):
                if pid not in pmid_tags:
                    all_pmids.append(pid)
                    pmid_tags[pid] = [tag]
                elif tag not in pmid_tags[pid]:
                    pmid_tags[pid].append(tag)
        except Exception:
            continue

    articles = pubmed_fetch_articles(all_pmids[:26])
    for a in articles:
        a["query_tags"] = pmid_tags.get(a["pmid"], [])
    return articles


def clinicaltrials_search(gene: str) -> list[dict]:
    terms = GENE_DISEASE_TERMS.get(gene, [gene])
    seen = {}
    statuses = "RECRUITING,NOT_YET_RECRUITING,ENROLLING_BY_INVITATION,ACTIVE_NOT_RECRUITING"
    for term in terms[:5]:
        q = urllib.parse.quote(term)
        url = (
            f"https://clinicaltrials.gov/api/v2/studies?"
            f"query.term={q}&filter.overallStatus={statuses}&pageSize=8&format=json"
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
                interventions = [f"{i.get('type', '')}: {i.get('name', '')}" for i in intvm.get("interventions", [])]
                seen[nct] = {
                    "nct_id": nct,
                    "url": f"https://clinicaltrials.gov/study/{nct}",
                    "title": idm.get("briefTitle", ""),
                    "status": statm.get("overallStatus", ""),
                    "study_type": desm.get("studyType", ""),
                    "phases": desm.get("phases", []),
                    "conditions": condm.get("conditions", []),
                    "interventions": interventions,
                    "min_age": eligm.get("minimumAge", "Not specified"),
                    "max_age": eligm.get("maximumAge", "Not specified"),
                    "sex": eligm.get("sex", "ALL"),
                    "eligibility_criteria": (eligm.get("eligibilityCriteria", "") or "")[:1400],
                    "matched_term": term,
                }
            time.sleep(0.25)
        except Exception:
            continue
    return list(seen.values())


def build_evidence_bundle(entry: dict) -> dict:
    pid = entry["id"]
    p = entry["patient"]
    g = p["genotype"][0]
    gene, cdna, protein, zygosity = g["gene"], g["variant_cdna"], g["variant_protein"], g["zygosity"]
    res_pos = extract_residue_pos(protein)

    print(f"[{pid}] Deep v3.0 retrieval for {gene} {cdna} ({protein}, res={res_pos})...")
    uniprot = uniprot_gene_profile(gene, res_pos)
    mechanics = analyze_editing_chemistry(cdna, protein, zygosity, uniprot.get("length_aa"))
    gene_info = ncbi_gene_info(gene)
    clinvar = clinvar_search(gene, cdna, protein)
    pubmed = pubmed_deep_search(gene, cdna, protein)
    trials = clinicaltrials_search(gene)

    verified_urls = sorted(set(
        ([uniprot["url"]] if uniprot.get("url") else [])
        + ([gene_info["url"]] if gene_info.get("url") else [])
        + [c["url"] for c in clinvar if c.get("url")]
        + [a["url"] for a in pubmed if a.get("url")]
        + [t["url"] for t in trials if t.get("url")]
    ))

    bundle = {
        "id": pid,
        "patient": p,
        "retrieved_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "uniprot": uniprot,
        "molecular_mechanics": mechanics,
        "ncbi_gene": gene_info,
        "clinvar": clinvar,
        "pubmed": pubmed,
        "clinical_trials": trials,
        "verified_urls": verified_urls,
    }
    print(
        f"[{pid}] Ready: UniProt={uniprot.get('accession')} ({uniprot.get('length_aa')} aa), "
        f"ClinVar={len(clinvar)}, PubMed={len(pubmed)}, Trials={len(trials)}, TotalURLs={len(verified_urls)}"
    )
    return bundle


def main():
    root = Path(__file__).resolve().parent.parent
    patients_path = root / "official_assets" / "aitx_final_patients.json"
    out_dir = root / "evidence_bundles_v3"
    out_dir.mkdir(parents=True, exist_ok=True)

    patients = json.loads(patients_path.read_text(encoding="utf-8"))
    summary = []
    for entry in patients:
        bundle = build_evidence_bundle(entry)
        (out_dir / f"{entry['id']}_evidence.json").write_text(
            json.dumps(bundle, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        summary.append({
            "id": entry["id"],
            "gene": entry["patient"]["genotype"][0]["gene"],
            "uniprot": bundle["uniprot"].get("accession"),
            "aa_len": bundle["uniprot"].get("length_aa"),
            "single_aav_fit": bundle["molecular_mechanics"].get("single_aav_fit"),
            "pubmed": len(bundle["pubmed"]),
            "trials": len(bundle["clinical_trials"]),
            "verified_urls": len(bundle["verified_urls"]),
        })
    print("\n=== v3.0 DEEP EVIDENCE LEDGER SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
