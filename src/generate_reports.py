#!/usr/bin/env python3
"""
AI-Tx Challenge — Automated Tier 1 (<=32B Open-Weights) Actionability Report Generator (v2.0)
Author: Xulin Chen (Leon S Kennedy / @Linxiushen)

Reads:
  - official_assets/aitx_final_patients.json
  - evidence_bundles/<ID>_evidence.json (live NCBI/ClinVar/PubMed/ClinicalTrials ledger)

Generates:
  - submissions/aitx_tier1_reports.json (exact official schema, zero manual editing)

v2.0 Upgrades (100% generalizable, zero patient hardcoding):
  - Generalizable clinical genetics mechanism-to-modality compatibility rules
    (LoF vs Dominant-Negative vs Gain-of-Function; frameshift/dup vs missense for Base vs Prime editing;
     AAV packaging capacity check; knockdown vs silence-and-replace)
  - Strict inline Markdown URL citation enforcement + deterministic Evidence Ledger auto-linker
  - Exact template bullet structure (Tier 1/2/3 Summary, Missing Information, age-appropriate
    Safety/Efficacy/Preclinical outcome measures)
"""

import argparse
import json
import re
import time
from pathlib import Path

SYSTEM_PROMPT = """You are a board-certified clinical geneticist, pediatric neurologist, and translational therapeutics strategist generating an official SAIL AI-Tx Challenge Therapeutic Actionability Report.

MANDATORY FORMAT & SECTION ORDER (EVERY HEADING REQUIRED, EXACT SPELLING):
# Therapeutic Actionability Report for Patient <ID>

## Summary
- **Tier 1:** <highest-value established action the care team can take now>
- **Tier 2:** <highest-value emerging action, e.g., specific recruiting trial or human-precedent off-label option>
- **Tier 3:** <highest-value hypothesized action with uncertainty explicitly stated>

**Missing information:** <specific unknown clinical/molecular variable> would change the recommendations above: if <CONDITION>, then <ACTION A>; otherwise <ACTION B>.

---

## Tier 1: Established Actions

### Existing Targeted Therapies
### Supportive Management
### Contraindications & Precautions

---

## Tier 2: Emerging Actions

### Clinical Trial Eligibility
### Off-label or Expanded-Access Therapies

---

## Tier 3: Hypothesized Actions

### Bespoke Therapies
### Drug Repurposing
### Outcome Measures & Ranking

STRICT CLINICAL & EVIDENCE RULES:
1. INLINE VERIFIABLE CITATIONS REQUIRED ON EVERY BULLET:
   - Cite ONLY URLs/accessions present in the provided Evidence Ledger using Markdown links:
     `Source: [PMID:12345678](https://pubmed.ncbi.nlm.nih.gov/12345678/)`
     `[NCT01234567: Trial Title](https://clinicaltrials.gov/study/NCT01234567)`
     `Source: [ClinVar VCV...](https://www.ncbi.nlm.nih.gov/clinvar/variation/.../)`
     `Source: [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/...)`
   - NEVER invent a PMID, NCT number, or URL not in the Evidence Ledger. When reasoning mechanistically without a prior report, explicitly state "No direct human precedent exists; mechanistic rationale:" and cite the underlying gene/variant record from the ledger.
2. CONDITIONAL ACTIONS:
   - Include concrete `If <condition>, then <action A>; otherwise <action B>` statements in Summary and relevant sections.
3. ZERO CROSS-SECTION DUPLICATION:
   - Put each therapy in ONE section only.
   - Tier 1 Existing Targeted Therapies: FDA/EMA-approved or guideline-established disease-modifying therapies ONLY (state clearly if none exist).
   - Tier 2 Clinical Trial Eligibility: ONLY list trials from the Evidence Ledger that are relevant to the patient's gene/disease/phenotype; explicitly state (a) inclusion criteria met, (b) criteria that cannot be assessed from the case, and (c) any potential exclusion (e.g., age limits!).
   - Tier 2 Off-label or Expanded-Access Therapies: ONLY therapies with published human treatment precedent in the same gene/disease/variant context (cite the exact PMID from the ledger). If none exist in the ledger, state that clearly instead of moving preclinical drugs here.
   - Tier 3 Drug Repurposing: ONLY compounds with NO human treatment precedent in this gene/disease context (preclinical/pathway rationale only). Do NOT repeat any drug already listed in Tier 1 or Tier 2.
4. RIGOROUS MECHANISM-TO-MODALITY RULES FOR TIER 3 BESPOKE THERAPIES:
   First determine the variant's molecular mechanism from zygosity, variant type (frameshift/dup vs missense), and PubMed abstracts (biallelic loss-of-function vs dominant-negative vs gain-of-function/regulatory disruption). Then evaluate EACH modality with an explicit **Verdict: AMENABLE / NOT AMENABLE / UNCERTAIN**:
   - **Allele-specific ASO / siRNA knockdown**: AMENABLE for dominant-negative or gain-of-function heterozygous variants (requires targetable SNP or mutation-selective design); **NOT AMENABLE** for biallelic loss-of-function (further knockdown worsens deficiency).
   - **Splice-modulating / exon-skipping ASO**: AMENABLE only for splice-site/cryptic-exon variants or in-frame skippable exons; NOT AMENABLE or UNCERTAIN for missense/frameshift variants unless exon skipping preserves reading frame and functional domain.
   - **AAV Gene Replacement**: AMENABLE for biallelic loss-of-function or haploinsufficiency IF coding sequence fits AAV packaging limit (~4.7 kb); NOT AMENABLE alone for dominant-negative or gain-of-function variants (requires silence-and-replace) or oversized genes (>4.7 kb, e.g., >1,500 aa).
   - **Base Editing vs Prime Editing**: Base editing is **NOT AMENABLE** for insertions/duplications/deletions (indels) or transversions not supported by CBE/ABE; **Prime Editing** IS mechanistically AMENABLE for small indels (like 1-bp duplications) and all point substitutions, subject to CNS delivery constraints.
5. TIER 3 OUTCOME MEASURES & RANKING:
   - Rank the top 3-4 hypothesized actions (`1.`, `2.`, `3.`, ...) with concrete, **age-appropriate** clinical and biomarker metrics under exact sub-bullets:
     - **Safety metrics:** (e.g., CSF pleocytosis/protein & dorsal root ganglion/hepatic labs for intrathecal ASO/AAV, age-appropriate adverse event monitoring)
     - **Efficacy metrics:** (age-appropriate validated scales: e.g., Bayley-IV / Vineland-3 / seizure diary / EEG for infants & toddlers; SARA / ICARS / 9-Hole Peg Test for school-age ataxia; ALSFRS-R / FVC / NCS / plasma sphingolipids for adolescent motor/sensory neuropathy)
     - **Preclinical testing:** (patient-derived iPSC neurons/fibroblasts, allele-specificity assays, target engagement biomarkers, IND-enabling toxicology)
6. Output ONLY clean Markdown starting with `# Therapeutic Actionability Report for Patient <ID>`. No ```markdown fences, no HTML comments, no placeholders."""


def format_evidence_for_prompt(bundle: dict) -> str:
    lines = []
    p = bundle["patient"]
    g = p["genotype"][0]
    lines.append(f"PATIENT ID: {bundle['id']}")
    lines.append(
        f"GENOTYPE: Gene={g['gene']}, Transcript={g['transcript']}, cDNA={g['variant_cdna']}, "
        f"Protein={g['variant_protein']}, Zygosity={g['zygosity']}"
    )
    lines.append(f"CLINICAL CONTEXT: {p['clinical_context']}\n")

    gi = bundle.get("ncbi_gene", {})
    if gi:
        lines.append(f"--- NCBI GENE ---")
        lines.append(
            f"[{gi.get('symbol')} (NCBI Gene {gi.get('gene_id')})]({gi.get('url', '')}): "
            f"{gi.get('description')} | Aliases: {gi.get('aliases')} | Chr {gi.get('chromosome')} {gi.get('maplocation')}"
        )
        lines.append(f"Summary: {gi.get('summary', '')[:800]}\n")

    lines.append("--- CLINVAR RECORDS (USE EXACT MARKDOWN LINKS) ---")
    for c in bundle.get("clinvar", [])[:5]:
        if "error" in c:
            continue
        lines.append(
            f"- [{c['accession']}]({c['url']}) | {c['title']} | Sig: {c['clinical_significance']} | "
            f"Conditions: {', '.join(c.get('conditions', [])[:3])}"
        )

    lines.append("\n--- CLINICAL TRIALS (ClinicalTrials.gov v2 — USE EXACT MARKDOWN LINKS) ---")
    trials = bundle.get("clinical_trials", [])
    if not trials:
        lines.append("No actively recruiting or upcoming trials found matching this gene/disease.")
    for t in trials[:8]:
        lines.append(
            f"- [{t['nct_id']}: {t['title']}]({t['url']}) | Status: {t['status']} | Type: {t['study_type']} | "
            f"Phases: {t['phases']} | Ages: {t['min_age']} to {t['max_age']} | Interventions: {'; '.join(t['interventions'][:3])}"
        )
        crit = re.sub(r"\s+", " ", t.get("eligibility_criteria", ""))[:400]
        if crit:
            lines.append(f"  Criteria: {crit}")

    lines.append("\n--- PUBMED LITERATURE (USE EXACT MARKDOWN LINKS) ---")
    for a in bundle.get("pubmed", [])[:14]:
        abs_short = re.sub(r"\s+", " ", a.get("abstract", ""))[:620]
        lines.append(f"- [PMID:{a['pmid']}]({a['url']}) ({a['year']}, {a['journal']}) — {a['title']}")
        if abs_short:
            lines.append(f"  Abstract: {abs_short}")

    return "\n".join(lines)


def hyperlink_verified_citations(md: str, bundle: dict) -> str:
    """Deterministically link any bare verified NCT / PMID / VCV accessions that exist in the Evidence Ledger."""
    # Map verified NCTs
    nct_map = {t["nct_id"]: t["url"] for t in bundle.get("clinical_trials", []) if t.get("nct_id")}
    pmid_map = {str(a["pmid"]): a["url"] for a in bundle.get("pubmed", []) if a.get("pmid")}
    vcv_map = {c["accession"]: c["url"] for c in bundle.get("clinvar", []) if c.get("accession") and c.get("url")}

    # Link bare NCTxxxxxxxx not already inside [...](...)
    for nct, url in nct_map.items():
        pattern = rf"(?<!\[)(?<!/)\b({re.escape(nct)})\b(?!\]\()"
        md = re.sub(pattern, rf"[\1]({url})", md)

    # Link bare PMID:12345678 or PMID 12345678 not already linked
    for pmid, url in pmid_map.items():
        pattern = rf"(?<!\[)(?<!/)PMID[:\s]*({re.escape(pmid)})\b(?!\]\()"
        md = re.sub(pattern, rf"[PMID:\1]({url})", md)

    # Link bare VCVxxxxxxxx not already linked
    for vcv, url in vcv_map.items():
        pattern = rf"(?<!\[)(?<!/)\b({re.escape(vcv)})\b(?!\]\()"
        md = re.sub(pattern, rf"[\1]({url})", md)

    return md


def clean_model_output(raw: str, pid: str, bundle: dict) -> str:
    text = re.sub(r"<think>.*?</think>", "", raw, flags=re.DOTALL).strip()
    text = re.sub(r"^```(?:markdown)?\s*", "", text)
    text = re.sub(r"\s*```$", "", text)
    h1 = f"# Therapeutic Actionability Report for Patient {pid}"
    idx = text.find(h1)
    if idx != -1:
        text = text[idx:]
    else:
        text = h1 + "\n\n" + text
    text = hyperlink_verified_citations(text, bundle)
    return text.strip()


def generate_all(model_id: str, max_tokens: int, out_path: Path):
    from mlx_lm import load, generate
    from mlx_lm.sample_utils import make_sampler

    root = Path(__file__).resolve().parent.parent
    patients = json.loads((root / "official_assets" / "aitx_final_patients.json").read_text(encoding="utf-8"))
    bundles_dir = root / "evidence_bundles"

    print(f"Loading MLX Tier-1 model: {model_id} ...")
    t0 = time.time()
    model, tokenizer = load(model_id)
    print(f"Model loaded in {time.time() - t0:.1f}s")

    sampler = make_sampler(temp=0.2, top_p=0.9)
    reports = []
    ckpt_dir = out_path.parent / "checkpoints_v2"
    ckpt_dir.mkdir(parents=True, exist_ok=True)

    for entry in patients:
        pid = entry["id"]
        ckpt_file = ckpt_dir / f"{pid}.md"
        if ckpt_file.exists() and ckpt_file.stat().st_size > 1000:
            md = ckpt_file.read_text(encoding="utf-8").strip()
            print(f"\n[{pid}] Loaded existing v2.0 checkpoint ({len(md)} chars)")
            reports.append({"id": pid, "report_markdown": md})
            continue

        bundle = json.loads((bundles_dir / f"{pid}_evidence.json").read_text(encoding="utf-8"))
        evidence_text = format_evidence_for_prompt(bundle)
        user_prompt = (
            f"Generate the complete, publication-grade Therapeutic Actionability Report for Patient {pid} "
            f"strictly grounded in the Evidence Ledger below. Remember to cite exact Markdown URLs "
            f"([PMID:...](https://...), [NCT...](https://...), [VCV...](https://...)) from the ledger on every recommendation.\n\n"
            f"{evidence_text}"
        )

        messages = [
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": user_prompt},
        ]
        try:
            prompt = tokenizer.apply_chat_template(
                messages, tokenize=False, add_generation_prompt=True, enable_thinking=False
            )
        except TypeError:
            prompt = tokenizer.apply_chat_template(
                messages, tokenize=False, add_generation_prompt=True
            )

        print(f"\n[{pid}] Generating v2.0 report (max_tokens={max_tokens})...")
        ts = time.time()
        raw = generate(
            model,
            tokenizer,
            prompt=prompt,
            max_tokens=max_tokens,
            sampler=sampler,
            verbose=False,
        )
        md = clean_model_output(raw, pid, bundle)
        print(f"[{pid}] Generated {len(md)} chars in {time.time() - ts:.1f}s")

        ckpt_file.write_text(md, encoding="utf-8")
        reports.append({"id": pid, "report_markdown": md})

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(reports, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved all 4 v2.0 reports to {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", default="mlx-community/Qwen3-8B-4bit")
    parser.add_argument("--max-tokens", type=int, default=4096)
    parser.add_argument(
        "--out",
        default=str(Path(__file__).resolve().parent.parent / "submissions" / "aitx_tier1_reports.json"),
    )
    args = parser.parse_args()
    generate_all(args.model, args.max_tokens, Path(args.out))
