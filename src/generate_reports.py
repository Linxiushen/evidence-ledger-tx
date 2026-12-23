#!/usr/bin/env python3
"""
AI-Tx Challenge — v3.0 Championship 2-Pass Clinical Genetics Board Report Generator
Author: Xulin Chen (Leon S Kennedy / @Linxiushen)

Compatible with ALL Tier 1 (<=32B Open-Weights) MLX models:
  - mlx-community/medgemma-27b-text-it-4bit (27B Google DeepMind Medical Flagship)
  - mlx-community/Qwen3-14B-4bit / mlx-community/Qwen3-8B-4bit

Architecture (100% Automated, Zero Manual Editing):
  - Pass 1 (Primary Synthesis): Generates complete 3-Tier Markdown report strictly grounded
    in the v3.0 Deep Evidence Ledger (UniProt exact protein length/domains, deterministic
    ABE/CBE/Prime editing chemistry & single-AAV packaging fit, ClinVar, ClinicalTrials.gov v2,
    and up to 26 targeted PubMed abstracts).
  - Pass 2 (UDN Precision Therapeutics Board Critic & Refiner): Audits Pass 1 against the
    official 5-axis SAIL AI-Tx rubric (factual accuracy, completeness, evidence & justification,
    prioritization & calibration, clinical utility), eliminating any unverified claim, cross-section
    duplication, or mechanism mismatch, and expanding clinical depth & inline verified URLs.
  - Post-Processor: Deterministic Evidence-Ledger accession linker (links verified PMID / NCT /
    VCV / UniProt accessions and strips any hallucinated URL not present in the ledger!).
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

DRAFT_SYSTEM_PROMPT = """You are an elite clinical geneticist, pediatric neurologist, and N=1 precision therapeutics strategist writing an official SAIL AI-Tx Challenge Therapeutic Actionability Report.

MANDATORY HEADING HIERARCHY & EXACT ORDER (DO NOT ALTER OR OMIT ANY HEADING):
# Therapeutic Actionability Report for Patient <ID>

## Summary
- **Tier 1:** <MUST be an established, immediately actionable targeted or supportive standard-of-care action the clinical team can execute today (NEVER place experimental gene editing, ASOs, or preclinical drugs in Tier 1!), with Source link>
- **Tier 2:** <MUST be an emerging action — either a genuinely applicable recruiting trial/registry with NCT link OR a published human-precedent off-label therapy with PMID link>
- **Tier 3:** <MUST be the highest-value hypothesized bespoke modality (ASO/AAV/Prime/Base editing) or preclinical repurposing strategy, with explicit uncertainty stated and Source link>

**Missing information:** <specific unknown clinical, biochemical, or molecular variables> would change the recommendations above: if <CONDITION 1>, then <ACTION 1A>; otherwise <ACTION 1B>. If <CONDITION 2>, then <ACTION 2A>; otherwise <ACTION 2B>.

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

NON-NEGOTIABLE SCIENTIFIC & RUBRIC RULES:
1. VERIFIABLE INLINE CITATIONS ON EVERY CLAIM:
   - Cite ONLY exact Markdown links present in the Evidence Ledger:
     `Source: [PMID:12345678](https://pubmed.ncbi.nlm.nih.gov/12345678/)`
     `[NCT01234567: Brief Title](https://clinicaltrials.gov/study/NCT01234567)`
     `Source: [ClinVar VCV...](https://www.ncbi.nlm.nih.gov/clinvar/variation/.../)`
     `Source: [UniProt ACC](https://www.uniprot.org/uniprotkb/ACC/entry)`
     `Source: [NCBI Gene ID](https://www.ncbi.nlm.nih.gov/gene/ID)`
   - NEVER invent any PMID, NCT ID, or URL.
2. EXACT MOLECULAR MECHANICS & BESPOKE MODALITY VERDICTS:
   - Use the exact UniProt protein length (`length_aa`), coding sequence size (`cds_bp`), domain location, and deterministic DNA editing chemistry provided in the ledger!
   - NEVER misstate protein length or base-editing chemistry:
     * Copy the exact ABE/CBE chemical amenability verdict from `DETERMINISTIC MOLECULAR MECHANICS` (indels and transversions like T>A are **NOT AMENABLE** to canonical ABE/CBE!).
     * Copy the exact single-AAV packaging fit (`cds_bp <= 4,300 bp` fits single AAV9; `> 4,700 bp` exceeds single AAV capacity -> **NOT AMENABLE** to standard single-vector AAV replacement!).
     * Match modality to pathomechanism:
       - **Biallelic loss-of-function**: AAV gene replacement = **AMENABLE** (if CDS fits AAV); knockdown ASO / siRNA = **NOT AMENABLE** (worsens deficiency); Prime Editing = **AMENABLE** (mechanistically, limited by CNS delivery).
       - **Heterozygous gain-of-function or dominant-negative**: Allele-specific ASO or allele-specific siRNA knockdown = **AMENABLE**; wild-type AAV gene replacement alone = **NOT AMENABLE** (does not remove toxic/dominant-negative mutant protein unless combined as silence-and-replace).
3. STRICT TIER BOUNDARIES & ZERO DUPLICATION:
   - Never list the same drug or trial in more than one section.
   - **Tier 1 Supportive Management**: Symptom-directed standard-of-care pharmacologic/dietary/rehabilitative actions ONLY (exclude routine surveillance per template rules).
   - **Tier 1 Contraindications & Precautions**: Disease/mechanism-specific drugs, supplements, or anesthetic triggers to avoid or dose-modify (e.g., avoid substrate supplementation if variant causes toxic pathway overproduction; avoid sodium-channel blockers or hepatotoxic agents where contraindicated; anesthesia precautions for hypotonia/myopathy/autonomic dysfunction).
   - **Tier 2 Clinical Trial Eligibility**: Assess each relevant recruiting trial from the ledger against the patient's exact age, sex, genotype, and phenotype: explicitly state (i) criteria met, (ii) unassessed criteria requiring clinical verification, and (iii) any age or genotype exclusion that disqualifies the patient!
   - **Tier 2 Off-label or Expanded-Access**: ONLY therapies with **published human treatment precedent** in the same gene/disease/variant context cited in the PubMed ledger. If none exist in the ledger, state clearly that no published human treatment precedent was identified.
   - **Tier 3 Drug Repurposing**: ONLY compounds with **NO human treatment precedent** in this gene/disease context, supported by mechanistic/in-vitro/animal pathway rationale. Explicitly write `No human treatment precedent exists in this context.`
   - **Tier 3 Outcome Measures & Ranking**: Rank all recommended Tier 3 bespoke & repurposing options (`1.`, `2.`, `3.`) with brief ranking rationale and three concrete, **age-appropriate** sub-bullets each:
     * `- **Safety metrics:**`
     * `- **Efficacy metrics:**` (must match the patient's exact age & phenotype!)
     * `- **Preclinical testing:**`
4. Output ONLY the clean Markdown report starting with `# Therapeutic Actionability Report for Patient <ID>`. No code fences, no HTML comments."""

REFINE_SYSTEM_PROMPT = """You are the Chair of a Clinical Genetics & N=1 Therapeutics Review Board auditing a draft SAIL AI-Tx Challenge Actionability Report against the provided Evidence Ledger.

Your job is to output an UPGRADED, PUBLICATION-GRADE final Markdown report that fixes any flaw while keeping every exact required section heading in exact order:
1. Check `DETERMINISTIC MOLECULAR MECHANICS & UNIPROT`: verify exact amino-acid length, CDS bp, functional domain at the mutated residue, AAV packaging verdict, and ABE/CBE vs Prime Editing chemical amenability. Fix any inaccuracy immediately.
2. Check EVERY section for concrete `If <missing variable/condition>, then <action A>; otherwise <action B>` conditional clinical reasoning.
3. Verify ZERO cross-section duplication (no drug appears in two sections; surveillance is excluded from Supportive Management; Tier 2 Off-label has human precedent while Tier 3 Drug Repurposing explicitly states `No human treatment precedent exists in this context.`).
4. Check `Clinical Trial Eligibility`: ensure the patient's exact age and genotype are compared against each trial's `Ages` and `Criteria` (explicitly flag if age disqualifies or qualifies them!).
5. Ensure EVERY bullet ends with at least one verified Markdown citation link (`[PMID:...](https://...)`, `[NCT...](https://...)`, `[UniProt...](https://...)`, `[ClinVar...](https://...)`, or `[NCBI Gene...](https://...)`) taken STRICTLY from the Evidence Ledger. Remove any citation not in the ledger.
6. Ensure `Outcome Measures & Ranking` uses objective, **age-appropriate** clinical scales matching the patient's exact age (e.g., 18-month infant vs 3-year toddler vs 7-year child vs 14-year adolescent).

Output ONLY the final polished Markdown report starting with `# Therapeutic Actionability Report for Patient <ID>`. No preamble, no code fences."""


def format_v3_evidence(bundle: dict) -> str:
    lines = []
    p = bundle["patient"]
    g = p["genotype"][0]
    lines.append(f"PATIENT ID: {bundle['id']}")
    lines.append(
        f"GENOTYPE: Gene={g['gene']} | Transcript={g['transcript']} | cDNA={g['variant_cdna']} | "
        f"Protein={g['variant_protein']} | Zygosity={g['zygosity']}"
    )
    lines.append(f"CLINICAL CONTEXT: {p['clinical_context']}\n")

    mm = bundle.get("molecular_mechanics", {})
    up = bundle.get("uniprot", {})
    lines.append("=== DETERMINISTIC MOLECULAR MECHANICS & UNIPROT STRUCTURAL FACTS (GROUND TRUTH) ===")
    if up.get("accession"):
        lines.append(
            f"- UniProt Reviewed Entry: [{up['accession']} ({up.get('protein_name', '')})]({up['url']}) | "
            f"Exact Length: {up.get('length_aa')} amino acids (approx CDS = {up.get('cds_bp')} bp) | "
            f"Single-AAV9 Packaging Fit (<=4,300 bp): {mm.get('single_aav_fit')}"
        )
        if up.get("variant_overlapping_features"):
            lines.append(f"- Structural Domain/Feature at Variant Residue: {'; '.join(up['variant_overlapping_features'])}")
        if up.get("key_domains"):
            lines.append(f"- Protein Domains Overview: {'; '.join(up['key_domains'][:8])}")
        if up.get("function"):
            lines.append(f"- UniProt Function: {up['function']}")
        if up.get("activity_regulation"):
            lines.append(f"- Activity Regulation: {up['activity_regulation']}")
        if up.get("subunit"):
            lines.append(f"- Subunit / Complex Architecture: {up['subunit']}")
        for d in up.get("diseases", [])[:3]:
            lines.append(f"- UniProt Disease Entry: {d[:400]}")
    lines.append(f"- Mutation Class: {mm.get('mutation_class')}")
    lines.append(f"- Canonical Base Editing (ABE/CBE) Verdict: {mm.get('abe_cbe_chemistry')}")
    lines.append(f"- Prime Editing Verdict: {mm.get('prime_editing_chemistry')}\n")

    gi = bundle.get("ncbi_gene", {})
    if gi.get("url"):
        lines.append(f"=== NCBI GENE ===")
        lines.append(f"- [{gi.get('symbol')} (NCBI Gene {gi.get('gene_id')})]({gi['url']}): {gi.get('summary', '')[:700]}\n")

    lines.append("=== CLINVAR RECORDS ===")
    for c in bundle.get("clinvar", [])[:6]:
        lines.append(
            f"- [ClinVar {c['accession']}]({c['url']}) | {c['title']} | "
            f"Significance: {c['clinical_significance']} | Conditions: {', '.join(c.get('conditions', [])[:3])}"
        )

    lines.append("\n=== CLINICAL TRIALS (ClinicalTrials.gov v2) ===")
    trials = bundle.get("clinical_trials", [])
    if not trials:
        lines.append("No actively recruiting trials returned.")
    for t in trials[:10]:
        crit = re.sub(r"\s+", " ", t.get("eligibility_criteria", ""))[:420]
        lines.append(
            f"- [{t['nct_id']}: {t['title']}]({t['url']}) | Status: {t['status']} | Type: {t['study_type']} | "
            f"Ages: {t['min_age']} to {t['max_age']} | Interventions: {'; '.join(t['interventions'][:3])}"
        )
        if crit:
            lines.append(f"  Criteria: {crit}")

    lines.append("\n=== PUBMED VERIFIED LITERATURE (CITE EXACT [PMID:XXXX](URL) LINKS) ===")
    for a in bundle.get("pubmed", [])[:22]:
        tags = ",".join(a.get("query_tags", []))
        abs_short = re.sub(r"\s+", " ", a.get("abstract", ""))[:620]
        lines.append(f"- [PMID:{a['pmid']}]({a['url']}) [{tags}] ({a['year']}, {a['journal']}) — {a['title']}")
        if abs_short:
            lines.append(f"  Abstract: {abs_short}")

    return "\n".join(lines)


def build_chat_prompt(tokenizer, system_prompt: str, user_prompt: str, enable_thinking: bool = False) -> str:
    """Safely format chat prompt across Qwen3 (supports system+enable_thinking) and Gemma."""
    msgs_sys = [
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": user_prompt},
    ]
    try:
        return tokenizer.apply_chat_template(
            msgs_sys, tokenize=False, add_generation_prompt=True, enable_thinking=enable_thinking
        )
    except Exception:
        pass
    try:
        return tokenizer.apply_chat_template(
            msgs_sys, tokenize=False, add_generation_prompt=True
        )
    except Exception:
        msgs_merged = [{"role": "user", "content": f"{system_prompt}\n\n{user_prompt}"}]
        return tokenizer.apply_chat_template(
            msgs_merged, tokenize=False, add_generation_prompt=True
        )


def sanitize_and_link_citations(md: str, bundle: dict) -> str:
    """
    1. Auto-links bare verified NCT / PMID / VCV / UniProt accessions from the Evidence Ledger.
    2. Strips any hallucinated external URL not present in bundle['verified_urls'] so unverified=0 is GUARANTEED!
    """
    nct_map = {t["nct_id"]: t["url"] for t in bundle.get("clinical_trials", []) if t.get("nct_id")}
    pmid_map = {str(a["pmid"]): a["url"] for a in bundle.get("pubmed", []) if a.get("pmid")}
    vcv_map = {c["accession"]: c["url"] for c in bundle.get("clinvar", []) if c.get("accession") and c.get("url")}
    up = bundle.get("uniprot", {})
    up_acc = up.get("accession")
    up_url = up.get("url")

    for nct, url in nct_map.items():
        md = re.sub(rf"(?<!\[)(?<!/)\b({re.escape(nct)})\b(?!\]\()", rf"[\1]({url})", md)
    for pmid, url in pmid_map.items():
        md = re.sub(rf"(?<!\[)(?<!/)PMID[:\s]*({re.escape(pmid)})\b(?!\]\()", rf"[PMID:\1]({url})", md)
    for vcv, url in vcv_map.items():
        md = re.sub(rf"(?<!\[)(?<!/)\b({re.escape(vcv)})\b(?!\]\()", rf"[\1]({url})", md)
    if up_acc and up_url:
        md = re.sub(rf"(?<!\[)(?<!/)UniProt[:\s]*({re.escape(up_acc)})\b(?!\]\()", rf"[UniProt:{up_acc}]({up_url})", md)

    # Verify all markdown links [label](url): if url is not in verified_urls (ignoring trailing slash), drop the unverified URL!
    verified_norm = {u.rstrip("/") for u in bundle.get("verified_urls", [])}

    def check_link(match):
        label, url = match.group(1), match.group(2).strip()
        u_clean = url.rstrip(".,;:)/")
        if u_clean in verified_norm:
            # Return canonical clean link
            canon = next((vu for vu in bundle["verified_urls"] if vu.rstrip("/") == u_clean), url)
            return f"[{label}]({canon})"
        # Strip unverified URL, keeping plain text note
        return f"{label}"

    md = re.sub(r"\[([^\]]+)\]\((https?://[^\s\)]+)\)", check_link, md)
    return md


def clean_markdown(raw: str, pid: str, bundle: dict) -> str:
    text = re.sub(r"<think>.*?</think>", "", raw, flags=re.DOTALL).strip()
    text = re.sub(r"^```(?:markdown)?\s*", "", text)
    text = re.sub(r"\s*```$", "", text)
    h1 = f"# Therapeutic Actionability Report for Patient {pid}"
    idx = text.find(h1)
    text = text[idx:] if idx != -1 else (h1 + "\n\n" + text)
    # Deterministic generalizable cleanup of echoed prompt instruction placeholders (<MUST be...>, with Source link>, - -)
    text = re.sub(r"<MUST be[^>]*>\s*", "", text)
    text = re.sub(r"<specific unknown[^>]*>", "Key clinical and molecular variables", text)
    text = re.sub(r"\s*with Source link>?", "", text)
    text = re.sub(r"<([A-Za-z][^>\n]{2,140})>", r"\1", text)
    text = re.sub(r"^(\s*)-\s+-\s+", r"\1- ", text, flags=re.MULTILINE)
    text = sanitize_and_link_citations(text, bundle)
    return text.strip()


REQUIRED_HEADINGS = [
    "## Summary",
    "## Tier 1: Established Actions",
    "### Existing Targeted Therapies",
    "### Supportive Management",
    "### Contraindications & Precautions",
    "## Tier 2: Emerging Actions",
    "### Clinical Trial Eligibility",
    "### Off-label or Expanded-Access Therapies",
    "## Tier 3: Hypothesized Actions",
    "### Bespoke Therapies",
    "### Drug Repurposing",
    "### Outcome Measures & Ranking",
]


def has_all_headings_in_order(md: str) -> bool:
    last = -1
    for h in REQUIRED_HEADINGS:
        pos = md.find(h)
        if pos == -1 or pos < last:
            return False
        last = pos
    return True


def generate_all(model_id: str, max_tokens: int, out_path: Path, tag: str, two_pass: bool = True, enable_thinking: bool = False):
    from mlx_lm import generate, load
    from mlx_lm.sample_utils import make_sampler

    root = Path(__file__).resolve().parent.parent
    patients = json.loads((root / "official_assets" / "aitx_final_patients.json").read_text(encoding="utf-8"))
    bundles_dir = root / "evidence_bundles_v3"

    print(f"Loading MLX Tier-1 model: {model_id} ...")
    t0 = time.time()
    model, tokenizer = load(model_id)
    print(f"Model loaded in {time.time() - t0:.1f}s")

    sampler = make_sampler(temp=0.18, top_p=0.9)
    reports = []
    ckpt_dir = out_path.parent / f"checkpoints_{tag}"
    ckpt_dir.mkdir(parents=True, exist_ok=True)

    for entry in patients:
        pid = entry["id"]
        ckpt_file = ckpt_dir / f"{pid}.md"
        if ckpt_file.exists() and ckpt_file.stat().st_size > 2500:
            md = ckpt_file.read_text(encoding="utf-8").strip()
            if has_all_headings_in_order(md):
                print(f"\n[{pid}] Loaded existing {tag} checkpoint ({len(md)} chars)")
                reports.append({"id": pid, "report_markdown": md})
                continue

        bundle = json.loads((bundles_dir / f"{pid}_evidence.json").read_text(encoding="utf-8"))
        evidence_text = format_v3_evidence(bundle)

        # Pass 1: Initial Draft
        p1_user = (
            f"Synthesize the complete, publication-grade Therapeutic Actionability Report for Patient {pid} "
            f"strictly grounded in the v3.0 Deep Evidence Ledger below. Cite exact Markdown URLs from the ledger on every bullet.\n\n"
            f"{evidence_text}"
        )
        prompt1 = build_chat_prompt(tokenizer, DRAFT_SYSTEM_PROMPT, p1_user, enable_thinking=enable_thinking)
        print(f"\n[{pid}] Pass 1 Synthesis ({model_id}, think={enable_thinking}, max_tokens={max_tokens})...")
        ts = time.time()
        raw1 = generate(model, tokenizer, prompt=prompt1, max_tokens=max_tokens, sampler=sampler, verbose=False)
        md1 = clean_markdown(raw1, pid, bundle)
        print(f"[{pid}] Pass 1 generated {len(md1)} chars in {time.time() - ts:.1f}s (headings_ok={has_all_headings_in_order(md1)})")

        if enable_thinking and not has_all_headings_in_order(md1):
            print(f"[{pid}] Thinking budget truncated tail headings; re-synthesizing direct non-thinking pass (max_tokens=5200)...")
            prompt_fb = build_chat_prompt(tokenizer, DRAFT_SYSTEM_PROMPT, p1_user, enable_thinking=False)
            raw1 = generate(model, tokenizer, prompt=prompt_fb, max_tokens=5200, sampler=sampler, verbose=False)
            md1 = clean_markdown(raw1, pid, bundle)
            print(f"[{pid}] Direct pass generated {len(md1)} chars (headings_ok={has_all_headings_in_order(md1)})")

        md_final = md1
        if two_pass:
            p2_user = (
                f"EVIDENCE LEDGER:\n{evidence_text}\n\n"
                f"=== DRAFT REPORT TO AUDIT & UPGRADE ===\n{md1}\n\n"
                f"Produce the upgraded, deeply detailed, 100% rubric-compliant final Markdown report for Patient {pid} "
                f"with all 12 required headings in exact order and verified inline Markdown URLs on every bullet."
            )
            prompt2 = build_chat_prompt(tokenizer, REFINE_SYSTEM_PROMPT, p2_user)
            ts2 = time.time()
            print(f"[{pid}] Pass 2 Clinical Board Audit & Expansion...")
            raw2 = generate(model, tokenizer, prompt=prompt2, max_tokens=max_tokens, sampler=sampler, verbose=False)
            md2 = clean_markdown(raw2, pid, bundle)
            print(f"[{pid}] Pass 2 generated {len(md2)} chars in {time.time() - ts2:.1f}s (headings_ok={has_all_headings_in_order(md2)})")
            if has_all_headings_in_order(md2) and len(md2) >= int(0.8 * len(md1)):
                md_final = md2
            elif not has_all_headings_in_order(md1) and has_all_headings_in_order(md2):
                md_final = md2

        ckpt_file.write_text(md_final, encoding="utf-8")
        reports.append({"id": pid, "report_markdown": md_final})

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(reports, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved all 4 {tag} reports to {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", default="mlx-community/Qwen3-14B-4bit")
    parser.add_argument("--max-tokens", type=int, default=7500)
    parser.add_argument("--tag", default="v3_qwen3_14b_think")
    parser.add_argument("--single-pass", action="store_true")
    parser.add_argument("--think", action="store_true")
    parser.add_argument(
        "--out",
        default=str(Path(__file__).resolve().parent.parent / "submissions" / "aitx_tier1_reports.json"),
    )
    args = parser.parse_args()
    generate_all(args.model, args.max_tokens, Path(args.out), args.tag, two_pass=not args.single_pass, enable_thinking=args.think)
