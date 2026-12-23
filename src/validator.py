#!/usr/bin/env python3
"""
AI-Tx Challenge — Submission JSON & Citation Validator
Checks:
  1. Valid JSON array containing exactly AITX-40001..AITX-40004
  2. Exact required Markdown headings in exact required order
  3. Zero leftover template placeholders or HTML comments
  4. All PubMed / ClinicalTrials / ClinVar URLs cross-checked against live Evidence Bundles
  5. File size < 5 MB
"""

import json
import re
import sys
from pathlib import Path

EXPECTED_IDS = ["AITX-40001", "AITX-40002", "AITX-40003", "AITX-40004"]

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


def validate_submission(sub_path: Path, bundles_dir: Path) -> bool:
    ok = True
    size_bytes = sub_path.stat().st_size
    if size_bytes > 5 * 1024 * 1024:
        print(f"[FAIL] File too large: {size_bytes} bytes (>5 MB)")
        ok = False

    data = json.loads(sub_path.read_text(encoding="utf-8"))
    if not isinstance(data, list):
        print("[FAIL] Root JSON must be a list")
        return False

    ids = [item.get("id") for item in data]
    if ids != EXPECTED_IDS:
        print(f"[FAIL] IDs mismatch: got {ids}, expected {EXPECTED_IDS}")
        ok = False

    for item in data:
        pid = item.get("id", "UNKNOWN")
        md = item.get("report_markdown", "")
        if not md.startswith(f"# Therapeutic Actionability Report for Patient {pid}"):
            print(f"[FAIL] {pid}: Missing required H1 title")
            ok = False

        # Check heading order
        last_pos = -1
        for h in REQUIRED_HEADINGS:
            pos = md.find(h)
            if pos == -1:
                print(f"[FAIL] {pid}: Missing required heading '{h}'")
                ok = False
            elif pos < last_pos:
                print(f"[FAIL] {pid}: Heading out of order '{h}'")
                ok = False
            else:
                last_pos = pos

        # Check no leftover placeholders
        if "<!--" in md or "AITX-XXXXX" in md or "NCT00000000" in md or "URL_OR_ACCESSION" in md:
            print(f"[FAIL] {pid}: Contains leftover template placeholder/comment")
            ok = False

        # Cross-check URLs against evidence bundle
        bundle_path = bundles_dir / f"{pid}_evidence.json"
        if bundle_path.exists():
            bundle = json.loads(bundle_path.read_text(encoding="utf-8"))
            verified = set(bundle.get("verified_urls", []))
            cited_urls = re.findall(r"https?://[^\s\)\]>\"']+", md)
            # Normalize trailing punctuation
            cited_urls = [u.rstrip(".,;:") for u in cited_urls]
            pubmed_nct = [u for u in cited_urls if any(d in u for d in ["pubmed.ncbi.nlm.nih.gov", "clinicaltrials.gov/study", "ncbi.nlm.nih.gov/clinvar", "uniprot.org/uniprotkb", "ncbi.nlm.nih.gov/gene"])]
            unverified = [u for u in pubmed_nct if u not in verified and (u + "/") not in verified and u.rstrip("/") not in verified]
            print(f"[INFO] {pid}: length={len(md)} chars, total_urls={len(cited_urls)}, checked_biomed_urls={len(pubmed_nct)}, unverified={len(unverified)}")
            if unverified:
                print(f"[WARN] {pid}: Unverified biomed URLs not in bundle: {unverified[:5]}")
        else:
            print(f"[INFO] {pid}: length={len(md)} chars (no evidence bundle found for URL audit)")

    print("[PASS] Submission structure valid!" if ok else "[FAIL] Validation failed.")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 validator.py <submission.json>")
        sys.exit(1)
    root = Path(__file__).resolve().parent.parent
    bdir = root / "evidence_bundles_v3" if (root / "evidence_bundles_v3").exists() else (root / "evidence_bundles")
    success = validate_submission(Path(sys.argv[1]), bdir)
    sys.exit(0 if success else 1)
