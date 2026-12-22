# EvidenceLedger-Tx — SAIL AI-Tx Challenge (Tier 1: ≤ 32B Open Weights)

**Verifiable, Zero-Hallucination Rare-Disease Therapeutic Actionability Report Generator**

- **Author**: Xulin Chen (陈旭林 / `Leon S Kennedy` · `@Linxiushen`)
- **Public Contact**: `+86 17873585528` (`17873585528`) | `1787979356@qq.com`
- **Challenge**: [SAIL AI-Tx Challenge](https://aitxchallenge.org/) — *Actionability Report Generation* (Tier 1: Small, ≤ 32B Open Weights)
- **Companion AIDD Work**: [AIDD Open Lab (`github.com/Linxiushen/aidd-open-lab`)](https://github.com/Linxiushen/aidd-open-lab)

## System Architecture
`EvidenceLedger-Tx` bridges the rare-disease "diagnosed-to-treated" gap without closed-weight APIs or hallucinated citations:

1. **Live Biomedical Evidence Retrieval (`src/evidence_engine.py`)**:
   - Queries five live, authoritative public biomedical APIs per patient (`patient.genotype`, `patient.clinical_context`):
     - **NCBI Gene** (gene function, aliases, chromosomal locus)
     - **ClinVar** (exact variant & gene-level pathogenic classifications)
     - **MyVariant.info** (CADD, gnomAD AF, SnpEff/ClinVar annotations)
     - **PubMed E-utilities** (targeted variant-specific, therapeutic/ASO/repurposing, and clinical management/contraindication abstracts)
     - **ClinicalTrials.gov API v2** (actively recruiting, not-yet-recruiting, and enrolling trials with eligibility criteria)
   - Freezes all retrieved records into a verifiable per-patient **Evidence Ledger** (`evidence_bundles/<ID>_evidence.json`) with canonical URLs.

2. **Local Tier 1 Open-Weight Synthesis (`src/generate_reports.py`)**:
   - Runs locally on Apple Silicon (M5 24GB unified memory) via `mlx-lm` using Tier 1 (≤ 32B) open-weight models (`mlx-community/Qwen3-8B-4bit`, `Qwen3-14B-4bit`, `medgemma-27b-text-it-4bit`).
   - Strictly adheres to the official three-tier Markdown Report Template (`Summary`, `Tier 1: Established Actions`, `Tier 2: Emerging Actions`, `Tier 3: Hypothesized Actions`), enforcing conditional clinical actions, zero cross-section duplication, and variant-mechanism-aware bespoke modality assessment (ASOs, siRNA, gene replacement, gene editing).
   - Fully automated: zero manual editing of generated reports.

3. **Citation & Schema Compliance Validator (`src/validator.py`)**:
   - Verifies JSON array schema (`AITX-40001`..`AITX-40004`), exact heading hierarchy and ordering, absence of template placeholders, file size (< 5 MB), and cross-checks cited PubMed / ClinicalTrials.gov / ClinVar URLs against the Evidence Ledger.

## Reproducibility
```bash
cd ai-tx-challenge
uv venv .venv && uv pip install --python .venv/bin/python mlx-lm huggingface_hub
.venv/bin/python src/evidence_engine.py
.venv/bin/python src/generate_reports.py --model mlx-community/Qwen3-8B-4bit --max-tokens 3600
.venv/bin/python src/validator.py submissions/aitx_tier1_reports.json
```
