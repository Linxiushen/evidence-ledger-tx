# SAIL AI-Tx Challenge — 报名与提交草稿（Tier 1: Small ≤ 32B Open Weights）

- **官方报名页**: https://aitxchallenge.org/participate/#registration
- **官方提交页**: https://aitxchallenge.org/models/
- **截止时间**: **2027-01-05 23:59 AoE**
- **奖励**: **\$12,500 奖金池 + SAIL 2027（波多黎各）大会演讲 + *NEJM AI* 论文共同作者/投稿机会**

---

## 一、Registration Form 草稿（`https://aitxchallenge.org/participate/#registration`）

| 字段 | 填写内容 |
|---|---|
| **Name\*** | `Xulin Chen (Leon S Kennedy)` |
| **Email\*** | `1787979356@qq.com` |
| **Institution (and Department)** | `Independent AI4S Researcher (@Linxiushen / AIDD Open Lab)` |
| **Background (optional)** | `Independent AI for Science & Drug Discovery developer focused on verifiable biomedical evidence synthesis, QSAR/ADMET modeling (OpenADMET × Phare Bio Blind Challenge participant, github.com/Linxiushen/aidd-open-lab), and open-weights clinical decision support systems. Contact: +86 17873585528 / 1787979356@qq.com.` |
| **Idea Abstract (required, 150–300 words)** | 见下方英文摘要（约 215 词，可直接粘贴） |

### Idea Abstract（直接粘贴至报名表单）
> Rare disease patients frequently endure a multi-year diagnostic odyssey only to face an equally daunting therapeutic gap once a causal genetic variant is identified. While frontier closed-weight LLMs can draft fluent clinical prose, they frequently hallucinate PubMed citations, misinterpret variant-specific molecular mechanisms (e.g., loss-of-function vs. dominant-negative vs. domain-specific gain-of-function), and overlook active clinical trials. We propose **EvidenceLedger-Tx**, an open-weights, zero-hallucination **Tier 1 (≤32B)** multi-stage therapeutic actionability system designed to run locally on commodity hardware.
>
> For every input patient JSON (`patient.genotype`, `patient.clinical_context`), our automated pipeline executes live structured retrieval across five authoritative public biomedical APIs: **NCBI Gene**, **ClinVar**, **MyVariant.info**, **PubMed E-utilities** (variant-specific, therapeutic/ASO, and clinical management queries), and **ClinicalTrials.gov API v2** (filtering actively recruiting and upcoming studies). All retrieved records are frozen into a verifiable **Evidence Ledger** containing exact canonical URLs and accessions. A locally served Tier 1 open-weight model (`Qwen3-14B` / `MedGemma-27B`, 4-bit MLX) then synthesizes the official three-tier Markdown Actionability Report strictly grounded in the ledger—distinguishing established therapies, recruiting trials, human-precedent off-label options, variant-specific bespoke modalities (ASOs, siRNA, gene replacement, editing), and preclinical repurposing hypotheses with conditional clinical actions. Finally, an automated **Citation & Schema Validator** audits heading order, placeholder removal, and URL provenance against the ledger prior to emitting the final JSON array.

---

## 二、Model Submission Form 草稿（`https://aitxchallenge.org/models/`）

| 字段 | 填写内容 |
|---|---|
| **Full name\*** | `Xulin Chen (Leon S Kennedy)` |
| **Email\*** | `1787979356@qq.com` |
| **Affiliation\*** | `Independent AI4S Researcher (AIDD Open Lab · github.com/Linxiushen)` |
| **Submission tier\*** | `Tier 1: Small (≤ 32B, open weights)` |
| **System description\*** | `EvidenceLedger-Tx (Tier 1, ≤32B open weights): A fully automated, reproducible local pipeline combining live biomedical retrieval (NCBI Gene, ClinVar, MyVariant.info, PubMed E-utilities, and ClinicalTrials.gov v2) into a verifiable Evidence Ledger, followed by zero-manual-editing structured synthesis via open-weight Qwen3-14B (4-bit MLX; also benchmarked with MedGemma-27B) and automated citation/schema verification. Author: Xulin Chen (@Linxiushen), +86 17873585528, 1787979356@qq.com.` |
| **Reports file (.json)\*** | `/Users/leonskennedy/AI coding open/反重力AI/ai-tx-challenge/submissions/aitx_tier1_reports.json` |
| **Checkboxes** | 勾选两项确认（自动生成无人工编辑 + 允许学术发表引用） |
