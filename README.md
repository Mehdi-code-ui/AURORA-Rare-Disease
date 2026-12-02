# AURORA

> **LLM-assisted prioritization of causal variants in rare Mendelian diseases, combining Exomiser, AI-MARRVEL and LIRICAL with literature evidence and a self-verification step**

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0001--7384--8745-green.svg)](https://orcid.org/0009-0001-7384-8745)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24663546.svg)](https://doi.org/10.5281/zenodo.24663546)

---

## Overview

AURORA is a Python pipeline that prioritizes the causal variant of a patient with a suspected monogenic rare disease, from a GRCh38 VCF and a list of HPO terms.

It runs established tools in a fixed order (Exomiser, LIRICAL, AI-MARRVEL), retrieves supporting evidence from NCBI (PubMed, ClinVar, OMIM), and gives this evidence to a large language model (LLM), which proposes one causal variant. A rule-based **self-verification step (SKE)** then checks the LLM answer against the tool evidence on four points (output format, ACMG class, LIRICAL probability, molecular effect) and asks the LLM to reconsider when they disagree (at most two re-analyses, so at most three answers are checked).

AURORA only uses what the tools and databases return. The patient record never contains a suspected gene or variant: the candidates given to the LLM are the top-ranked variants of Exomiser and AI-MARRVEL, and each candidate's genotype is read from the patient VCF.

**Benchmark (300 published cases, synthetic VCFs, 3 runs fixed in advance).** Variant-level Recall@1: AURORA 296–298/300 (mean 99.0%), Exomiser 294/300 (98.0%), AI-MARRVEL 288/300 (96.0%). The difference with AI-MARRVEL is significant in every run (exact McNemar p = 0.002–0.039); the difference with Exomiser is not (p = 0.125–0.625). Ablations: without the candidate lines in the patient record 294/300, without Exomiser 288/300, without AI-MARRVEL 295/300; with HPO terms and sex only, the LLM names the causal gene in 43/300 cases. See [Benchmark](#benchmark) and [Limitations](#limitations).

---

## Pipeline

```
1. HPO validation      — strict check against a frozen HPO release (2026-02-16), no fuzzy matching
2. Exomiser 14.0.0     — top-5 variants; ACMG class as reported by Exomiser
3. LIRICAL 2.2.1       — likelihood-ratio posterior probability for each candidate
4. Literature          — NCBI E-utilities: PubMed titles, number of pathogenic ClinVar variants in the gene, OMIM
5. AI-MARRVEL 1.1.3    — results read from a prior AI-MARRVEL run
6. Concordance         — Exomiser top-1 vs AI-MARRVEL top-1
7. LLM                 — openai/gpt-oss-120b via the Groq API (temperature 1.0, top_p 1.0, reasoning effort medium)
8. SKE verification    — four rule-based checks, up to 2 re-analyses
9. Report              — PDF report + JSON audit file + execution log
```

If a tool fails, the error is recorded in the audit file and the analysis continues with the remaining tools.

---

## Requirements

- Python 3.12 (tested with 3.12.10) and the pinned packages of `requirements.txt`
- Java (for Exomiser and LIRICAL)
- [Exomiser](https://github.com/exomiser/Exomiser) 14.0.0 with the 2406 hg38 data release
- [LIRICAL](https://github.com/TheJacksonLaboratory/LIRICAL) 2.2.1
- [AI-MARRVEL](https://github.com/LiuzLab/AI_MARRVEL) 1.1.3 (Nextflow + Docker; on Windows, through WSL)
- A [Groq](https://console.groq.com) API key
- Internet access for Groq and NCBI

### External services and patient data

AURORA is **not** fully local. Each analysis sends data to two external services:

- **Groq** (LLM inference): HPO terms, candidate variants and tool scores;
- **NCBI E-utilities**: candidate gene symbols and variant positions.

Do not analyse real patient data with this configuration unless a data-processing agreement covers these services. `AURORA_LLM_MODEL` only selects another model on Groq: running AURORA with a model hosted on your own infrastructure would require changing `outils/llm.py`, and has not been evaluated.

NCBI content and the hosted LLM can change over time, and LLM answers are not deterministic. Every NCBI response, every LLM answer, the sampling settings and the Groq backend fingerprint (`system_fingerprint`) of each analysis are saved in its JSON audit file.

---

## Installation

```bash
git clone https://github.com/Mehdi-code-ui/AURORA-Rare-Disease.git
cd AURORA-Rare-Disease
pip install -r requirements.txt
```

Copy `.env.example` to `.env` and fill in the paths and keys (Groq API key, Exomiser, LIRICAL and AI-MARRVEL paths, output folders). `AURORA_LLM_MODEL` is the model name on Groq; the published results use `openai/gpt-oss-120b` with temperature 1.0, top_p 1.0 and reasoning effort medium.

> Never commit `.env`: it is listed in `.gitignore`.

Build the local HPO index once (downloads `hp.json` release 2026-02-16 if absent):

```bash
python outils/build_hpo_dict.py
```

Check the installation (Python and package versions, Groq key, Java ≥ 17, Exomiser and LIRICAL files, HPO index, output folders, AI-MARRVEL tools). No analysis is run and no file is changed; the command returns exit code 1 if a check fails:

```bash
python verifier_installation.py            # local checks
python verifier_installation.py --reseau   # also tests the Groq key and NCBI access
```

---

## Usage

### Command line

```bash
python main.py --dossier donnees/patient.json --vcf C:\full\path\to\patient.vcf
```

`patient.json`:

```json
{
  "nom": "Patient_001",
  "phenotype_hpo": ["HP:0001250", "HP:0002315", "HP:0000252"],
  "sex": "MALE",
  "age": "5 years",
  "origine": "North Africa"
}
```

- Every HPO code must exist in the frozen release and be a phenotypic abnormality (descendant of HP:0000118). Obsolete codes are replaced by their current term; invalid codes are rejected and reported. The analysis stops if no valid code remains.
- Instead of `phenotype_hpo`, a free-text `phenotype_description` can be given: the LLM proposes HPO terms, and each one is kept only if its code and label match the frozen release exactly.
- The fields `gene`, `variant_hgvs` and `zygosity` of earlier versions are ignored.

The command returns exit code 1 if the analysis fails without a decision.

### Web interface

```bash
python flask_agent/app.py
```

Open http://localhost:5000. The form takes the patient identifier, HPO codes, the VCF path, sex, age and origin. Progress is shown step by step; the result page shows the retained variant, the tool candidates, the SKE checks and any warnings, with the PDF report to download.

By default the server only accepts connections from the same computer. Set `AURORA_HOST=0.0.0.0` to open it on the local network.

### AI-MARRVEL

AI-MARRVEL runs as a separate Nextflow workflow, launched **before** AURORA. AURORA reads its results from `resultats/aimarrvel_<run_id>/`. If they are absent, AURORA prints the exact Nextflow command to run in WSL and continues the analysis without AI-MARRVEL; this is recorded as a warning in the audit file.

---

## Outputs

| File | Content |
|------|---------|
| `resultats/aurora_<id>_<date>_rapport.pdf` | Report: retained variant, HPO terms, tool candidates, LIRICAL, SKE checks, LLM analysis, warnings |
| `resultats/aurora_<id>_<date>_audit.json` | Full audit trail: tool and data versions, LLM model, prompt, raw LLM answers before and after SKE, NCBI responses, errors |
| `logs/agent_<date>.log` | Execution log |

`examples/` holds the audit file and PDF report of three benchmark cases (tools agree, tools disagree, Exomiser empty), with a script that recreates their inputs.

---

## Benchmark

Preparation (once):

```bash
cd benchmark
python verifier_vcfs.py phenopacket_100cases.json            # checks every causal variant and genotype in the VCFs
python verifier_phenopackets.py <phenopacket-store>/notebooks # compares each case with its source phenopacket
python ajouter_sexe_index.py <phenopacket-store>/notebooks    # adds the patient sex (subject.sex) to the index
```

Runs and analysis:

```bash
python run_benchmark.py                 # full pipeline
python run_ablation.py A                # ablation A, B, C or D
python analyse_benchmark.py --complet run1.csv run2.csv run3.csv --ablation A=ablation_A.csv B=ablation_B.csv C=ablation_C.csv D=ablation_D.csv --phenopackets verification_phenopackets.csv
```

The patient sex from the source phenopacket (152 male, 129 female, 19 unknown) is passed to Exomiser, LIRICAL and the LLM. Age and origin are not provided.

Ablations:

| | Exomiser | AI-MARRVEL | Literature + LIRICAL | Candidate lines in the patient record |
|---|---|---|---|---|
| Full | yes | yes | yes | yes |
| A | yes | yes | yes | **removed** |
| B | **no** | yes | yes | yes |
| C | yes | **no** | yes | yes |
| D | **no** | **no** | **no** | — (HPO terms only) |

Scoring (`benchmark/scoring.py`) is the same for all tools:

- **primary:** variant-level Recall@1 — exact chromosome, position, reference and alternate allele after minimal-representation normalization;
- **secondary:** gene-level Recall@1 — exact HGNC symbol, no aliases.

`analyse_benchmark.py` reports Recall@1 with Wilson 95% confidence intervals, exact McNemar tests between AURORA, Exomiser and AI-MARRVEL, run-to-run stability, confidence calibration (AUROC), a sensitivity analysis without X/Y/MT cases, and the ablation comparison.

**Frozen code.** Before the final series, the SHA-256 checksums of the code files were recorded in `CODE_GELE.txt`; `python figer_code.py --verifier` checks them (under Windows). The changes made after the last run, and the frozen files that are not distributed here, are listed in [MODIFICATIONS_APRES_GEL.md](MODIFICATIONS_APRES_GEL.md).

---

## Limitations

- Monogenic diseases and small variants only (no CNVs, structural or deep intronic variants).
- Benchmark VCFs are synthetic: one causal variant inserted into ~2,000 GIAB NA12878 background variants (chromosomes 1–22 only, drawn from a shared pool). The causal variant has QUAL 100 and background variants QUAL 50; read depths are simulated and not always consistent with the genotype.
- In 36 of the 300 cases the source phenopacket reports two causal variants in the same gene (compound heterozygous); the VCF contains only one of them. `analyse_benchmark.py --phenopackets` reports results with and without these cases.
- AI-MARRVEL was run with the VCF and HPO terms only (as in the command shown above), without the patient sex.
- The LLM is hosted externally and may change over time; LLM outputs are not fully deterministic.
- The ACMG class is the one reported by Exomiser, not an independent classification.
- The LLM confidence score is self-reported by the model.
- Only the final variant call is evaluated. The LLM's written justification can contain statements absent from the data it received (see `examples/README.md`); it is not a validated clinical interpretation.

---

## Citation

```bibtex
@misc{baadeche2026aurora,
  title  = {AURORA: combining established prioritization tools with a large language model to select the causal variant in rare diseases},
  author = {Baadeche, Abdelhadi and Chehili, Hamza},
  year   = {2026},
  note   = {Manuscript under peer review}
}
```

Code and benchmark material: Baadeche A. AURORA (version 2.0). Zenodo; 2026. https://doi.org/10.5281/zenodo.24663546

## Author

**Abdelhadi Baadeche** — ORCID [0009-0001-7384-8745](https://orcid.org/0009-0001-7384-8745)

## License

Copyright (C) 2026 Abdelhadi Baadeche.

The code is distributed under the GNU General Public License v3.0 — see [LICENSE](LICENSE). The benchmark material archived on Zenodo is distributed under CC BY 4.0.
