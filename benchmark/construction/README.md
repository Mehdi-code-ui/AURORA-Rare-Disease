# How the 300-case benchmark was built

This folder contains the scripts that produced the AURORA benchmark, from the
Phenopacket Store to the final `benchmark_index_300.json` and the 300 VCF files.
Steps 1–2 were originally run as inline commands (April and May 2026) and step 3
as a stand-alone script (November 2026). They are reproduced here with their
original logic unchanged; only file paths became command-line arguments.

Inputs:

- Phenopacket Store v0.1.21 (`phenopacket-store/`, 10,767 JSON files, of which 10,020 are phenopackets)
- GIAB NA12878 benchmark VCF `HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`

## Pipeline

| Step | Script | Run on | What it does |
|---|---|---|---|
| 1 | `1_selectionner_100_cas.py` | 10 Apr 2026 | 100 cases: ≥3 non-excluded phenotypic features, ACMG pathogenic or likely pathogenic, first variant with a `vcfRecord`, `random.seed(42)`, one case per gene |
| 2 | `2_selectionner_200_cas.py` | May 2026 | 200 further cases (step-1 cases excluded): ≥2 HPO terms, **no ACMG filter**, MT excluded, at most 3 cases per gene, `random.seed(2026)`, unseen genes first; kept only the first 10 HPO terms (undone in step 7) |
| 3 | `3_ajouter_zygosite.py` | 18 Nov 2026 | adds the causal variant's zygosity (`allelicState`) to both case files |
| 4 | `4_generer_vcfs.py` | 18 Nov 2026 | one VCF per case: causal variant (genotype from step 3) + 2,000 GIAB background variants; run once per case file, each time with `random.seed(42)` |
| 5 | `5_fusionner_index.py` | — | index of the 300 cases = 100 cases of step 1 followed by the 200 cases of step 2 |
| 6 | `../ajouter_sexe_index.py` | 20 Nov 2026 | adds the patient sex (`subject.sex`) |
| 7 | `../restaurer_hpo_complets.py` | 20 Nov 2026 | restores the complete HPO list of the 80 cases truncated to 10 terms in step 2 |

```bash
python3 1_selectionner_100_cas.py phenopacket-store/notebooks phenopacket_100cases.json
python3 2_selectionner_200_cas.py phenopacket-store phenopacket_100cases.json phenopacket_200new_cases.json
python3 3_ajouter_zygosite.py phenopacket_100cases.json phenopacket_200new_cases.json
python3 4_generer_vcfs.py HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz phenopacket_100cases.json vcfs index_100.json
python3 4_generer_vcfs.py HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz phenopacket_200new_cases.json vcfs index_200.json
python3 5_fusionner_index.py index_100.json index_200.json benchmark_index_300.json
python3 ../ajouter_sexe_index.py phenopacket-store/notebooks
python3 ../restaurer_hpo_complets.py phenopacket-store/notebooks
```

Steps 1 and 2 accept `--verifier <reference.json>` to check that a new run
selects the same cases in the same order. The selection depends on the order in
which `glob` lists the files, which can differ between file systems; the
published case files are the reference. Checked on 20 Nov 2026 (WSL, Python 3,
Phenopacket Store v0.1.21): step 1 found 8,330 eligible cases and step 2 1,719,
and both reproduced the published case files exactly (same cases, same order).
On 23 Nov 2026, step 4 run again on both case files regenerated all 300 VCFs
byte-for-byte identical to the published ones.

## Resulting benchmark (as published)

- 300 cases, 274 distinct genes; 299 ACMG pathogenic, 1 of uncertain significance
- HPO terms per case: mean 10.8, maximum 40; 8 cases have fewer than 3 terms (from step 2)
- causal genotype: 161 heterozygous, 124 homozygous, 15 hemizygous; patient sex: 152 male, 129 female, 19 unknown
- checks: `../verifier_vcfs.py` (causal variant and genotype present in every VCF) and
  `../verifier_phenopackets.py` (every case matches its source phenopacket)

## Known limitations

- The two selections used different criteria (steps 1 and 2 above).
- Background variants come from chromosomes 1–22 only and are drawn from one shared pool of 50,000 GIAB variants; the causal variant has QUAL 100 and background variants QUAL 50; read depths are random and not always consistent with the genotype.
- 36 cases are compound heterozygous in the source phenopacket, but each VCF contains a single causal variant.
- The VCFs were regenerated on 18 Nov 2026 to carry the correct causal genotype; AI-MARRVEL was re-run on these VCFs (`../preparer_aimarrvel_300.py`, `../relancer_aimarrvel_300.sh`) so that all tools analyse the same files.
