# Worked examples

Three patients from the 300-case benchmark, run end-to-end with `main.py`
(full configuration). They illustrate the three situations met in the benchmark:

| Case | Situation | Agent decision |
|------|-----------|----------------|
| PMID_9312167_A_I_2 (SLC4A1) | Exomiser and AI-MARRVEL agree | chr17:44255707 C>T, SLC4A1 |
| PMID_38325380_Patient_7 (ZFX) | Exomiser and AI-MARRVEL disagree (SIRPA vs ZFX) | chrX:24211279 A>G, ZFX |
| PMID_23602711_III_1_from_SRI1 (ANTXR1) | Exomiser retains no variant after filtering; AI-MARRVEL top 5 used as fallback candidate list | chr2:69245213 A>G, ANTXR1 |

In all three cases the selected variant is the published causal variant.

## Reproducing

```
python examples/preparer_exemples.py
```

writes `examples/dossiers/<id>.json` with the patient's name, HPO terms and sex only
(no gene, variant or disease is given to the agent) and prints the `main.py` commands to run.

## Outputs (`sorties/`)

For each case:
- `*_audit.json`: full audit trail (tool versions, validated HPO terms, candidates and
  evidence from each tool, exact prompt, LLM answers before and after the SKE check, decision, warnings);
- `*_rapport.pdf`: human-readable report generated from the same data.

The outputs were produced on 2026-11-28 with the frozen pipeline code. The report generator
(`outils/sauvegarder.py`) was modified after the benchmark series. The changes affect the
audit/PDF layout only, not any decision.

## Caveat on the LLM explanations

Only the final decision line (`VARIANT_CAUSAL`) is evaluated in the benchmark. The free-text
justification written by the LLM may contain statements that are **not** present in the data it
received. These examples contain such statements:

- in silico scores (REVEL, CADD) and exon positions that no tool provided (ANTXR1);
- variant-level ClinVar claims, although ClinVar is queried at gene level only (SLC4A1, ANTXR1);
- article content inferred from titles alone (ZFX, SLC4A1);
- wrong reasons for Exomiser's empty result (ANTXR1).

The audit file contains the exact prompt, so every claim can be checked against what the LLM
actually received. The explanations are not validated clinical interpretations.
