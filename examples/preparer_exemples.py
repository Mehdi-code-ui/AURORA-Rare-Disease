# ─────────────────────────────────────────────────────────────
# examples/preparer_exemples.py — dossiers patient des exemples
#
# Cree, pour 3 cas du benchmark, le dossier clinique JSON attendu par
# main.py (nom, termes HPO, sexe), SANS aucune verite terrain (ni gene,
# ni variant, ni maladie). Affiche ensuite la commande main.py a lancer.
#
#   1. PMID_9312167_A_I_2            SLC4A1 : outils concordants
#   2. PMID_38325380_Patient_7       ZFX    : Exomiser et AI-MARRVEL en desaccord
#   3. PMID_23602711_III_1_from_SRI1 ANTXR1 : Exomiser sans resultat,
#                                             liste AI-MARRVEL utilisee
#
# Usage : python examples\preparer_exemples.py
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import json
import os

RACINE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INDEX     = os.path.join(RACINE, "benchmark", "benchmark_index_300.json")
VCF_DIR   = os.path.join(RACINE, "benchmark", "vcfs")
SORTIE    = os.path.join(RACINE, "examples", "dossiers")
EXEMPLES  = ["PMID_9312167_A_I_2", "PMID_38325380_Patient_7",
             "PMID_23602711_III_1_from_SRI1"]

with open(INDEX, encoding="utf-8") as f:
    index = {c["run_id"]: c for c in json.load(f)}

os.makedirs(SORTIE, exist_ok=True)
for rid in EXEMPLES:
    cas = index[rid]
    dossier = {"nom": rid, "phenotype_hpo": list(cas["hpos"]),
               "sex": cas.get("sex", "UNKNOWN"), "age": "", "origine": ""}
    chemin = os.path.join(SORTIE, f"{rid}.json")
    with open(chemin, "w", encoding="utf-8") as f:
        json.dump(dossier, f, ensure_ascii=False, indent=2)
    vcf = os.path.join(VCF_DIR, f"{rid}.vcf")
    print(f"python main.py --dossier \"{chemin}\" --vcf \"{vcf}\"")
