# ─────────────────────────────────────────────────────
# benchmark/ajouter_sexe_index.py — Ajoute le sexe de chaque patient a
# benchmark_index_300.json, lu dans son phenopacket d'origine (subject.sex).
#
# MALE / FEMALE sont recopies ; UNKNOWN_SEX, OTHER_SEX ou absent -> UNKNOWN.
# L'index original est d'abord sauvegarde (benchmark_index_300_sans_sexe.json) ;
# aucun autre champ n'est modifie. Le script s'arrete si un seul cas n'a pas
# de phenopacket, ou si un phenopacket ne correspond pas au variant de l'index.
#
# Usage (CMD) :
#   cd /d C:\agent_variants\benchmark
#   python ajouter_sexe_index.py C:\agent_variants\phenopacket-store\notebooks
# ─────────────────────────────────────────────────────

import json
import os
import shutil
import sys
from collections import Counter

ICI        = os.path.dirname(os.path.abspath(__file__))
INDEX      = os.path.join(ICI, "benchmark_index_300.json")
SAUVEGARDE = os.path.join(ICI, "benchmark_index_300_sans_sexe.json")

sys.path.insert(0, ICI)
from verifier_phenopackets import indexer_phenopackets, variants_du_phenopacket, norm_chrom  # noqa: E402


def sexe_index(pp):
    s = str((pp.get("subject") or {}).get("sex", "")).upper()
    return s if s in ("MALE", "FEMALE") else "UNKNOWN"


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage : python ajouter_sexe_index.py <dossier_phenopacket_store>")
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)

    pps = indexer_phenopackets(sys.argv[1])
    problemes = []
    for cas in index:
        chemins = pps.get(cas["run_id"], [])
        if not chemins:
            problemes.append(f"{cas['run_id']} : phenopacket introuvable")
            continue
        with open(chemins[0], encoding="utf-8") as f:
            pp = json.load(f)
        vs = variants_du_phenopacket(pp)
        if not any(v["chrom"] == norm_chrom(cas["chrom"]) and v["pos"] == str(cas["pos"]) for v in vs):
            problemes.append(f"{cas['run_id']} : le variant de l'index n'est pas dans ce phenopacket")
            continue
        cas["_sexe"] = sexe_index(pp)

    if problemes:
        print("❌ Arret, index NON modifie :")
        for p in problemes:
            print("   ", p)
        sys.exit(1)

    deja = [c for c in index if "sex" in c and c["sex"] != c["_sexe"]]
    if deja:
        print(f"❌ Arret : {len(deja)} cas ont deja un champ 'sex' different. Index NON modifie.")
        sys.exit(1)

    if not os.path.exists(SAUVEGARDE):
        shutil.copy2(INDEX, SAUVEGARDE)
        print(f"Sauvegarde de l'index original : {SAUVEGARDE}")
    for cas in index:
        cas["sex"] = cas.pop("_sexe")
    with open(INDEX, "w", encoding="utf-8") as f:
        json.dump(index, f, indent=2, ensure_ascii=False)

    print(f"✅ {len(index)} cas mis a jour : {dict(Counter(c['sex'] for c in index))}")
    xy = Counter((c["sex"]) for c in index if norm_chrom(c["chrom"]) == "X")
    print(f"   Cas sur le chromosome X : {dict(xy)}")


if __name__ == "__main__":
    main()
