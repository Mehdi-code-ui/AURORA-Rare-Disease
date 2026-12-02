# ─────────────────────────────────────────────────────
# benchmark/restaurer_hpo_complets.py — Remet dans benchmark_index_300.json la
# liste COMPLETE des termes HPO de chaque patient, lue dans son phenopacket.
#
# Le script de selection des 200 cas (mai 2026) ne gardait que les 10 premiers
# termes (hpos[:10]). La regle d'extraction reste celle d'origine : termes
# phenotypicFeatures de type HP:, non exclus, dans l'ordre du phenopacket ;
# seule la coupure a 10 disparait.
#
# Securites : le script s'arrete SANS rien modifier si un phenopacket manque, si
# le variant de l'index n'y figure pas, ou si les HPO actuels ne sont pas le
# debut exact de la liste complete (= autre difference qu'une coupure).
# L'index original est sauvegarde (benchmark_index_300_hpo_tronques.json).
# Les resultats AI-MARRVEL deja recalcules pour un cas dont les HPO changent
# sont supprimes (ils seront refaits) ; l'archive d'avril n'est pas touchee.
#
# Usage (CMD) :
#   cd /d C:\agent_variants\benchmark
#   python restaurer_hpo_complets.py C:\agent_variants\phenopacket-store\notebooks
# ─────────────────────────────────────────────────────

import json
import os
import shutil
import sys

ICI        = os.path.dirname(os.path.abspath(__file__))
AGENT_DIR  = os.path.dirname(ICI)
INDEX      = os.path.join(ICI, "benchmark_index_300.json")
SAUVEGARDE = os.path.join(ICI, "benchmark_index_300_hpo_tronques.json")
RESULTATS  = os.getenv("AURORA_RESULTS_DIR", os.path.join(AGENT_DIR, "resultats"))

sys.path.insert(0, ICI)
from verifier_phenopackets import indexer_phenopackets, variants_du_phenopacket, norm_chrom  # noqa: E402


def hpo_complets(pp):
    """Regle d'origine sans coupure : type HP:, non exclu, ordre du phenopacket."""
    out = []
    for pf in pp.get("phenotypicFeatures", []):
        code = (pf.get("type") or {}).get("id", "")
        if code.startswith("HP:") and not pf.get("excluded", False):
            out.append(code)
    return out


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage : python restaurer_hpo_complets.py <dossier_phenopacket_store>")
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)

    pps = indexer_phenopackets(sys.argv[1])
    problemes, nouveaux = [], {}
    for cas in index:
        rid = cas["run_id"]
        chemins = pps.get(rid, [])
        if not chemins:
            problemes.append(f"{rid} : phenopacket introuvable")
            continue
        with open(chemins[0], encoding="utf-8") as f:
            pp = json.load(f)
        if not any(v["chrom"] == norm_chrom(cas["chrom"]) and v["pos"] == str(cas["pos"])
                   for v in variants_du_phenopacket(pp)):
            problemes.append(f"{rid} : le variant de l'index n'est pas dans ce phenopacket")
            continue
        complets, actuels = hpo_complets(pp), list(cas["hpos"])
        if complets[:len(actuels)] != actuels:
            problemes.append(f"{rid} : les HPO actuels ne sont pas le debut de la liste complete")
            continue
        nouveaux[rid] = complets

    if problemes:
        print("❌ Arret, index NON modifie :")
        for p in problemes:
            print("   ", p)
        sys.exit(1)

    changes = [c for c in index if nouveaux[c["run_id"]] != c["hpos"]]
    avant = [len(c["hpos"]) for c in index]
    apres = [len(nouveaux[c["run_id"]]) for c in index]
    if not changes:
        print("✅ Aucun cas a modifier : les HPO de l'index sont deja complets.")
        return

    if not os.path.exists(SAUVEGARDE):
        shutil.copy2(INDEX, SAUVEGARDE)
        print(f"Sauvegarde de l'index : {SAUVEGARDE}")
    for c in index:
        c["hpos"] = nouveaux[c["run_id"]]
    with open(INDEX, "w", encoding="utf-8") as f:
        json.dump(index, f, indent=2, ensure_ascii=False)

    refaits = []
    for c in changes:
        d = os.path.join(RESULTATS, f"aimarrvel_{c['run_id']}")
        if os.path.exists(d):
            shutil.rmtree(d)
            refaits.append(c["run_id"])

    print(f"✅ {len(changes)} cas avec HPO completes (les {len(index) - len(changes)} autres inchanges)")
    print(f"   HPO par cas : moyenne {sum(avant)/len(avant):.1f} -> {sum(apres)/len(apres):.1f} | "
          f"maximum {max(avant)} -> {max(apres)} | cas a moins de 3 HPO : "
          f"{sum(n < 3 for n in apres)}")
    if refaits:
        print(f"   Resultats AI-MARRVEL recents supprimes (a refaire) : {', '.join(refaits)}")
    print("\nEtape suivante : python preparer_aimarrvel_300.py")


if __name__ == "__main__":
    main()
