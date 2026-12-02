# ─────────────────────────────────────────────────────
# benchmark/preparer_aimarrvel_300.py — Prepare la relance d'AI-MARRVEL sur
# les 300 VCF actuels (regeneres le 18/11/2026 avec la bonne zygosite).
#
# 1. Met de cote les anciens resultats AI-MARRVEL (calcules en avril 2026 sur
#    l'ancienne version des VCF) : resultats\aimarrvel_<id> est deplace dans
#    resultats\archive_aimarrvel_vcf_avril\. Rien n'est supprime.
# 2. Ecrit pour chaque cas le fichier HPO d'AI-MARRVEL avec les MEMES codes que
#    ceux donnes au pipeline (validation stricte outils/hpo_converter).
# 3. Ecrit la liste des 300 cas (benchmark\liste_aimarrvel_300.txt) lue par
#    relancer_aimarrvel_300.sh dans WSL.
#
# Usage (CMD, une seule fois) :
#   cd /d C:\agent_variants\benchmark
#   python preparer_aimarrvel_300.py
# ─────────────────────────────────────────────────────

import json
import os
import shutil
import sys

ICI       = os.path.dirname(os.path.abspath(__file__))
AGENT_DIR = os.path.dirname(ICI)
sys.path.insert(0, AGENT_DIR)
from outils.hpo_converter import valider_codes_hpo, version_hpo  # noqa: E402

INDEX     = os.path.join(ICI, "benchmark_index_300.json")
RESULTATS = os.getenv("AURORA_RESULTS_DIR", os.path.join(AGENT_DIR, "resultats"))
ARCHIVE   = os.path.join(RESULTATS, "archive_aimarrvel_vcf_avril")
HPO_DIR   = os.path.join(ICI, "hpo_files_aimarrvel")
LISTE     = os.path.join(ICI, "liste_aimarrvel_300.txt")


def vers_wsl(chemin):
    """C:\\a\\b -> /mnt/c/a/b ; /mnt/... inchange."""
    if chemin.startswith("/mnt/"):
        return chemin
    lettre, reste = chemin[0].lower(), chemin[2:].replace("\\", "/")
    return f"/mnt/{lettre}{reste}"


def vers_windows(chemin):
    if chemin.startswith("/mnt/") and len(chemin) > 6:
        return chemin[5].upper() + ":" + chemin[6:].replace("/", os.sep)
    return chemin


def main():
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)
    print(f"Index : {len(index)} cas | HPO {version_hpo()}")

    # Verifications avant toute modification
    absents = [c["run_id"] for c in index if not os.path.exists(vers_windows(c["vcf"]))]
    if absents:
        sys.exit(f"❌ {len(absents)} VCF introuvables (ex. {absents[0]}). Rien n'a ete modifie.")
    hpo = {}
    for c in index:
        try:
            codes, _ = valider_codes_hpo(c["hpos"])
        except Exception as e:
            sys.exit(f"❌ HPO invalides pour {c['run_id']} : {e}. Rien n'a ete modifie.")
        hpo[c["run_id"]] = codes

    # 1. Archive des anciens resultats (une seule fois)
    if os.path.exists(ARCHIVE):
        print(f"Archive deja presente ({ARCHIVE}) : anciens resultats deja mis de cote.")
        deja = [c["run_id"] for c in index
                if os.path.exists(os.path.join(RESULTATS, f"aimarrvel_{c['run_id']}"))]
        print(f"   {len(deja)} dossiers aimarrvel_<id> presents (nouveaux resultats, conserves).")
    else:
        os.makedirs(ARCHIVE)
        n = 0
        for c in index:
            src = os.path.join(RESULTATS, f"aimarrvel_{c['run_id']}")
            if os.path.exists(src):
                shutil.move(src, os.path.join(ARCHIVE, f"aimarrvel_{c['run_id']}"))
                n += 1
        print(f"✅ {n} anciens dossiers AI-MARRVEL deplaces dans {ARCHIVE}")

    # 2. Fichiers HPO + 3. liste des cas
    os.makedirs(HPO_DIR, exist_ok=True)
    with open(LISTE, "w", encoding="utf-8", newline="\n") as lst:
        for c in index:
            chemin_hpo = os.path.join(HPO_DIR, f"{c['run_id']}.txt")
            with open(chemin_hpo, "w", encoding="utf-8", newline="\n") as h:
                h.write("\n".join(hpo[c["run_id"]]) + "\n")
            lst.write(f"{c['run_id']}|{vers_wsl(c['vcf'])}|{vers_wsl(chemin_hpo)}\n")
    print(f"✅ {len(index)} fichiers HPO dans {HPO_DIR}")
    print(f"✅ Liste des cas : {LISTE}")
    print("\nEtape suivante (WSL) : bash /mnt/c/agent_variants/benchmark/relancer_aimarrvel_300.sh")


if __name__ == "__main__":
    main()
