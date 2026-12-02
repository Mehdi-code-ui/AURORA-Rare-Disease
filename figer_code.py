# ─────────────────────────────────────────────────────
# figer_code.py — Fige le code avant les runs finaux : ecrit l'empreinte
# SHA-256 de chaque fichier de code dans CODE_GELE.txt (avec la date).
#
#   python figer_code.py            -> cree CODE_GELE.txt (une seule fois)
#   python figer_code.py --verifier -> verifie que rien n'a change depuis
#
# Permet de verifier que les 3 runs et les ablations ont tourne sur
# exactement le meme code.
# ─────────────────────────────────────────────────────
import hashlib
import os
import sys
from datetime import datetime

ICI = os.path.dirname(os.path.abspath(__file__))
SORTIE = os.path.join(ICI, "CODE_GELE.txt")
DOSSIERS = ["", "outils", "benchmark", "flask_agent"]
EXCLUS = {"figer_code.py"}


def fichiers():
    out = []
    for d in DOSSIERS:
        base = os.path.join(ICI, d)
        if not os.path.isdir(base):
            continue
        for f in sorted(os.listdir(base)):
            if (f.endswith(".py") or f == "requirements.txt") and f not in EXCLUS:
                out.append(os.path.join(d, f) if d else f)
    return out


def empreinte(rel):
    with open(os.path.join(ICI, rel), "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    if "--verifier" in sys.argv:
        if not os.path.exists(SORTIE):
            sys.exit("❌ CODE_GELE.txt absent : lancer d'abord python figer_code.py")
        attendu = {}
        for l in open(SORTIE, encoding="utf-8"):
            if l.startswith("#") or not l.strip():
                continue
            h, rel = l.rstrip("\n").split("  ", 1)
            attendu[rel] = h
        actuels = set(fichiers())
        modifies = [r for r in attendu if r in actuels and empreinte(r) != attendu[r]]
        absents = [r for r in attendu if r not in actuels]
        nouveaux = sorted(actuels - set(attendu))
        for r in modifies: print(f"❌ modifie : {r}")
        for r in absents:  print(f"❌ absent  : {r}")
        for r in nouveaux: print(f"⚠️ nouveau : {r}")
        print("✅ Code identique a la version figee." if not (modifies or absents)
              else "❌ Le code a change depuis le gel.")
        return
    if os.path.exists(SORTIE):
        sys.exit("❌ CODE_GELE.txt existe deja (code deja fige). Utiliser --verifier.")
    lignes = [f"# Code fige le {datetime.now().isoformat(timespec='seconds')}"]
    lignes += [f"{empreinte(r)}  {r}" for r in fichiers()]
    with open(SORTIE, "w", encoding="utf-8") as f:
        f.write("\n".join(lignes) + "\n")
    print(f"✅ {len(lignes) - 1} fichiers figes dans {SORTIE}")


if __name__ == "__main__":
    main()
