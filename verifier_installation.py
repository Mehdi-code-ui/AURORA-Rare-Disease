# ─────────────────────────────────────────────────────
# verifier_installation.py — Verifie l'installation d'AURORA avant une analyse
#
#   python verifier_installation.py            # verifications locales
#   python verifier_installation.py --reseau   # + test de la cle Groq et de NCBI
#
# Ne lance aucune analyse et ne modifie aucun fichier.
# Code retour : 0 si aucune verification n'echoue, 1 sinon.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import argparse
import importlib.metadata as md
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile

RACINE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, RACINE)

PYTHON_TESTE = "3.12.10"
JAVA_MIN = 17                 # Exomiser 14 et LIRICAL 2 demandent Java 17 ou plus

_resultats = []               # (statut, verification, detail)


def _note(statut, nom, detail=""):
    _resultats.append((statut, nom, detail))
    print(f"[{statut:<5}] {nom}" + (f" — {detail}" if detail else ""))


def ok(nom, detail=""):
    _note("OK", nom, detail)


def avert(nom, detail=""):
    _note("AVERT", nom, detail)


def echec(nom, detail=""):
    _note("ECHEC", nom, detail)


# ── 1. Python et paquets ──────────────────────────────
def verifier_python():
    v = platform.python_version()
    if sys.version_info < (3, 12):
        echec("Python", f"{v} ; Python 3.12 requis")
    elif v != PYTHON_TESTE:
        avert("Python", f"{v} ; teste avec {PYTHON_TESTE}")
    else:
        ok("Python", v)


def verifier_paquets():
    chemin = os.path.join(RACINE, "requirements.txt")
    if not os.path.isfile(chemin):
        echec("requirements.txt", "fichier absent")
        return
    manquants, differents = [], []
    with open(chemin, encoding="utf-8") as f:
        for ligne in f:
            ligne = ligne.split("#", 1)[0].strip()
            if not ligne:
                continue
            spec, _, marqueur = ligne.partition(";")
            if "Windows" in marqueur and platform.system() != "Windows":
                continue
            m = re.match(r"^([A-Za-z0-9_.\-]+)==([^\s]+)$", spec.strip())
            if not m:
                continue
            nom, attendue = m.groups()
            try:
                installee = md.version(nom)
            except md.PackageNotFoundError:
                manquants.append(nom)
                continue
            if installee != attendue:
                differents.append(f"{nom} {installee} (attendu {attendue})")
    if manquants:
        echec("Paquets Python", "absents : " + ", ".join(manquants) +
              " ; lancer pip install -r requirements.txt")
    elif differents:
        avert("Paquets Python", "versions differentes : " + "; ".join(differents))
    else:
        ok("Paquets Python", "versions de requirements.txt")


# ── 2. Configuration (.env) et cles ───────────────────
def charger_env():
    chemin = os.path.join(RACINE, ".env")
    try:
        from dotenv import load_dotenv
    except ImportError:
        echec(".env", "python-dotenv non installe")
        return
    if os.path.isfile(chemin):
        load_dotenv(chemin)
        ok(".env", chemin)
    else:
        avert(".env", "absent ; seules les variables d'environnement du systeme sont lues "
                      "(copier .env.example vers .env)")


def cles_groq():
    return [k for k in [os.getenv("GROQ_API_KEY")] +
            [os.getenv(f"GROQ_API_KEY_{i}") for i in range(2, 15)] if k]


def verifier_cles():
    n = len(cles_groq())
    if n == 0:
        echec("Cle Groq", "GROQ_API_KEY absente")
    else:
        ok("Cle Groq", f"{n} cle(s) configuree(s)")
    modele = os.getenv("AURORA_LLM_MODEL", "openai/gpt-oss-120b")
    if modele != "openai/gpt-oss-120b":
        avert("Modele LLM", f"{modele} ; les resultats publies utilisent openai/gpt-oss-120b")
    else:
        ok("Modele LLM", modele)


# ── 3. Java, Exomiser, LIRICAL ────────────────────────
def verifier_java():
    if not shutil.which("java"):
        echec("Java", "commande java introuvable dans le PATH")
        return
    try:
        p = subprocess.run(["java", "-version"], capture_output=True, text=True, timeout=30)
        sortie = (p.stderr or "") + (p.stdout or "")
    except Exception as e:
        echec("Java", f"java -version a echoue : {e}")
        return
    m = re.search(r'version "(\d+)(?:\.(\d+))?', sortie)
    if not m:
        avert("Java", "version non lue : " + sortie.strip().splitlines()[0] if sortie.strip() else "sortie vide")
        return
    majeure = int(m.group(1))
    if majeure == 1 and m.group(2):            # ancien format "1.8"
        majeure = int(m.group(2))
    if majeure < JAVA_MIN:
        echec("Java", f"version {majeure} ; Java {JAVA_MIN} ou plus requis")
    else:
        ok("Java", f"version {majeure}")


def _fichier(nom, chemin, conseil=""):
    if chemin and os.path.isfile(chemin):
        ok(nom, chemin)
        return True
    echec(nom, f"introuvable : {chemin}" + (f" ; {conseil}" if conseil else ""))
    return False


def _dossier(nom, chemin, conseil=""):
    if chemin and os.path.isdir(chemin):
        ok(nom, chemin)
        return True
    echec(nom, f"introuvable : {chemin}" + (f" ; {conseil}" if conseil else ""))
    return False


def verifier_exomiser_lirical():
    try:
        from outils import exomiser, lirical
    except Exception as e:
        echec("Modules Exomiser/LIRICAL", f"import impossible : {e}")
        return

    _fichier("Exomiser (jar)", exomiser.EXOMISER_JAR, "variable EXOMISER_JAR")
    if _dossier("Exomiser (donnees)", exomiser.EXOMISER_DATA, "variable EXOMISER_DATA"):
        contenu = os.listdir(exomiser.EXOMISER_DATA)
        for prefixe in ("2406_hg38", "2406_phenotype"):
            if not any(c.startswith(prefixe) for c in contenu):
                avert("Exomiser (donnees)", f"aucun dossier {prefixe}* dans {exomiser.EXOMISER_DATA}")
    _dossier("Exomiser hg38 (pour LIRICAL)", lirical.EXOMISER_HG38, "variable EXOMISER_HG38")

    _fichier("LIRICAL (jar)", lirical.LIRICAL_JAR, "variable LIRICAL_JAR")
    if _dossier("LIRICAL (donnees)", lirical.LIRICAL_DATA, "variable LIRICAL_DATA"):
        for f in ("hp.json", "phenotype.hpoa"):
            if not os.path.isfile(os.path.join(lirical.LIRICAL_DATA, f)):
                avert("LIRICAL (donnees)", f"{f} absent de {lirical.LIRICAL_DATA}")


# ── 4. Ontologie HPO et dossiers de sortie ────────────
def verifier_hpo():
    try:
        from outils import hpo_converter
    except Exception as e:
        echec("Index HPO", f"import impossible : {e}")
        return
    _fichier("Index HPO", hpo_converter.HPO_INDEX_PATH, "lancer python outils/build_hpo_dict.py")


def _inscriptible(nom, chemin):
    if not os.path.isdir(chemin):
        avert(nom, f"absent : {chemin} (cree au premier lancement)")
        return
    try:
        with tempfile.TemporaryFile(dir=chemin):
            pass
        ok(nom, chemin)
    except OSError as e:
        echec(nom, f"ecriture impossible dans {chemin} : {e}")


def verifier_dossiers():
    # memes valeurs par defaut que main.py
    _inscriptible("Dossier des journaux", os.getenv("AURORA_LOGS_DIR", r"C:\agent_variants\logs"))
    _inscriptible("Dossier des resultats", os.getenv("AURORA_RESULTS_DIR", r"C:\agent_variants\resultats"))


# ── 5. AI-MARRVEL (etape separee, facultative) ────────
def verifier_aimarrvel():
    outils_trouves = [o for o in ("docker", "wsl", "nextflow") if shutil.which(o)]
    if not outils_trouves:
        avert("AI-MARRVEL", "ni docker, ni wsl, ni nextflow dans le PATH : AI-MARRVEL ne pourra pas "
                            "etre lance ; AURORA continuera sans lui (avertissement dans l'audit)")
    else:
        ok("AI-MARRVEL (outils)", ", ".join(outils_trouves) + " trouve(s)")
    if not os.getenv("AIMARRVEL_VERSION"):
        avert("AI-MARRVEL (version)", "AIMARRVEL_VERSION non renseignee : la version ne sera pas "
                                      "ecrite dans l'audit")


# ── 6. Reseau (facultatif) ────────────────────────────
def verifier_reseau():
    cles = cles_groq()
    modele = os.getenv("AURORA_LLM_MODEL", "openai/gpt-oss-120b")
    if cles:
        try:
            from groq import Groq
            ids = [m.id for m in Groq(api_key=cles[0]).models.list().data]
            if modele in ids:
                ok("Groq", f"cle valide, modele {modele} disponible")
            else:
                echec("Groq", f"cle valide mais modele {modele} absent de la liste Groq")
        except Exception as e:
            echec("Groq", f"appel impossible : {type(e).__name__}: {e}")
    try:
        import requests
        r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi",
                         params={"db": "pubmed", "retmode": "json"}, timeout=15)
        if r.status_code == 200:
            ok("NCBI E-utilities", "accessible")
        else:
            echec("NCBI E-utilities", f"HTTP {r.status_code}")
    except Exception as e:
        echec("NCBI E-utilities", f"inaccessible : {type(e).__name__}: {e}")


def main():
    ap = argparse.ArgumentParser(description="Verifie l'installation d'AURORA (aucune analyse lancee).")
    ap.add_argument("--reseau", action="store_true",
                    help="tester aussi la cle Groq et l'acces a NCBI (requiert Internet)")
    args = ap.parse_args()

    print("AURORA — verification de l'installation\n")
    verifier_python()
    verifier_paquets()
    charger_env()
    verifier_cles()
    verifier_java()
    verifier_exomiser_lirical()
    verifier_hpo()
    verifier_dossiers()
    verifier_aimarrvel()
    if args.reseau:
        verifier_reseau()

    n_echec = sum(1 for s, _, _ in _resultats if s == "ECHEC")
    n_avert = sum(1 for s, _, _ in _resultats if s == "AVERT")
    print(f"\n{len(_resultats)} verifications : {n_echec} echec(s), {n_avert} avertissement(s).")
    if n_echec:
        print("Corriger les echecs avant de lancer une analyse.")
    return 1 if n_echec else 0


if __name__ == "__main__":
    sys.exit(main())
