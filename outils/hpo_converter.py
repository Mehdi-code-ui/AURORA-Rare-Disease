# ─────────────────────────────────────────────────────
# outils/hpo_converter.py — Conversion texte -> HPO + validation stricte
#
# Validation 100 % locale sur l'ontologie HPO figee (hpo_index.json,
# construit par build_hpo_dict.py). Aucun appel web, aucun appariement flou.
#
# Regles (dans l'ordre) pour une paire (code, libelle) proposee :
#   1. Code obsolete / identifiant alternatif -> remplace par le code officiel
#   2. Code existant ET libelle = libelle officiel ou synonyme EXACT du code
#      -> ACCEPTE
#   3. Sinon, libelle = libelle/synonyme exact d'UN SEUL autre terme
#      -> CORRIGE vers ce terme
#   4. Libelle partage par plusieurs termes -> REJETE (ambigu)
#   5. Tout le reste -> REJETE
# Un code accepte doit appartenir a "Phenotypic abnormality" (HP:0000118).
# Codes saisis sans libelle : acceptes s'ils existent (regle 1) et sont
# phenotypiques. Aucun code non valide n'est transmis au pipeline.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import os
import json
import re
from dotenv import load_dotenv

load_dotenv()

DONNEES_DIR    = os.getenv("AURORA_DONNEES_DIR", r"C:\agent_variants\donnees")
HPO_INDEX_PATH = os.getenv("HPO_INDEX_PATH", os.path.join(DONNEES_DIR, "hpo_index.json"))


_INDEX = None


class HPOValidationError(Exception):
    """Aucun code HPO valide : le pipeline ne doit pas continuer."""


def normaliser(texte):
    t = str(texte or "").lower().strip()
    t = re.sub(r"[\u2010-\u2015\u2212]", "-", t)
    t = re.sub(r"\s+", " ", t)
    return t.strip(" .;,:")


def charger_index():
    global _INDEX
    if _INDEX is None:
        if not os.path.exists(HPO_INDEX_PATH):
            raise FileNotFoundError(
                f"{HPO_INDEX_PATH} absent — lancez build_hpo_dict.py")
        with open(HPO_INDEX_PATH, encoding="utf-8") as f:
            _INDEX = json.load(f)
        _INDEX["_phenotypic_set"] = set(_INDEX["phenotypic"])
    return _INDEX


def version_hpo():
    return charger_index().get("version", "?")


def label_officiel(code):
    t = charger_index()["terms"].get(code)
    return t["label"] if t else None


def hpo_avec_libelles(codes):
    """Codes HPO avec leur nom officiel (index local fige), pour les prompts :
    'HP:0001252 (Hypotonia); HP:0000750 (Delayed speech and language development)'."""
    out = []
    for c in codes or []:
        try:
            lab = label_officiel(c)
        except Exception:
            lab = None
        out.append(f"{c} ({lab})" if lab else str(c))
    return "; ".join(out) if out else "aucun"


def _resoudre_code(code):
    """Code officiel courant (gere alt_id et obsolete), et note eventuelle."""
    idx = charger_index()
    c = str(code or "").strip().upper().replace("HP_", "HP:")
    if not re.fullmatch(r"HP:\d{7}", c):
        return None, "format invalide"
    note = None
    if c not in idx["terms"] and c in idx["alt_ids"]:
        c, note = idx["alt_ids"][c], f"identifiant alternatif -> {idx['alt_ids'][c]}"
    t = idx["terms"].get(c)
    if t is None:
        return None, "code inexistant dans HPO"
    if t["obsolete"]:
        if t.get("replaced_by") and t["replaced_by"] in idx["terms"]:
            return t["replaced_by"], f"code obsolete remplace par {t['replaced_by']}"
        return None, "code obsolete sans remplacement"
    return c, note


def valider_paire(code, label=""):
    """Valide une paire (code, libelle). Retourne un dict de rapport."""
    idx = charger_index()
    entree = {"code_propose": code, "label_propose": label}
    code_res, note = _resoudre_code(code)
    lab = normaliser(label)

    def _ok(c, statut, raison):
        if c not in idx["_phenotypic_set"]:
            return {**entree, "statut": "rejete", "code": None,
                    "raison": f"{c} n'est pas une anomalie phenotypique (HP:0000118)"}
        return {**entree, "statut": statut, "code": c,
                "label": idx["terms"][c]["label"], "raison": raison}

    # Sans libelle (code saisi directement) : existence + phenotypique
    if not lab:
        if code_res:
            return _ok(code_res, "remplace" if note else "accepte", note or "code existant")
        return {**entree, "statut": "rejete", "code": None, "raison": note}

    # Regle 2 : code + libelle exact du meme terme
    if code_res:
        t = idx["terms"][code_res]
        if lab in {normaliser(x) for x in [t["label"]] + t["exact_synonyms"]}:
            return _ok(code_res, "remplace" if note else "accepte", note or "code et libelle concordants")

    # Regles 3-4 : libelle exact d'un autre terme
    candidats = idx["lookup"].get(lab, [])
    if len(candidats) == 1:
        return _ok(candidats[0], "corrige",
                   f"libelle exact de {candidats[0]} (code propose : {code})")
    if len(candidats) > 1:
        return {**entree, "statut": "rejete", "code": None,
                "raison": f"libelle ambigu ({', '.join(candidats)})"}

    return {**entree, "statut": "rejete", "code": None,
            "raison": "libelle non trouve dans HPO" + (f" ; {note}" if note else "")}


def valider_codes_hpo(codes, labels=None, exiger_au_moins_un=True):
    """Valide une liste de codes (labels optionnels).
    Retourne (codes_valides_sans_doublon, rapport)."""
    labels = labels or []
    rapport, valides = [], []
    for i, c in enumerate(codes or []):
        r = valider_paire(c, labels[i] if i < len(labels) else "")
        rapport.append(r)
        if r["code"] and r["code"] not in valides:
            valides.append(r["code"])
    if exiger_au_moins_un and not valides:
        raise HPOValidationError(
            "Aucun code HPO valide — analyse arretee. Detail : " +
            "; ".join(f"{r['code_propose']} ({r['label_propose']}) : {r['raison']}"
                      for r in rapport))
    return valides, rapport


def _nettoyer_json(texte):
    texte = (texte or "").strip()
    if "```" in texte:
        for bloc in texte.split("```"):
            bloc = bloc.strip()
            if bloc.startswith("json"):
                bloc = bloc[4:].strip()
            if bloc.startswith("{"):
                return bloc
    d, f = texte.find("{"), texte.rfind("}")
    return texte[d:f + 1] if d != -1 and f != -1 else texte


def _appel_llm(prompt):
    from outils.llm import appeler_llm
    return appeler_llm(prompt, max_tokens=2000)


def convertir_en_hpo(description_naturelle):
    """Description clinique -> (codes_valides, labels_officiels, rapport).
    Leve HPOValidationError si aucun code n'est valide."""
    prompt = f"""
Tu es un expert de l'ontologie HPO (Human Phenotype Ontology).
Convertis cette description clinique en termes HPO.
Pour chaque terme, donne le code HPO ET le libelle officiel HPO exact, en anglais.

Description : "{description_naturelle}"

Reponds UNIQUEMENT avec un JSON valide :
{{"codes_hpo": ["HP:XXXXXXX"], "labels": ["official HPO term label"]}}
"""
    texte = _appel_llm(prompt)
    if texte is None:
        raise RuntimeError("LLM indisponible — toutes les cles Groq epuisees")
    try:
        res = json.loads(_nettoyer_json(texte))
    except json.JSONDecodeError as e:
        raise HPOValidationError(f"Reponse LLM non JSON : {e}")
    codes, rapport = valider_codes_hpo(res.get("codes_hpo", []), res.get("labels", []))
    return codes, [label_officiel(c) for c in codes], rapport


if __name__ == "__main__":
    print(f"HPO {version_hpo()}")
    for c, l in [("HP:0001250", "Seizure"), ("HP:0001250", "Breast carcinoma"),
                 ("HP:9999999", "Seizure"), ("HP:0000005", "")]:
        print(valider_paire(c, l))
