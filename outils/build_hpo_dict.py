# ─────────────────────────────────────────────────────
# build_hpo_dict.py — Construit l'index HPO local depuis hp.json
# Version de l'ontologie FIGEE (reproductibilite) : HPO 2026-02-16
#
# Produit donnees/hpo_index.json :
#   version      : version de hp.json utilisee
#   terms        : code -> {label, exact_synonyms, obsolete, replaced_by}
#   alt_ids      : code alternatif -> code principal
#   lookup       : texte normalise (label ou synonyme EXACT) -> [codes]
#   phenotypic   : codes descendants de HP:0000118 (Phenotypic abnormality)
#
# Seuls le libelle officiel et les synonymes EXACTS sont indexes
# (pas les synonymes larges/etroits/apparentes, ni les definitions).
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import json
import os
import re
import sys

HPO_VERSION  = "2026-02-16"
HP_JSON_URL  = (f"https://github.com/obophenotype/human-phenotype-ontology/"
                f"releases/download/v{HPO_VERSION}/hp.json")
DONNEES_DIR  = os.getenv("AURORA_DONNEES_DIR", r"C:\agent_variants\donnees")
HP_JSON_PATH = os.path.join(DONNEES_DIR, "hp.json")
INDEX_OUT    = os.path.join(DONNEES_DIR, "hpo_index.json")

PHENOTYPIC_ROOT = "HP:0000118"
_URI = "http://purl.obolibrary.org/obo/HP_"
_PRED_REPLACED  = ("http://purl.obolibrary.org/obo/IAO_0100001", "term_replaced_by")
_PRED_ALT_ID    = ("http://www.geneontology.org/formats/oboInOwl#hasAlternativeId", "hasAlternativeId")


def normaliser(texte):
    """Normalisation pour la comparaison exacte : minuscules, tirets ASCII,
    espaces simples, sans ponctuation finale."""
    t = str(texte or "").lower().strip()
    t = re.sub(r"[\u2010-\u2015\u2212]", "-", t)
    t = re.sub(r"\s+", " ", t)
    return t.strip(" .;,:")


def _code(x):
    x = str(x or "").strip()
    if x.startswith(_URI):
        return "HP:" + x[len(_URI):]
    if x.startswith("HP_"):
        return "HP:" + x[3:]
    return x if x.startswith("HP:") else None


def telecharger_hp_json():
    if os.path.exists(HP_JSON_PATH):
        print("hp.json present -> utilisation locale")
        return
    import requests
    print(f"Telechargement hp.json {HPO_VERSION}...")
    r = requests.get(HP_JSON_URL, timeout=120)
    r.raise_for_status()
    with open(HP_JSON_PATH, "wb") as f:
        f.write(r.content)


def version_hp_json(data):
    g = data.get("graphs", [{}])[0]
    v = (g.get("meta", {}) or {}).get("version") or g.get("id", "")
    m = re.search(r"(\d{4}-\d{2}-\d{2})", str(v))
    return m.group(1) if m else str(v)


def construire_index(data):
    g = data["graphs"][0]
    terms, alt_ids = {}, {}

    for node in g.get("nodes", []):
        code = _code(node.get("id"))
        if not code or node.get("type", "CLASS") != "CLASS":
            continue
        meta  = node.get("meta", {}) or {}
        label = (node.get("lbl") or "").strip()
        syns  = [s.get("val", "").strip() for s in meta.get("synonyms", []) or []
                 if s.get("pred") == "hasExactSynonym" and s.get("val")]
        replaced = None
        for bpv in meta.get("basicPropertyValues", []) or []:
            pred, val = bpv.get("pred", ""), bpv.get("val", "")
            if pred in _PRED_REPLACED:
                replaced = _code(val)
            elif pred in _PRED_ALT_ID and _code(val):
                alt_ids[_code(val)] = code
        terms[code] = {
            "label":          label,
            "exact_synonyms": syns,
            "obsolete":       bool(meta.get("deprecated", False)),
            "replaced_by":    replaced,
        }

    # Descendants de Phenotypic abnormality (relations is_a)
    enfants = {}
    for e in g.get("edges", []):
        if e.get("pred") in ("is_a", "http://www.w3.org/2000/01/rdf-schema#subClassOf"):
            s, o = _code(e.get("sub")), _code(e.get("obj"))
            if s and o:
                enfants.setdefault(o, []).append(s)
    phenotypic, pile = set(), [PHENOTYPIC_ROOT]
    while pile:
        c = pile.pop()
        if c in phenotypic:
            continue
        phenotypic.add(c)
        pile.extend(enfants.get(c, []))

    # Lookup texte -> codes (termes non obsoletes uniquement)
    lookup = {}
    for code, t in terms.items():
        if t["obsolete"]:
            continue
        for txt in [t["label"]] + t["exact_synonyms"]:
            k = normaliser(txt)
            if k:
                lookup.setdefault(k, [])
                if code not in lookup[k]:
                    lookup[k].append(code)

    return {
        "version":    version_hp_json(data),
        "terms":      terms,
        "alt_ids":    alt_ids,
        "lookup":     lookup,
        "phenotypic": sorted(phenotypic),
    }


if __name__ == "__main__":
    telecharger_hp_json()
    with open(HP_JSON_PATH, encoding="utf-8") as f:
        data = json.load(f)
    index = construire_index(data)
    if index["version"] != HPO_VERSION:
        print(f"⚠️ hp.json version {index['version']} ≠ version attendue {HPO_VERSION}")
        if "--force" not in sys.argv:
            sys.exit("Arret : remplacez hp.json par la version attendue (ou --force).")
    with open(INDEX_OUT, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False)
    ambigus = sum(1 for v in index["lookup"].values() if len(v) > 1)
    print(f"✅ hpo_index.json — HPO {index['version']}")
    print(f"   {len(index['terms'])} termes | {len(index['phenotypic'])} phenotypiques | "
          f"{len(index['lookup'])} libelles/synonymes exacts | {ambigus} ambigus | "
          f"{len(index['alt_ids'])} identifiants alternatifs")
