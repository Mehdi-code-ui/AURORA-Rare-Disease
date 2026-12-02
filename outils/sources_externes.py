# ─────────────────────────────────────────────────────
# outils/sources_externes.py
# Consultation PubMed + ClinVar + OMIM
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import requests
import json
import time
import re
import os
from dotenv import load_dotenv

load_dotenv()

# ── Clé API NCBI depuis .env ───────────────────────────
NCBI_API_KEY = os.getenv("NCBI_API_KEY", "")


def _get(url, params, timeout=10):
    """
    Wrapper GET avec vérification status HTTP.
    Ajoute automatiquement la clé NCBI si disponible.
    Retourne None si erreur.
    """
    if NCBI_API_KEY:
        params["api_key"] = NCBI_API_KEY
    try:
        response = requests.get(url, params=params, timeout=timeout)
        if response.status_code != 200:
            print(f"    [HTTP] Erreur {response.status_code} — {url}")
            return None
        return response.json()
    except requests.exceptions.Timeout:
        print(f"    [HTTP] Timeout — {url}")
        return None
    except Exception as e:
        print(f"    [HTTP] Erreur : {e}")
        return None


# ══════════════════════════════════════════════════════
# PUBMED — Articles scientifiques sur le variant
# ══════════════════════════════════════════════════════

def chercher_pubmed(gene, variant_hgvs, max_articles=3):
    """
    Cherche les articles PubMed sur un variant spécifique.
    Retourne les titres et PMIDs des articles trouvés.
    """
    try:
        url_search = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

        # Étape 1 — Chercher les IDs
        params = {
            "db":      "pubmed",
            "term":    f"{gene} {variant_hgvs} pathogenic variant",
            "retmax":  max_articles,
            "retmode": "json"
        }
        data = _get(url_search, params)
        ids = (data or {}).get("esearchresult", {}).get("idlist", [])

        if not ids:
            params["term"] = f"{gene} pathogenic variant"
            data = _get(url_search, params)
            ids = (data or {}).get("esearchresult", {}).get("idlist", [])

        if not ids:
            return []

        # Étape 2 — Récupérer les titres
        time.sleep(0.5)
        url_fetch = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        params_fetch = {
            "db":      "pubmed",
            "id":      ",".join(ids),
            "retmode": "json"
        }
        data2 = _get(url_fetch, params_fetch)
        result = (data2 or {}).get("result", {})

        articles = []
        for pmid in ids:
            if pmid in result:
                article = result[pmid]
                articles.append({
                    "pmid":    pmid,
                    "titre":   article.get("title", ""),
                    "journal": article.get("fulljournalname", ""),
                    "annee":   article.get("pubdate", "")[:4],
                    "auteurs": article.get("sortfirstauthor", ""),
                })

        return articles

    except Exception as e:
        print(f"    [PubMed] Erreur : {e}")
        return []


# ══════════════════════════════════════════════════════
# CLINVAR — Classifications de variants connus
# ══════════════════════════════════════════════════════

def chercher_clinvar(gene, variant_hgvs=""):
    """
    Nombre de variants pathogenes ou probablement pathogenes connus dans
    ClinVar pour un gene (recherche par champ [gene]).
    La recherche du variant precis a ete retiree : faite en texte libre
    ("GENE chrN:pos"), elle ne trouvait presque jamais le variant et le prompt
    affirmait alors a tort "nouveau variant". variant_hgvs est ignore.
    """
    try:
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        params = {
            "db":      "clinvar",
            "term":    f"{gene}[gene] AND (pathogenic[clinical_significance] "
                       f"OR likely_pathogenic[clinical_significance])",
            "retmax":  5,
            "retmode": "json"
        }
        data = _get(url, params)
        result = (data or {}).get("esearchresult", {})
        return {
            "gene":              gene,
            "nb_variants_patho": int(result.get("count", 0)),
            "ids_exemples":      result.get("idlist", [])[:3],
        }
    except Exception as e:
        print(f"    [ClinVar] Erreur : {e}")
        return {"gene": gene, "nb_variants_patho": 0}


# ══════════════════════════════════════════════════════
# OMIM — Description officielle de la maladie
# ══════════════════════════════════════════════════════

def chercher_omim(omim_id, gene=""):
    """
    Récupère la description officielle d'une maladie OMIM.
    """
    try:
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        omim_clean = omim_id.replace("OMIM:", "").strip()

        par_gene = omim_id in ("N/A", "", None) or not omim_clean
        params = {
            "db":      "omim",
            "term":    gene if par_gene else omim_clean,
            "retmax":  5 if par_gene else 1,
            "retmode": "json"
        }
        data = _get(url, params)
        ids = (data or {}).get("esearchresult", {}).get("idlist", [])

        if not ids:
            return {"omim_id": omim_id, "description": "Non trouvé"}

        time.sleep(0.3)
        url2 = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        params2 = {"db": "omim", "id": ",".join(ids), "retmode": "json"}
        data2 = _get(url2, params2)
        result = (data2 or {}).get("result", {})

        for i in ids:
            entry = result.get(i)
            if not entry:
                continue
            titre = entry.get("title", "")
            # Recherche par gene (texte libre) : n'accepter qu'une fiche dont le titre
            # porte ce symbole (sinon une fiche qui le cite seulement, ex. CTCF pour ZFX)
            if par_gene and not re.search(rf"(^|[^A-Z0-9]){re.escape(str(gene).upper())}([^A-Z0-9]|$)",
                                          titre.upper()):
                continue
            return {"omim_id": omim_id if not par_gene else f"OMIM:{i}",
                    "titre": titre, "description": titre or "Non disponible"}

        return {"omim_id": omim_id, "description": "Non trouvé"}

    except Exception as e:
        print(f"    [OMIM] Erreur : {e}")
        return {"omim_id": omim_id, "description": "Erreur API"}


# ══════════════════════════════════════════════════════
# FONCTION PRINCIPALE — Enrichissement complet
# ══════════════════════════════════════════════════════

def enrichir_contexte(gene, variant_hgvs, omim_id):
    """
    Consulte PubMed + ClinVar + OMIM et retourne
    un contexte enrichi pour le prompt LLM.
    """
    print("  → Consultation PubMed...", end=" ")
    articles = chercher_pubmed(gene, variant_hgvs)
    print(f"{len(articles)} articles trouvés ✅")

    print("  → Consultation ClinVar...", end=" ")
    clinvar = chercher_clinvar(gene, variant_hgvs)
    print(f"{clinvar['nb_variants_patho']} variants pathogènes connus ✅")

    print("  → Consultation OMIM...", end=" ")
    omim = chercher_omim(omim_id, gene)
    print(f"{omim.get('titre', 'N/A')[:50]} ✅")

    return {
        "pubmed":  articles,
        "clinvar": clinvar,
        "omim":    omim,
    }


if __name__ == "__main__":
    print("Test enrichissement contextuel\n")
    contexte = enrichir_contexte(
        gene="BRCA2",
        variant_hgvs="BRCA2 c.9981del",
        omim_id="OMIM:612555"
    )

    print("\n=== PubMed ===")
    for a in contexte["pubmed"]:
        print(f"  PMID:{a['pmid']} ({a['annee']}) {a['titre'][:80]}")

    print("\n=== ClinVar ===")
    print(f"  Variants pathogènes BRCA2 : {contexte['clinvar']['nb_variants_patho']}")
    print(f"  Classification : {contexte['clinvar']['classification']}")

    print("\n=== OMIM ===")
    print(f"  {contexte['omim']}")