# ─────────────────────────────────────────────────────
# outils/ke_verificateur.py — Self-reflective Knowledge Enrichment (SKE)
# Verifie la coherence de l'analyse LLM avec les preuves
# du candidat QUE LE LLM A CHOISI (pas d'ancrage sur Exomiser)
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────
#
# Changements v2 (18/11/2026) :
#   - Verification relative au candidat choisi par le LLM
#     (Exomiser top-1, AI-MARRVEL top-1, autre top-5, ou inconnu)
#   - Prompt rethink neutre : les deux candidats et leurs preuves,
#     plus de "gene Exomiser non contredisable"
#   - Verification "niveau de confiance" supprimee : la confiance
#     reste celle du LLM (analyse min3 non biaisee)
#   - Verification "format VARIANT_CAUSAL" ajoutee
#   - Nombre de tentatives reel retourne
#   - Rotation de cle uniquement sur 429/401/auth (pas sur 400)
# ─────────────────────────────────────────────────────

import re
from dotenv import load_dotenv

load_dotenv()

from outils.llm import appeler_llm
from outils.hpo_converter import hpo_avec_libelles


def _fmt_conf(x):
    try:
        return f"{float(x):.1f}"
    except (TypeError, ValueError):
        return "?"

CONFIANCE_RE = re.compile(r'Confi(?:ance|dence)\s*\**\s*:?\s*\**\s*(\d{1,3})\s*%', re.IGNORECASE)

# Regex partagee — accepte les genes avec tiret/point (MT-TV, NKX2-5, HLA-A)
VARIANT_CAUSAL_RE = re.compile(
    r'\*{0,2}VARIANT_CAUSAL\*{0,2}:\*{0,2}\s*chr(\w+):(\d+)\s+(\S+)>(\S+)\s*\|\s*'
    r'Gene:\s*\**\s*([A-Za-z0-9][\w\-\.]*)'
)
_GENE_SEUL_RE = re.compile(r'VARIANT_CAUSAL.*?Gene:\s*\**\s*([A-Za-z0-9][\w\-\.]*)')


def allele_court(a, max_len=15):
    """Tronque un allele long (grande delation/insertion) pour les prompts.
    Sans espace pour rester compatible avec la regex VARIANT_CAUSAL."""
    a = str(a)
    return a if len(a) <= max_len else f"{a[:10]}...[{len(a)}bp]"


def variant_court(vid):
    """Identifiant AI-MARRVEL 'chrom_pos_ref_alt' avec alleles tronques
    (un allele de plusieurs kb rendait le prompt trop gros : HTTP 413)."""
    p = str(vid).split("_")
    if len(p) >= 4:
        return "_".join(p[:2] + [allele_court(p[2]), allele_court("_".join(p[3:]))])
    return allele_court(vid, max_len=60)


def _appel_llm(prompt, max_tokens):
    return appeler_llm(prompt, max_tokens=max_tokens)


_TIRETS_UNICODE = str.maketrans({"\u2010": "-", "\u2011": "-", "\u2012": "-",
                                 "\u2013": "-", "\u2014": "-", "\u2212": "-"})


def normaliser_tirets(texte):
    """Remplace les tirets Unicode par '-' (ex. NKX6\u20112 -> NKX6-2)."""
    return texte.translate(_TIRETS_UNICODE) if texte else texte


def extraire_gene_choisi(analyse_llm):
    """Gene de la ligne VARIANT_CAUSAL (None si absente)."""
    if not analyse_llm:
        return None
    analyse_llm = normaliser_tirets(analyse_llm)
    m = VARIANT_CAUSAL_RE.search(analyse_llm) or _GENE_SEUL_RE.search(analyse_llm)
    return m.group(m.lastindex).upper() if m else None


# ══════════════════════════════════════════════════════
# PREUVES DU CANDIDAT CHOISI
# ══════════════════════════════════════════════════════

def _preuves_candidat(gene_choisi, score_exomiser, score_lirical,
                      contexte_externe, top_k, candidat_aim,
                      score_lirical_aim, contexte_externe_aim):
    """
    Retourne les preuves associees au candidat choisi par le LLM :
    dict(source, acmg, effet, lirical, clinvar) — None pour ce qui est inconnu.
    """
    exo_gene = str(score_exomiser.get("gene", "")).upper()
    aim_gene = str(candidat_aim.get("gene", "")).upper() if candidat_aim else ""

    # ACMG / effet : depuis le top-5 Exomiser si le gene y figure
    v_topk = next((v for v in (top_k or [])
                   if str(v.get("gene", "")).upper() == gene_choisi), None)
    acmg  = v_topk.get("acmg") if v_topk else None
    effet = v_topk.get("variant_effect") if v_topk else None

    if gene_choisi == exo_gene:
        return dict(source="Exomiser top-1", acmg=acmg, effet=effet,
                    lirical=score_lirical,
                    clinvar=contexte_externe.get("clinvar", {}))
    if aim_gene and gene_choisi == aim_gene:
        return dict(source="AI-MARRVEL top-1", acmg=acmg, effet=effet,
                    lirical=score_lirical_aim,
                    clinvar=(contexte_externe_aim or {}).get("clinvar", {}))
    if v_topk:
        return dict(source="Exomiser top-5", acmg=acmg, effet=effet,
                    lirical=None, clinvar=None)
    return dict(source="hors candidats", acmg=None, effet=None,
                lirical=None, clinvar=None)


# ══════════════════════════════════════════════════════
# VERIFICATION DE COHERENCE
# ══════════════════════════════════════════════════════

def verifier_analyse_llm(analyse_llm, score_exomiser, score_lirical,
                         contexte_externe, top_k=None, candidat_aim=None,
                         score_lirical_aim=None, contexte_externe_aim=None):
    alertes = []
    analyse_llm = analyse_llm or ""
    analyse_lower = analyse_llm.lower()

    # Verification 0 — Format VARIANT_CAUSAL
    gene_choisi = extraire_gene_choisi(analyse_llm)
    if not gene_choisi:
        alertes.append(
            "FORMAT : la ligne VARIANT_CAUSAL est absente ou mal formee.")
        return False, alertes

    p = _preuves_candidat(gene_choisi, score_exomiser, score_lirical,
                          contexte_externe, top_k, candidat_aim,
                          score_lirical_aim, contexte_externe_aim)

    # Verification 1 — ACMG du candidat choisi
    mention_patho = re.search(r'(?<!non )(?<!non-)pathog', analyse_lower)
    if p["acmg"] in ("LIKELY_PATHOGENIC", "PATHOGENIC") and not mention_patho:
        alertes.append(
            f"CONTRADICTION ACMG : le variant retenu ({gene_choisi}, "
            f"{p['source']}) est classe {p['acmg']} mais l'analyse ne "
            f"discute pas sa pathogenicite.")
    elif p["acmg"] in ("LIKELY_BENIGN", "BENIGN") and mention_patho:
        alertes.append(
            f"CONTRADICTION ACMG : le variant retenu ({gene_choisi}) est "
            f"classe {p['acmg']} mais l'analyse le decrit comme pathogene "
            f"sans justification.")

    # Verification 2 — Probabilite LIRICAL du candidat choisi
    lir = p["lirical"] or {}
    prob = lir.get("posttest_probability", 0) or 0
    if prob > 0.7:
        prob_pct = prob * 100
        found = any(abs(float(x) - prob_pct) <= 5
                    for x in re.findall(r'(\d+(?:\.\d+)?)\s*%', analyse_llm))
        if not found:
            found = any(m in analyse_lower for m in
                        ["p=1", "p ≈ 1", "p=0.9", "probabilite post",
                         "probabilité post", "post-test"])
        if not found:
            alertes.append(
                f"OMISSION LIRICAL : probabilite post-test de {gene_choisi} "
                f"= {prob_pct:.1f}% (LR={lir.get('composite_lr', 0):.0f}) "
                f"non discutee dans l'analyse.")

    # Verification 3 — Effet moleculaire du candidat choisi
    if p["effet"] == "FRAMESHIFT_VARIANT" and \
            ("synonyme" in analyse_lower or "synonymous" in analyse_lower):
        alertes.append("CONTRADICTION EFFET : variant FRAMESHIFT decrit comme synonyme.")
    elif p["effet"] == "SYNONYMOUS_VARIANT" and \
            ("perte de fonction" in analyse_lower or "loss of function" in analyse_lower):
        alertes.append("CONTRADICTION EFFET : variant SYNONYME decrit comme perte de fonction.")

    return len(alertes) == 0, alertes


# ══════════════════════════════════════════════════════
# RETHINK — PROMPT NEUTRE, DEUX CANDIDATS
# ══════════════════════════════════════════════════════

def _bloc_candidat(titre, gene, variant, acmg, effet, lirical, ctx, zygosite=None):
    lirical = lirical or {}
    ctx = ctx or {}
    clinvar = ctx.get("clinvar", {})
    omim = ctx.get("omim", {})
    pubmed = ctx.get("pubmed", [])
    omim_txt = str(omim.get("titre", omim.get("description", "Non disponible")))[:600]
    pubmed_txt = "\n".join(
        f"    - PMID:{a['pmid']} ({a['annee']}) : {a['titre'][:80]}" for a in pubmed
    ) if pubmed else "    Aucun article trouve"
    return f"""{titre}
- Gene                 : {gene}
- Variant              : {variant}
- Zygosite             : {zygosite or 'non disponible'}
- ACMG (Exomiser)      : {acmg or 'non disponible'}
- Effet moleculaire    : {effet or 'non disponible'}
- LIRICAL probabilite  : {(lirical.get('posttest_probability', 0) or 0)*100:.1f}%
- LIRICAL LR composite : {lirical.get('composite_lr', 'N/A')}
- LIRICAL maladie      : {lirical.get('disease_id', 'N/A')}
- ClinVar              : {clinvar.get('nb_variants_patho', '?')} variants pathogenes connus dans le gene
- OMIM                 : {omim_txt}
- PubMed :
{pubmed_txt}"""


def rethink_llm(alertes, dossier_patient, score_exomiser, score_lirical,
                contexte_externe, top_k, candidat_aim=None,
                score_lirical_aim=None, contexte_externe_aim=None,
                df_aimarrvel=None, ablation=None):
    """ablation='A' : etiquettes neutres ('variant n°1 de la liste ...') au lieu
    de 'CANDIDAT A / B', comme le prompt principal qui retire les lignes candidat."""
    corrections = "\n".join(f"  - {a}" for a in alertes)

    top_k_texte = "\n".join(
        f"  #{i+1} chr{v['chrom']}:{v['pos']} {allele_court(v['ref'])}>{allele_court(v['alt'])} | "
        f"Gene: {v['gene']} | Zygosite: {v.get('zygosity', '?')} | Score: {v.get('combined_score', '?')} | "
        f"ACMG: {v.get('acmg', '?')} | Effet: {v.get('variant_effect', '?')}"
        for i, v in enumerate(top_k or [])
    ) or "  Non disponible"

    if df_aimarrvel is not None and not df_aimarrvel.empty:
        aim_texte = "\n".join(
            f"  #{int(r['ranking'])} {variant_court(r['variant'])} | "
            f"Confiance: {r['confidence']:.1f}% | {r['status']}"
            for _, r in df_aimarrvel.head(5).iterrows()
        )
    else:
        aim_texte = "  AI-MARRVEL non disponible ou non utilise"

    exo = top_k[0] if top_k else {}
    if ablation == "A":
        titre_a = f"PREUVES — variant n°1 de la liste {dossier_patient.get('source_candidat', 'Exomiser')}"
        titre_b = "PREUVES — variant n°1 d'AI-MARRVEL"
    else:
        titre_a = f"CANDIDAT A — {dossier_patient.get('source_candidat', 'Exomiser')} (top-1)"
        titre_b = "CANDIDAT B — AI-MARRVEL top-1"
    bloc_a = _bloc_candidat(
        titre_a,
        exo.get("gene", "?"),
        f"chr{exo.get('chrom','?')}:{exo.get('pos','?')} {allele_court(exo.get('ref','?'))}>{allele_court(exo.get('alt','?'))}",
        exo.get("acmg"), exo.get("variant_effect"),
        score_lirical, contexte_externe,
        zygosite=exo.get("zygosity") or dossier_patient.get("zygosity"))

    if candidat_aim:
        aim_g = str(candidat_aim.get("gene", "?")).upper()
        v_topk = next((v for v in (top_k or [])
                       if str(v.get("gene", "")).upper() == aim_g), {})
        bloc_b = _bloc_candidat(
            titre_b,
            aim_g,
            f"chr{candidat_aim.get('chrom','?')}:{candidat_aim.get('pos','?')} "
            f"(confiance AI-MARRVEL {_fmt_conf(candidat_aim.get('confidence'))}%)",
            v_topk.get("acmg"), v_topk.get("variant_effect"),
            score_lirical_aim, contexte_externe_aim,
            zygosite=dossier_patient.get("aim_zygosity"))
    else:
        bloc_b = (f"{titre_b} : meme gene que le variant n°1 de la liste (ou non disponible)" if ablation == "A"
                  else f"{titre_b} : meme gene que le candidat A (ou non disponible)")

    sex = dossier_patient.get("sex", dossier_patient.get("sexe", "Non spécifié"))
    _src = dossier_patient.get("source_candidat", "Exomiser")
    source_liste = "Exomiser" if _src == "Exomiser" else _src

    prompt_rethink = f"""
Tu es un assistant expert en genetique medicale et maladies rares.

Ton analyse precedente presente les problemes suivants :
{corrections}

Les donnees ci-dessous sont les sorties brutes des outils. Aucun outil
n'est une verite de reference : c'est a toi de choisir le variant causal
le plus probable a partir de l'ensemble des preuves.

═══════════════════════════════════════
DOSSIER PATIENT
═══════════════════════════════════════
- Zygosite        : voir chaque candidat ci-dessous
- Age / Sexe      : {dossier_patient.get('age_patient', '?')} / {sex}
- Origine         : {dossier_patient.get('origine', '?')}
- Phenotype HPO   : {hpo_avec_libelles(dossier_patient.get('phenotype_hpo', []))}

═══════════════════════════════════════
TOP-5 CANDIDATS ({source_liste})
═══════════════════════════════════════
{top_k_texte}

═══════════════════════════════════════
TOP-5 AI-MARRVEL
═══════════════════════════════════════
{aim_texte}

═══════════════════════════════════════
PREUVES PAR CANDIDAT
═══════════════════════════════════════
{bloc_a}

{bloc_b}

Reprends ton analyse COMPLETE depuis le debut, en corrigeant les problemes
listes et en restant coherent avec les preuves du variant que tu retiens.

Reponds en 5 points :
1. Identification du variant causal le plus probable avec justification
   complete basee sur TOUS les elements.
2. Concordance entre Exomiser, AI-MARRVEL et LIRICAL
3. Ce que ClinVar et PubMed apportent comme confirmation
4. Niveau de confiance global (0-100%) avec justification detaillee
5. Recommandations cliniques

IMPORTANT — Termine OBLIGATOIREMENT ta reponse par cette ligne exacte :
VARIANT_CAUSAL: chr[CHROM]:[POS] [REF]>[ALT] | Gene: [GENE] | Confiance: [X]%

Exemple de format (valeurs fictives) : VARIANT_CAUSAL: chr7:1234567 C>T | Gene: GENE1 | Confiance: 70%
"""
    return _appel_llm(prompt_rethink, max_tokens=4000)


# ══════════════════════════════════════════════════════
# FONCTION PRINCIPALE — SKE
# ══════════════════════════════════════════════════════

def ske_verifier_et_corriger(analyse_llm, dossier_patient,
                             score_exomiser, score_lirical,
                             contexte_externe, top_k,
                             max_tentatives=3,
                             candidat_aim=None, score_lirical_aim=None,
                             contexte_externe_aim=None, df_aimarrvel=None,
                             ablation=None):
    """
    1. Verifie la coherence de l'analyse avec les preuves du candidat choisi
    2. Si incoherence → rethink avec prompt neutre (deux candidats)
    3. Maximum max_tentatives analyses evaluees
    Retourne : (analyse_finale, nb_tentatives_reel, alertes_restantes)
      nb_tentatives_reel = nombre d'analyses evaluees (1 = coherente d'emblee)
    """
    print()
    print("=" * 55)
    print("SKE — Coherence de l'analyse LLM")
    print("=" * 55)

    alertes = []
    for tentative in range(1, max_tentatives + 1):
        coherent, alertes = verifier_analyse_llm(
            analyse_llm, score_exomiser, score_lirical, contexte_externe,
            top_k=top_k, candidat_aim=candidat_aim,
            score_lirical_aim=score_lirical_aim,
            contexte_externe_aim=contexte_externe_aim)

        if coherent:
            print(f"  → Tentative {tentative} : analyse coherente ✅")
            return analyse_llm, tentative, []

        print(f"  → Tentative {tentative} : {len(alertes)} probleme(s) ⚠️")
        for a in alertes:
            print(f"    ! {a[:80]}...")

        if tentative == max_tentatives:
            break

        nouvelle = rethink_llm(
            alertes, dossier_patient, score_exomiser, score_lirical,
            contexte_externe, top_k, candidat_aim=candidat_aim,
            score_lirical_aim=score_lirical_aim,
            contexte_externe_aim=contexte_externe_aim,
            df_aimarrvel=df_aimarrvel, ablation=ablation)

        if not nouvelle:
            print("  → Rethink echoue — conservation de l'analyse precedente")
            return analyse_llm, tentative, alertes
        analyse_llm = nouvelle

    print(f"  → Maximum {max_tentatives} tentatives atteint")
    return analyse_llm, max_tentatives, alertes


# ══════════════════════════════════════════════════════
# OPTION B — EXTRACTION DE SECOURS VARIANT_CAUSAL
# ══════════════════════════════════════════════════════

def extraire_variant_causal_format(analyse_llm):
    """
    Demande au LLM de reformater SA PROPRE conclusion —
    pas de nouvel appel aux bases, juste reformatage.
    """
    prompt = f"""Voici une analyse génétique médicale :

{analyse_llm}

Sur la base de CETTE analyse uniquement, réponds UNIQUEMENT avec cette ligne :
VARIANT_CAUSAL: chr[CHROM]:[POS] [REF]>[ALT] | Gene: [GENE] | Confiance: [X]%

Exemple de format (valeurs fictives) : VARIANT_CAUSAL: chr7:1234567 C>T | Gene: GENE1 | Confiance: 70%
Ne rajoute rien d'autre."""
    rep = _appel_llm(prompt, max_tokens=1500)
    return rep.strip() if rep else None


# ══════════════════════════════════════════════════════
# TEST (hors ligne — verification uniquement)
# ══════════════════════════════════════════════════════

if __name__ == "__main__":
    exo = {"gene": "BRCA2", "acmg": "LIKELY_PATHOGENIC",
           "combined_score": 0.99, "variant_effect": "FRAMESHIFT_VARIANT"}
    topk = [{"gene": "BRCA2", "chrom": "13", "pos": "32972626", "ref": "AT",
             "alt": "A", "combined_score": 0.99, "acmg": "LIKELY_PATHOGENIC",
             "variant_effect": "FRAMESHIFT_VARIANT"},
            {"gene": "PALB2", "chrom": "16", "pos": "23614000", "ref": "C",
             "alt": "T", "combined_score": 0.80, "acmg": "UNCERTAIN_SIGNIFICANCE",
             "variant_effect": "MISSENSE_VARIANT"}]
    lir = {"posttest_probability": 0.97, "composite_lr": 289630,
           "disease_id": "OMIM:612555", "gene": "BRCA2"}
    ctx = {"clinvar": {"variant_connu": True, "nb_variants_patho": 100}}
    aim = {"gene": "PALB2", "chrom": "16", "pos": "23614000", "confidence": 60}
    lir_aim = {"posttest_probability": 0.30, "composite_lr": 12, "gene": "PALB2"}

    cas = {
        "choix Exomiser, coherent":
            "Variant pathogene, LIRICAL 97%.\nVARIANT_CAUSAL: chr13:32972626 AT>A | Gene: BRCA2 | Confiance: 90%",
        "choix Exomiser, omissions":
            "Variant non pathogène, nouveau variant.\nVARIANT_CAUSAL: chr13:32972626 AT>A | Gene: BRCA2 | Confiance: 40%",
        "choix AI-MARRVEL (ne doit PAS etre ramene vers BRCA2)":
            "PALB2 explique mieux le phenotype.\nVARIANT_CAUSAL: chr16:23614000 C>T | Gene: PALB2 | Confiance: 55%",
        "gene avec tiret":
            "VARIANT_CAUSAL: chrMT:1606 G>A | Gene: MT-TV | Confiance: 50%",
        "format absent": "Je pense que c'est BRCA2.",
    }
    for nom, txt in cas.items():
        ok, al = verifier_analyse_llm(txt, exo, lir, ctx, top_k=topk,
                                      candidat_aim=aim, score_lirical_aim=lir_aim)
        print(f"[{nom}] gene={extraire_gene_choisi(txt)} coherent={ok}")
        for a in al:
            print(f"    - {a}")
