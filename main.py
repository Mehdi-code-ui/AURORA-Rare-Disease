# ─────────────────────────────────────────────────────
# main.py — Pipeline AURORA (code de production UNIQUE)
#
# analyser_patient() est la seule implementation du pipeline.
# Elle est appelee par :
#   - lancer_pipeline() (ligne de commande, ci-dessous)
#   - app.py (interface web Flask)
#   - benchmark/run_benchmark.py (evaluation sur 300 cas)
# Le code evalue est donc exactement le code de production.
#
# Entrees : codes HPO + VCF du patient (+ sexe/age/origine optionnels).
# Aucune entree "gene suspect", "variant HGVS" ou "zygosite" : les
# candidats viennent des outils, le genotype de chaque candidat est lu
# dans le VCF.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import os
import sys
import json
import logging
import traceback
from datetime import datetime
from dotenv import load_dotenv

load_dotenv()
sys.path.insert(0, os.getenv("AGENT_DIR", os.path.dirname(os.path.abspath(__file__))))

from outils.llm              import (appeler_llm, LLM_MODEL, LLM_PARAMS,
                                     reinitialiser_empreintes, empreintes_backend,
                                     derniere_erreur as llm_derniere_erreur)
from outils.multi_variants   import analyser_top_k
from outils.lirical          import lancer_lirical
from outils.sources_externes import enrichir_contexte
from outils.ai_marrvel       import lire_resultats_aimarrvel, lancer_aimarrvel, get_top1_aimarrvel
from outils.vcf_utils        import zygosite_depuis_vcf, completer_alleles
from outils.hpo_converter    import hpo_avec_libelles
from outils.ke_verificateur  import (ske_verifier_et_corriger, extraire_variant_causal_format,
                                     extraire_gene_choisi, VARIANT_CAUSAL_RE, CONFIANCE_RE,
                                     allele_court, variant_court, normaliser_tirets)

def _decision_log(d):
    """Decision pour le log, alleles longs raccourcis (le CSV garde l'allele complet)."""
    d = dict(d)
    for k in ("ref", "alt"):
        d[k] = allele_court(d.get(k, ""))
    return d


AURORA_LOGS_DIR    = os.getenv("AURORA_LOGS_DIR",    r"C:\agent_variants\logs")
AURORA_RESULTS_DIR = os.getenv("AURORA_RESULTS_DIR", r"C:\agent_variants\resultats")

LLM_MAX_TOKENS = 4000   # gpt-oss compte son raisonnement dans max_tokens

# Configurations d'ablation
#   None : pipeline complet
#   A : dossier sans les lignes "Candidat" (le LLM doit choisir seul dans les preuves)
#   B : sans Exomiser (candidats et preuves issus d'AI-MARRVEL uniquement)
#   C : sans AI-MARRVEL (candidats et preuves issus d'Exomiser uniquement)
#   D : sans aucun outil — HPO seuls, le LLM propose un GENE (score au niveau gene)
ABLATIONS = (None, "A", "B", "C", "D")
OMIM_MAX_CHARS = 600


def _tronquer(texte, n=OMIM_MAX_CHARS):
    texte = str(texte or "")
    return texte[:n] + "...[tronqué]" if len(texte) > n else texte


def _securise(res, etiquette, fonction, *args, defaut=None, **kwargs):
    """Execute un outil ; en cas d'echec, journalise, signale dans res['erreurs']
    et retourne 'defaut' au lieu d'interrompre toute l'analyse."""
    try:
        return fonction(*args, **kwargs)
    except Exception as e:
        logging.warning(f"  {etiquette} : echec ({e}) — analyse poursuivie sans ce resultat")
        res["erreurs"].append(f"{etiquette}_erreur")
        return defaut


def _lirical_defaut(gene):
    return {"disease_id": "N/A", "posttest_probability": 0,
            "composite_lr": 0, "gene": gene, "phenotype_matches": []}


# ══════════════════════════════════════════════════
# PROMPT
# ══════════════════════════════════════════════════
def construire_prompt(dossier_patient, top_k, score_lirical, contexte_externe,
                      top1_aimarrvel, df_aimarrvel, concordance,
                      score_lirical_aim=None, contexte_externe_aim=None,
                      ablation=None):
    """Construit le prompt LLM.
    ablation=None : prompt complet
    ablation='A'  : sans les lignes 'Candidat Exomiser' / 'Candidat AI-MARRVEL' du dossier
    ablation='B'  : sans Exomiser (candidats = top-5 AI-MARRVEL)
    ablation='C'  : sans AI-MARRVEL
    (ablation 'D', HPO seuls : voir construire_prompt_hpo_seuls)
    """
    gene_display = top_k[0]['gene'] if top_k else dossier_patient.get('gene', '')

    def _gene_lirical(sl, cand):
        g = (sl or {}).get('gene')
        if not g or str(g) in ('None', 'N/A', '?'):
            return "non renseigne par LIRICAL"
        if cand and str(g).upper() == str(cand).upper():
            return f"{g} (= gene du candidat)"
        return f"{g} (different du candidat {cand})" if cand else str(g)

    top_k_texte = "\n".join([
        f"  #{i+1} chr{v['chrom']}:{v['pos']} {allele_court(v['ref'])}>{allele_court(v['alt'])} | "
        f"Gene: {v['gene']} | Zygosite: {v.get('zygosity', '?')} | Score: {v['combined_score']} | ACMG: {v['acmg']}"
        for i, v in enumerate(top_k)
    ])

    if ablation == "C":
        aim_texte = "  AI-MARRVEL non utilise (configuration d'ablation)"
        aim_note  = "AI-MARRVEL : non utilise"
    elif top1_aimarrvel and df_aimarrvel is not None and not df_aimarrvel.empty:
        aim_texte = "\n".join([
            f"  #{int(row['ranking'])} {variant_court(row['variant'])} | "
            f"Confiance: {row['confidence']:.1f}% | {row['status']}"
            for _, row in df_aimarrvel.head(5).iterrows()
        ])
        aim_note = f"Concordance Exomiser/AI-MARRVEL : {concordance}"
    else:
        aim_texte = "  AI-MARRVEL non disponible pour cette analyse"
        aim_note  = "AI-MARRVEL : non execute"

    if ablation == "C":
        lirical_aim_texte = "  AI-MARRVEL non utilise (configuration d'ablation)"
    elif score_lirical_aim and score_lirical_aim is not score_lirical:
        lirical_aim_texte = (
            f"- Maladie top      : {score_lirical_aim.get('disease_id', 'N/A')}\n"
            f"- Probabilite post : {score_lirical_aim.get('posttest_probability', 0)}\n"
            f"- LR composite     : {score_lirical_aim.get('composite_lr', 0)}\n"
            f"- Gene de la maladie top : {_gene_lirical(score_lirical_aim, dossier_patient.get('aim_gene', ''))}"
        )
    else:
        lirical_aim_texte = "  (meme candidat qu'Exomiser — voir LIRICAL ci-dessus)"

    pubmed  = contexte_externe.get('pubmed', [])
    clinvar = contexte_externe.get('clinvar', {})
    omim    = contexte_externe.get('omim', {})
    pubmed_texte = "\n".join([
        f"  - PMID:{a['pmid']} ({a['annee']}) : {a['titre'][:100]}" for a in pubmed
    ]) if pubmed else "  Aucun article trouve"
    clinvar_texte = (
        f"  Variants pathogenes connus dans {gene_display} : "
        f"{clinvar.get('nb_variants_patho', 0)}"
    )
    omim_texte = _tronquer(omim.get('titre', omim.get('description', 'Non disponible')))

    aim_gene_lit = dossier_patient.get('aim_gene', '')
    if contexte_externe_aim and aim_gene_lit:
        p_aim = contexte_externe_aim.get('pubmed', [])
        c_aim = contexte_externe_aim.get('clinvar', {})
        o_aim = contexte_externe_aim.get('omim', {})
        pubmed_aim_texte = "\n".join([
            f"  - PMID:{a['pmid']} ({a['annee']}) : {a['titre'][:100]}" for a in p_aim
        ]) if p_aim else "  Aucun article trouve"
        lit_aim_section = (
            f"\nLITTERATURE ET BASES DE DONNEES (AI-MARRVEL top-1 : {aim_gene_lit}) :\n"
            f"Articles PubMed recents :\n{pubmed_aim_texte}\n\n"
            f"ClinVar ({aim_gene_lit}) :\n"
            f"  Variants pathogenes connus dans {aim_gene_lit} : {c_aim.get('nb_variants_patho', 0)}\n\n"
            f"OMIM :\n  {_tronquer(o_aim.get('titre', o_aim.get('description', 'Non disponible')))}"
        )
    elif ablation == "C":
        lit_aim_section = ""
    else:
        lit_aim_section = (f"\nLITTERATURE AI-MARRVEL top-1 : meme gene qu'Exomiser "
                           f"({gene_display}) — voir section ci-dessus")

    if ablation == "C":
        candidat_aim_texte = "- Candidat AI-MARRVEL    : non utilise (configuration d'ablation)"
    elif aim_gene_lit:
        candidat_aim_texte = (f"- Candidat AI-MARRVEL    : {aim_gene_lit} — {dossier_patient.get('aim_variant', '')}"
                              f" | zygosite : {dossier_patient.get('aim_zygosity', '?')}")
    else:
        candidat_aim_texte = f"- Candidat AI-MARRVEL    : identique Exomiser ({gene_display})"

    source = dossier_patient.get('source_candidat', 'Exomiser')
    if source == "Exomiser":
        ligne_cand = f"- Candidat Exomiser      : {dossier_patient['gene']} — {dossier_patient['variant']}\n"
    else:
        ligne_cand = (f"- Candidat principal     : {dossier_patient['gene']} — {dossier_patient['variant']} "
                      f"[source : {source}]\n")
        candidat_aim_texte = ""
    lab_cand = "Exomiser top-1" if source == "Exomiser" else "candidat principal"
    lignes_candidats = "" if ablation == "A" else (
        ligne_cand + (f"{candidat_aim_texte}\n" if candidat_aim_texte else "")
    )
    dossier_texte = (
        "DOSSIER PATIENT :\n"
        f"{lignes_candidats}"
        f"- Zygosite ({'variant n°1 ' + source if ablation == 'A' else lab_cand}) : {dossier_patient['zygosity']}\n"
        f"- Age / Sexe             : {dossier_patient['age_patient']} / {dossier_patient.get('sex', 'UNKNOWN')}\n"
        f"- Origine                : {dossier_patient['origine']}\n"
        f"- Phenotype HPO          : {hpo_avec_libelles(dossier_patient['phenotype_hpo'])}\n"
    )

    outils_texte = f"""RESULTATS EXOMISER (Top-5) :
{top_k_texte if source == "Exomiser" else ("  Exomiser non utilise (configuration d'ablation)" if ablation == "B" else "  Exomiser : aucun resultat pour ce patient")}

RESULTATS AI-MARRVEL (Top-5) :
{aim_texte}
Note : {aim_note}

(LIRICAL classe les maladies d'apres le phenotype et le variant fourni ; la probabilite
 post-test porte sur la maladie classee en tete, pas sur le candidat lui-meme.)
RESULTATS LIRICAL (validation {lab_cand}) :
- Maladie top      : {score_lirical.get('disease_id', 'N/A')}
- Probabilite post : {score_lirical.get('posttest_probability', 0)}
- LR composite     : {score_lirical.get('composite_lr', 0)}
- Gene de la maladie top : {_gene_lirical(score_lirical, dossier_patient.get('gene', ''))}

RESULTATS LIRICAL (validation AI-MARRVEL top-1) :
{lirical_aim_texte}

LITTERATURE ET BASES DE DONNEES ({lab_cand} : {gene_display}) :
Articles PubMed recents :
{pubmed_texte}

ClinVar :
{clinvar_texte}

OMIM {score_lirical.get('disease_id', 'N/A')} :
  {omim_texte}
{lit_aim_section}
"""

    return f"""
Tu es un assistant expert en genetique medicale et maladies rares.
Tu recois les resultats complets de l'analyse d'un patient.

{dossier_texte}
{outils_texte}
Reponds en 5 points :
1. Identification du variant causal le plus probable avec justification
   complete basee sur TOUS les elements.
2. Concordance entre Exomiser, AI-MARRVEL et LIRICAL
3. Ce que ClinVar et PubMed apportent comme confirmation
4. Niveau de confiance global (0-100%) avec justification detaillee
5. Recommandations cliniques

Apres tes 5 points, indique obligatoirement :
VARIANT_CAUSAL: chr[CHROM]:[POS] [REF]>[ALT] | Gene: [GENE] | Confiance: [X]%

Exemple de format (valeurs fictives) : VARIANT_CAUSAL: chr7:1234567 C>T | Gene: GENE1 | Confiance: 70%
"""


def construire_prompt_hpo_seuls(codes_hpo, sex, age, origine):
    """Configuration D : aucun outil. Le LLM ne voit ni VCF ni candidat ;
    il ne peut proposer qu'un gene."""
    return f"""
Tu es un assistant expert en genetique medicale et maladies rares.
Tu ne disposes QUE du phenotype du patient (aucun resultat de sequencage).

DOSSIER PATIENT :
- Age / Sexe    : {age or 'Non renseigne'} / {sex or 'UNKNOWN'}
- Origine       : {origine or 'Non renseigne'}
- Phenotype HPO : {hpo_avec_libelles(codes_hpo)}

Reponds en 3 points :
1. Diagnostic(s) differentiel(s) le(s) plus probable(s) avec justification
2. Gene le plus probablement en cause
3. Niveau de confiance global (0-100%)

Termine OBLIGATOIREMENT par cette ligne exacte :
GENE_CAUSAL: [GENE] | Confiance: [X]%

Exemple de format (valeurs fictives) : GENE_CAUSAL: GENE1 | Confiance: 70%
"""


# ══════════════════════════════════════════════════
# PIPELINE — implementation unique
# ══════════════════════════════════════════════════
def analyser_patient(codes_hpo, vcf_path, run_id, sex="UNKNOWN", age="", origine="",
                     ablation=None, lancer_aimarrvel_si_absent=True, progression=None):
    """
    Pipeline AURORA complet sur un patient.

    codes_hpo : codes HPO DEJA valides (voir outils/hpo_converter.valider_codes_hpo)
    vcf_path  : VCF du patient
    run_id    : identifiant (sert a retrouver les resultats AI-MARRVEL)
    ablation  : None | 'A' | 'B' | 'C' | 'D' (etude d'ablation, voir construire_prompt)
    progression : fonction optionnelle (pourcentage, texte) pour l'interface web

    Retourne un dict avec toutes les donnees intermediaires et la decision.
    Ne leve pas : les erreurs sont listees dans res['erreurs'].
    """
    def _etape(p, txt):
        logging.info(txt)
        if progression:
            progression(p, txt)

    reinitialiser_empreintes()
    res = {
        "run_id": run_id, "ablation": ablation, "llm_model": LLM_MODEL,
        "llm_parametres": dict(LLM_PARAMS), "llm_empreintes": [],
        "debut": datetime.now().isoformat(timespec="seconds"),
        "codes_hpo": list(codes_hpo), "sexe": sex or "UNKNOWN", "erreurs": [],
        "exomiser_vide": False, "top_k": [], "top1_aimarrvel": {},
        "concordance": "N/A", "score_lirical": None, "score_lirical_aim": None,
        "contexte_externe": None, "contexte_externe_aim": None,
        "dossier_patient": None, "prompt": "", "analyse_llm_initiale": "",
        "gene_pre_ske": "", "ske_tentatives": 0, "ske_alertes": [],
        "analyse_llm": "", "decision": None,
    }
    if ablation not in ABLATIONS:
        raise ValueError(f"Configuration d'ablation inconnue : {ablation}")
    utiliser_exomiser = ablation not in ("B", "D")
    utiliser_aim      = ablation not in ("C", "D")
    avec_preuves      = ablation != "D"   # LIRICAL, NCBI et SKE
    sans_outils       = not avec_preuves
    res["exomiser_execute"]  = utiliser_exomiser
    res["aimarrvel_execute"] = utiliser_aim

    try:
        # ── CONFIGURATION D : HPO seuls ─────────────
        if ablation == "D":
            import re as _re
            _etape(75, f"Decision LLM sur HPO seuls ({LLM_MODEL})...")
            prompt = construire_prompt_hpo_seuls(codes_hpo, sex, age, origine)
            res["prompt"] = prompt
            reponse = normaliser_tirets(appeler_llm(prompt, max_tokens=LLM_MAX_TOKENS) or "")
            if not reponse:
                res["erreurs"].append("LLM_empty")
                if llm_derniere_erreur[0]:
                    res["erreurs"].append(f"LLM_technique_{llm_derniere_erreur[0]}")
            res["analyse_llm_initiale"] = res["analyse_llm"] = reponse
            m = _re.search(r'GENE_CAUSAL\**\s*:\**\s*\**\s*([A-Za-z0-9][\w\-\.]*)', reponse)
            if m:
                c = CONFIANCE_RE.search(reponse[m.start():m.end() + 40])
                res["decision"] = {"chrom": "", "pos": "", "ref": "", "alt": "",
                                   "gene": m.group(1),
                                   "confiance": int(c.group(1)) if c else None}
                logging.info(f"  Decision (gene seul) : {res['decision']}")
            else:
                res["erreurs"].append("GENE_CAUSAL_absent")
            res["fin"] = datetime.now().isoformat(timespec="seconds")
            res["llm_empreintes"] = empreintes_backend()
            return res

        # ── EXOMISER ────────────────────────────────
        outdir_aim = os.path.join(AURORA_RESULTS_DIR, f"aimarrvel_{run_id}")
        if utiliser_exomiser:
            _etape(20, "Exomiser (VCF complet)...")
            top_k = _securise(res, "Exomiser", analyser_top_k, vcf_path, codes_hpo,
                              k=5, assembly="GRCh38", sex=sex, defaut=[]) or []
        else:
            logging.info("  Exomiser non utilise (configuration d'ablation B)")
            top_k = []

        if not top_k:
            if utiliser_exomiser:
                res["exomiser_vide"] = True
                res["erreurs"].append("Exomiser_empty_fallback")
                from outils.exomiser import statut_exomiser
                if statut_exomiser[0]:
                    res["erreurs"].append(f"Exomiser_{statut_exomiser[0]}")
                logging.warning("  Exomiser vide — top-5 AI-MARRVEL utilise comme liste de candidats")
            df_fb = (_securise(res, "AI-MARRVEL", lire_resultats_aimarrvel, outdir_aim, run_id)
                     if utiliser_aim else None)
            if df_fb is not None and not df_fb.empty:
                top_k = []
                for _, row in df_fb.head(5).iterrows():
                    p = str(row['variant']).split('_')
                    top_k.append({
                        'gene':  str(row.get('gene', 'UNKNOWN')),
                        'chrom': p[0] if len(p) > 0 else '.', 'pos': p[1] if len(p) > 1 else '.',
                        'ref':   p[2] if len(p) > 2 else '.', 'alt': p[3] if len(p) > 3 else '.',
                        'combined_score': float(row.get('confidence', 0)) / 100,
                        'variant_score': 0.0, 'acmg': 'UNKNOWN', 'variant_effect': 'UNKNOWN',
                    })
            else:
                res["erreurs"].append("Exomiser_AIMARRVEL_failed")
                top_k = [{'gene': 'UNKNOWN', 'chrom': '.', 'pos': '.', 'ref': '.', 'alt': '.',
                          'combined_score': 0.0, 'variant_score': 0.0,
                          'acmg': 'UNKNOWN', 'variant_effect': 'UNKNOWN'}]
        res["top_k"] = top_k
        cible = top_k[0]
        if utiliser_exomiser and not res["exomiser_vide"]:
            source_candidat = "Exomiser"
        elif "Exomiser_AIMARRVEL_failed" in res["erreurs"]:
            source_candidat = "aucun (aucun candidat disponible)"
        elif not utiliser_exomiser:
            source_candidat = "AI-MARRVEL (Exomiser non utilise)"
        else:
            source_candidat = "AI-MARRVEL (Exomiser sans resultat)"
        res["source_candidat"] = source_candidat

        # ── DOSSIER (candidat Exomiser top-1, genotype lu dans le VCF) ──
        dossier_patient = {
            'phenotype_hpo': list(codes_hpo),
            'variant':  f"chr{cible['chrom']}:{cible['pos']} {allele_court(cible['ref'])}>{allele_court(cible['alt'])}",
            'gene':     cible['gene'],
            'zygosity': cible.get('zygosity') or zygosite_depuis_vcf(vcf_path, cible['chrom'], cible['pos'], sex=sex),
            'age_patient': age or "Non renseigne",
            'origine':     origine or "Non renseigne",
            'sex':         sex or "UNKNOWN",
            'vcf_chrom': cible['chrom'], 'vcf_pos': cible['pos'],
            'vcf_ref':   cible['ref'],   'vcf_alt': cible['alt'],
            'assembly':  'hg38',
            'source_candidat': source_candidat,
        }

        # ── LIRICAL (candidat Exomiser) ─────────────
        _etape(35, "LIRICAL (candidat Exomiser)...")
        score_lirical = (None if sans_outils else
                         _securise(res, "LIRICAL", lancer_lirical, dossier_patient)) \
            or _lirical_defaut(cible['gene'])

        # ── NCBI (candidat Exomiser) ────────────────
        _etape(45, "PubMed / ClinVar / OMIM (candidat Exomiser)...")
        gene_connu = str(cible['gene']).upper() not in ("", "UNKNOWN", ".", "?", "NAN")
        if not gene_connu and not sans_outils:
            logging.info("  Gene du candidat inconnu — pas de recherche NCBI (eviter des resultats hors sujet)")
        contexte_externe = ({"pubmed": [], "clinvar": {}, "omim": {}} if (sans_outils or not gene_connu) else
                            _securise(res, "NCBI", enrichir_contexte, defaut={"pubmed": [], "clinvar": {}, "omim": {}},
                                              gene=cible['gene'],
                                              variant_hgvs=f"{cible['gene']} chr{cible['chrom']}:{cible['pos']}",
                                              omim_id=score_lirical.get('disease_id', 'N/A')))

        # ── AI-MARRVEL ──────────────────────────────
        if utiliser_aim:
            _etape(55, "AI-MARRVEL...")
            df_aim = _securise(res, "AI-MARRVEL", lire_resultats_aimarrvel, outdir_aim, run_id)
            if (df_aim is None or df_aim.empty) and lancer_aimarrvel_si_absent:
                df_aim = _securise(res, "AI-MARRVEL", lancer_aimarrvel,
                                   vcf_path=vcf_path, hpo_codes=codes_hpo, run_id=run_id)
            if df_aim is None or df_aim.empty:
                logging.warning("  AI-MARRVEL : aucun resultat pour ce patient")
                res["erreurs"].append("AIMARRVEL_absent")
            top1_aim = get_top1_aimarrvel(df_aim) if df_aim is not None else {}
        else:
            logging.info("  AI-MARRVEL non utilise (configuration d'ablation C)")
            df_aim, top1_aim = None, {}
        if top1_aim and str(top1_aim.get('gene', '')).upper() in ('', 'UNKNOWN'):
            for v in top_k:
                if str(v.get('chrom')) == str(top1_aim.get('chrom')) and \
                   str(v.get('pos')) == str(top1_aim.get('pos')):
                    top1_aim['gene'] = v['gene']
                    break
        res["top1_aimarrvel"] = top1_aim or {}

        concordance = 'N/A'
        if top1_aim and utiliser_exomiser and not res["exomiser_vide"]:
            concordance = ('CONCORDANCE'
                           if top1_aim['chrom'] == str(cible['chrom']) and top1_aim['pos'] == str(cible['pos'])
                           else 'DIVERGENCE')
        res["concordance"] = concordance

        # ── Candidat AI-MARRVEL (si gene different) ─
        contexte_externe_aim = None
        score_lirical_aim    = score_lirical
        candidat_aim         = None
        if top1_aim:
            aim_g, exo_g = str(top1_aim.get('gene', '')).upper(), cible['gene'].upper()
            if aim_g and aim_g != 'UNKNOWN' and aim_g != exo_g:
                candidat_aim = top1_aim
                dossier_patient['aim_gene']    = aim_g
                try:
                    _conf = f"{float(top1_aim.get('confidence')):.1f}"
                except (TypeError, ValueError):
                    _conf = "?"
                dossier_patient['aim_variant'] = (
                    f"chr{top1_aim.get('chrom','')}:{top1_aim.get('pos','')} "
                    f"{allele_court(str(top1_aim.get('ref', '?')))}>{allele_court(str(top1_aim.get('alt', '?')))} "
                    f"[confiance AI-MARRVEL {_conf}%]")
                dossier_patient['aim_zygosity'] = zygosite_depuis_vcf(
                    vcf_path, top1_aim.get('chrom', ''), top1_aim.get('pos', ''), sex=sex)
                if not sans_outils:
                    _etape(65, f"LIRICAL + PubMed / ClinVar / OMIM (candidat AI-MARRVEL {aim_g})...")
                    p = str(top1_aim.get('variant', '')).split('_')
                    aim_ref = str(top1_aim.get('ref', '.')) if top1_aim.get('ref', '.') not in ('.', '?') \
                        else (p[2] if len(p) > 2 else '.')
                    aim_alt = str(top1_aim.get('alt', '.')) if top1_aim.get('alt', '.') not in ('.', '?') \
                        else (p[3] if len(p) > 3 else '.')
                    score_lirical_aim = _securise(res, "LIRICAL", lancer_lirical, {
                        'phenotype_hpo': list(codes_hpo), 'variant': '', 'gene': '',
                        'sex': sex or 'UNKNOWN',
                        'zygosity': zygosite_depuis_vcf(vcf_path, top1_aim.get('chrom', ''), top1_aim.get('pos', ''), sex=sex),
                        'vcf_chrom': str(top1_aim.get('chrom', '')), 'vcf_pos': str(top1_aim.get('pos', '')),
                        'vcf_ref': aim_ref, 'vcf_alt': aim_alt, 'assembly': 'hg38',
                    }) or _lirical_defaut(aim_g)
                    # Meme ordre que pour le candidat principal : OMIM vient de la maladie LIRICAL
                    contexte_externe_aim = _securise(
                        res, "NCBI", enrichir_contexte, defaut={"pubmed": [], "clinvar": {}, "omim": {}},
                        gene=aim_g,
                        variant_hgvs=f"{aim_g} chr{top1_aim.get('chrom','')}:{top1_aim.get('pos','')}",
                        omim_id=score_lirical_aim.get('disease_id', 'N/A'))

        res.update(dossier_patient=dossier_patient, score_lirical=score_lirical,
                   score_lirical_aim=score_lirical_aim, contexte_externe=contexte_externe,
                   contexte_externe_aim=contexte_externe_aim)

        # ── LLM ─────────────────────────────────────
        _etape(75, f"Decision LLM ({LLM_MODEL})...")
        prompt = construire_prompt(dossier_patient, top_k, score_lirical, contexte_externe,
                                   top1_aim, df_aim, concordance,
                                   score_lirical_aim=score_lirical_aim,
                                   contexte_externe_aim=contexte_externe_aim,
                                   ablation=ablation)
        res["prompt"] = prompt
        reponse = appeler_llm(prompt, max_tokens=LLM_MAX_TOKENS) or ""
        if not reponse:
            res["erreurs"].append("LLM_empty")
            if llm_derniere_erreur[0]:
                res["erreurs"].append(f"LLM_technique_{llm_derniere_erreur[0]}")
        res["analyse_llm_initiale"] = reponse
        res["gene_pre_ske"] = extraire_gene_choisi(reponse) or ""

        # ── SKE ─────────────────────────────────────
        score_exomiser = {
            'combined_score': cible['combined_score'], 'variant_score': cible.get('variant_score', 0),
            'priority_score': 0, 'acmg': cible['acmg'], 'gene': cible['gene'],
            'top_disease': score_lirical.get('disease_id', 'N/A'),
            'variant_effect': cible.get('variant_effect', '?'),
            'top_k': top_k, 'ai_marrvel': top1_aim or {}, 'concordance': concordance,
        }
        res["score_exomiser"] = score_exomiser
        if not sans_outils:
            _etape(88, "Verification SKE...")
            reponse, nb, alertes = ske_verifier_et_corriger(
                analyse_llm=reponse, dossier_patient=dossier_patient,
                score_exomiser=score_exomiser, score_lirical=score_lirical,
                contexte_externe=contexte_externe, top_k=top_k, max_tentatives=3,
                candidat_aim=candidat_aim,
                score_lirical_aim=score_lirical_aim if candidat_aim else None,
                contexte_externe_aim=contexte_externe_aim, df_aimarrvel=df_aim,
                ablation=ablation)
            res["ske_tentatives"], res["ske_alertes"] = nb, alertes

        # ── Extraction VARIANT_CAUSAL ───────────────
        reponse = normaliser_tirets(reponse or "")
        m = VARIANT_CAUSAL_RE.search(reponse)
        if not m and reponse:
            logging.info("  VARIANT_CAUSAL absent — extraction de format (reformulation de sa propre reponse)")
            extraction = normaliser_tirets(extraire_variant_causal_format(reponse) or "")
            if VARIANT_CAUSAL_RE.search(extraction):
                reponse = reponse + "\n\n[Extraction de format]\n" + extraction
                m = VARIANT_CAUSAL_RE.search(reponse)
        res["analyse_llm"] = reponse
        if m:
            c = CONFIANCE_RE.search(reponse[m.start():m.end() + 40])
            res["decision"] = {
                "chrom": m.group(1), "pos": m.group(2), "ref": m.group(3), "alt": m.group(4),
                "gene":  m.group(5),
                "confiance": int(c.group(1)) if c else None,
            }
            ref_c, alt_c, complete = completer_alleles(vcf_path, m.group(1), m.group(2),
                                                       m.group(3), m.group(4))
            if complete:
                logging.info(f"  Alleles de la decision completes depuis le VCF du patient "
                             f"(ecrits : {m.group(3)[:25]}>{m.group(4)[:25]})")
                res["decision"]["ref"], res["decision"]["alt"] = ref_c, alt_c
                res["decision"]["alleles_completes_vcf"] = True
            res["decision"]["zygosite"] = zygosite_depuis_vcf(vcf_path, m.group(1), m.group(2),
                                                              defaut="non trouve dans le VCF", sex=sex)
            logging.info(f"  Decision : {_decision_log(res['decision'])}")
        else:
            res["erreurs"].append("VARIANT_CAUSAL_absent")
            logging.warning("  VARIANT_CAUSAL non extrait")

    except Exception as e:
        logging.error(f"ERREUR PIPELINE : {e}\n{traceback.format_exc()}")
        res["erreurs"].append(f"exception: {str(e)[:200]}")

    res["fin"] = datetime.now().isoformat(timespec="seconds")
    res["llm_empreintes"] = empreintes_backend()
    return res


# ══════════════════════════════════════════════════
# LIGNE DE COMMANDE — dossier JSON + VCF
# ══════════════════════════════════════════════════
_LOG_CONFIGURE = [False]
_LOG_FICHIER   = [None]


def configurer_logs(fichier=None):
    """Ajoute un fichier de log d'execution (cree a coup sur, meme si le logging
    est deja configure ailleurs, ex. par Flask ou le benchmark)."""
    if _LOG_CONFIGURE[0]:
        return _LOG_FICHIER[0]
    os.makedirs(AURORA_LOGS_DIR, exist_ok=True)
    fichier = fichier or os.path.join(AURORA_LOGS_DIR,
                                      f"agent_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log")
    racine = logging.getLogger()
    racine.setLevel(logging.INFO)
    fh = logging.FileHandler(fichier, encoding="utf-8")
    fh.setFormatter(logging.Formatter("[%(asctime)s] %(levelname)s — %(message)s", "%Y-%m-%d %H:%M:%S"))
    racine.addHandler(fh)
    if not any(type(h) is logging.StreamHandler for h in racine.handlers):
        console = logging.StreamHandler()
        console.setFormatter(logging.Formatter("[%(asctime)s] %(message)s", "%H:%M:%S"))
        racine.addHandler(console)
    _LOG_CONFIGURE[0] = True
    _LOG_FICHIER[0] = fichier
    return fichier


def preparer_hpo(dossier):
    """Codes HPO du dossier (valides) ou conversion du texte libre.
    Retourne (codes, rapport). Leve HPOValidationError si aucun code valide."""
    from outils.hpo_converter import valider_codes_hpo, convertir_en_hpo
    if dossier.get("phenotype_hpo"):
        return valider_codes_hpo(dossier["phenotype_hpo"])
    codes, _, rapport = convertir_en_hpo(dossier.get("phenotype_description", ""))
    return codes, rapport


def lancer_pipeline(dossier, vcf_path, progression=None):
    """Point d'entree clinique : dossier JSON + VCF -> analyse + rapports."""
    from outils.hpo_converter import HPOValidationError, version_hpo
    from outils.sauvegarder   import sauvegarder_tout
    log_file = configurer_logs()

    for champ in ("gene", "variant_hgvs", "zygosity"):
        if dossier.get(champ):
            logging.warning(f"Champ '{champ}' du dossier ignore : les candidats et le genotype "
                            f"viennent des outils et du VCF")

    import re as _re
    run_id = _re.sub(r"[^A-Za-z0-9_.-]", "_",
                     dossier.get("nom", "").strip() or os.path.splitext(os.path.basename(vcf_path))[0])
    logging.info("=" * 60)
    logging.info(f"AURORA — analyse {run_id}")

    sortie = {"run_id": run_id, "json_path": "", "pdf_path": "", "erreur": "",
              "resultat": None, "rapport_hpo": []}
    try:
        if progression:
            progression(10, "Validation des codes HPO...")
        codes_hpo, rapport_hpo = preparer_hpo(dossier)
        sortie["rapport_hpo"] = rapport_hpo
        for r in rapport_hpo:
            if r["statut"] != "accepte":
                logging.warning(f"  HPO {r['code_propose']} ({r.get('label_propose','')}) : "
                                f"{r['statut']} — {r['raison']}")
        logging.info(f"  HPO {version_hpo()} — codes retenus : {codes_hpo}")
    except HPOValidationError as e:
        logging.error(str(e))
        sortie["erreur"] = str(e)
        return sortie

    res = analyser_patient(codes_hpo, vcf_path, run_id,
                           sex=dossier.get("sex", "UNKNOWN"), age=dossier.get("age", ""),
                           origine=dossier.get("origine", ""), progression=progression)
    res["rapport_hpo"] = sortie["rapport_hpo"]
    sortie["resultat"] = res
    if res["erreurs"]:
        sortie["erreur"] = "; ".join(res["erreurs"])

    try:
        if progression:
            progression(95, "Rapports JSON + PDF...")
        sortie["json_path"], sortie["pdf_path"] = sauvegarder_tout(res, log_file=log_file)
    except Exception as e:
        logging.error(f"Sauvegarde impossible : {e}")
        sortie["erreur"] = (sortie["erreur"] + "; " if sortie["erreur"] else "") + f"sauvegarde: {e}"

    logging.info(f"FIN — decision : {res['decision']}")
    return sortie


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="AURORA — priorisation de variants (maladies rares)")
    parser.add_argument("--dossier", required=True, help="Dossier clinique patient (JSON)")
    parser.add_argument("--vcf",     required=True, help="VCF patient (GRCh38)")
    args = parser.parse_args()
    for chemin in (args.dossier, args.vcf):
        if not os.path.exists(chemin):
            sys.exit(f"❌ Fichier introuvable : {chemin}")
    with open(args.dossier, encoding="utf-8") as f:
        dossier = json.load(f)
    s = lancer_pipeline(dossier, args.vcf)
    sys.exit(1 if s["erreur"] and not (s["resultat"] or {}).get("decision") else 0)
