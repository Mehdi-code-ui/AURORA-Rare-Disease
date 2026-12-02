# ─────────────────────────────────────────────────────
# outils/sauvegarder.py — Rapport PDF + journal d'audit JSON
#
# Le JSON d'audit enregistre TOUT ce qui a conduit a la decision :
# versions (outils, donnees, ontologie HPO, modele LLM), entrees validees
# (rapport HPO), candidats et preuves de chaque outil, prompt exact envoye
# au LLM, reponses avant/apres la verification SKE, alertes, decision et
# erreurs. Un relecteur peut ainsi retracer chaque etape.
# Le PDF est le rapport lisible pour le clinicien.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import json
import os
import re
import unicodedata
from datetime import datetime
from dotenv import load_dotenv
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.colors import HexColor, white
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, HRFlowable
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY

load_dotenv()

RESULTATS_DIR = os.getenv("AURORA_RESULTS_DIR", r"C:\agent_variants\resultats")
AURORA_VERSION = "2.0"


# ══════════════════════════════════════════════════
# VERSIONS (lues dans la configuration, pas ecrites a la main)
# ══════════════════════════════════════════════════
def _version_dans(chemin, motif=r"(\d+\.\d+\.\d+)"):
    m = re.search(motif, str(chemin or ""))
    return m.group(1) if m else "non determinee"


def versions_outils():
    from outils.exomiser import EXOMISER_JAR
    from outils.lirical  import LIRICAL_JAR, EXOMISER_HG38
    from outils.llm      import LLM_MODEL, LLM_PARAMS
    try:
        from outils.hpo_converter import version_hpo
        hpo = version_hpo()
    except Exception:
        hpo = "non determinee"
    return {
        "aurora":            AURORA_VERSION,
        "exomiser":          _version_dans(EXOMISER_JAR),
        "exomiser_donnees":  _version_dans(EXOMISER_HG38, r"(\d{4})_hg"),
        "lirical":           _version_dans(LIRICAL_JAR),
        "ai_marrvel":        os.getenv("AIMARRVEL_VERSION", "non renseignee (.env AIMARRVEL_VERSION)"),
        "ontologie_hpo":     hpo,
        "llm":               (f"{LLM_MODEL} (Groq) — temperature {LLM_PARAMS['temperature']}, "
                              f"top_p {LLM_PARAMS['top_p']}, reasoning_effort {LLM_PARAMS['reasoning_effort']}"),
        "sources_externes":  "NCBI E-utilities (PubMed, ClinVar, OMIM) — interrogees en temps reel",
    }


def _nom_sur(texte):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", str(texte or "patient"))[:60]


# ══════════════════════════════════════════════════
# JOURNAL D'AUDIT JSON
# ══════════════════════════════════════════════════
def sauvegarder_json(res, chemin, log_file=None):
    d = res.get("dossier_patient") or {}
    # Quand Exomiser n'a rien retenu (ou n'est pas utilise), top_k contient la liste de
    # repli AI-MARRVEL : elle est enregistree sous son vrai nom, pas comme top 5 Exomiser.
    exo_ok = res.get("exomiser_execute") is not False and not res.get("exomiser_vide")
    audit = {
        "metadata": {
            "date_rapport":  datetime.now().isoformat(timespec="seconds"),
            "debut_analyse": res.get("debut"), "fin_analyse": res.get("fin"),
            "run_id":        res.get("run_id"),
            "configuration": res.get("ablation") or "complete",
            "versions":      versions_outils(),
            "journal_execution": log_file,
            "usage":         "Recherche uniquement — ne remplace pas un avis medical",
        },
        "entrees": {
            "codes_hpo_retenus": res.get("codes_hpo"),
            "sexe":              res.get("sexe") or d.get("sex"),
            "age": d.get("age_patient"), "origine": d.get("origine"),
            "validation_hpo":    res.get("rapport_hpo", []),
        },
        "candidats": {
            "source_candidat_principal": res.get("source_candidat"),
            "exomiser_execute":  res.get("exomiser_execute"),
            "exomiser_vide":     bool(res.get("exomiser_vide")),
            "exomiser_top5":     res.get("top_k") if exo_ok else [],
            "liste_repli_aimarrvel_top5": None if exo_ok else res.get("top_k"),
            "aimarrvel_execute": res.get("aimarrvel_execute"),
            "aimarrvel_top1":    res.get("top1_aimarrvel"),
            "concordance_exomiser_aimarrvel": res.get("concordance"),
            "genotype_candidat_principal": d.get("zygosity"),
            "note_acmg": "Classification ACMG extraite de la sortie Exomiser (non recalculee par AURORA)",
        },
        "preuves": {
            "lirical_candidat_principal": res.get("score_lirical"),
            "lirical_candidat_aimarrvel": res.get("score_lirical_aim"),
            "ncbi_candidat_principal":    res.get("contexte_externe"),
            "ncbi_candidat_aimarrvel":    res.get("contexte_externe_aim"),
        },
        "llm": {
            "modele":              res.get("llm_model"),
            "parametres":          res.get("llm_parametres"),
            "empreintes_backend":  res.get("llm_empreintes"),
            "prompt":              res.get("prompt"),
            "reponse_initiale":    res.get("analyse_llm_initiale"),
            "gene_avant_ske":      res.get("gene_pre_ske"),
            "ske_tentatives":      res.get("ske_tentatives"),
            "ske_alertes":         res.get("ske_alertes"),
            "reponse_finale":      res.get("analyse_llm"),
        },
        "decision": res.get("decision"),
        "erreurs":  res.get("erreurs", []),
    }
    with open(chemin, "w", encoding="utf-8") as f:
        json.dump(audit, f, ensure_ascii=False, indent=2, default=str)
    print(f"  → Journal d'audit JSON : {chemin} ✅")
    return chemin


# ══════════════════════════════════════════════════
# RAPPORT PDF
# ══════════════════════════════════════════════════
_EXPOSANTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
_REMPLACEMENTS = {"≥": ">=", "≤": "<=", "→": "->", "←": "<-", "≈": "~", "−": "-",
                  "‑": "-", "‐": "-", "\u200b": "", "\u00a0": " ", "\u202f": " "}


def _x(texte):
    """Echappe le texte pour ReportLab et le rend affichable en Helvetica :
    exposants Unicode -> <super>, symboles absents de la police -> equivalent ASCII."""
    texte = "" if texte is None else str(texte)
    for a, b in _REMPLACEMENTS.items():
        texte = texte.replace(a, b)
    texte = texte.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    texte = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+",
                   lambda m: "<super>" + m.group(0).translate(_EXPOSANTS) + "</super>", texte)
    # pictogrammes (emoji, coches) supprimes ; autres caracteres hors police -> "?"
    return "".join(c if _encodable(c) else ("" if unicodedata.category(c) == "So" else "?") for c in texte)


def _encodable(c):
    try:
        c.encode("cp1252")
        return True
    except UnicodeEncodeError:
        return False


def _nombre(x, chiffres=3):
    """Nombre lisible : 0.9987 ; 1.23 x 10^30 pour les grandes valeurs."""
    try:
        f = float(x)
    except (TypeError, ValueError):
        return "-" if x in (None, "") else str(x)
    if f != 0 and (abs(f) >= 1e4 or abs(f) < 1e-3):
        m, e = f"{f:.{chiffres - 1}e}".split("e")
        return f"{m} × 10<super>{int(e)}</super>"
    return f"{f:.{chiffres + 1}g}"


def sauvegarder_pdf(res, chemin):
    PURPLE, PURPLE_DARK, PURPLE_LIGHT = HexColor("#534AB7"), HexColor("#3C3489"), HexColor("#EEEDFE")
    TEAL, TEAL_LIGHT   = HexColor("#0F6E56"), HexColor("#E1F5EE")
    AMBER, AMBER_LIGHT = HexColor("#854F0B"), HexColor("#FAEEDA")
    RED, RED_LIGHT     = HexColor("#8A1C1C"), HexColor("#FBE9E9")
    GRAY_LIGHT, GRAY_TEXT, GRAY_BORDER = HexColor("#F1EFE8"), HexColor("#5F5E5A"), HexColor("#B4B2A9")
    TEXT = HexColor("#2C2C2A")
    W, _ = A4
    styles = getSampleStyleSheet()
    _n = [0]

    def ms(**kw):
        _n[0] += 1
        return ParagraphStyle(f"s{_n[0]}", parent=styles["Normal"], **kw)

    corps = ms(fontSize=9.5, textColor=TEXT, leading=13)
    petit = ms(fontSize=8.5, textColor=GRAY_TEXT, leading=11)
    tete  = ms(fontSize=9, textColor=GRAY_TEXT, fontName="Helvetica-Bold", leading=12)

    def sp(h=0.3):
        return Spacer(1, h * cm)

    def section(texte, couleur=PURPLE):
        t = Table([[Paragraph(_x(texte), ms(fontSize=12, textColor=white, fontName="Helvetica-Bold", leading=16))]],
                  colWidths=[16 * cm])
        t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), couleur),
                               ("TOPPADDING", (0, 0), (-1, -1), 7), ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
                               ("LEFTPADDING", (0, 0), (-1, -1), 12)]))
        return t

    def tableau(lignes, largeurs, entete=True):
        data = [[Paragraph(_x(c), tete if (entete and i == 0) else corps) for c in l]
                for i, l in enumerate(lignes)]
        t = Table(data, colWidths=[w * cm for w in largeurs], repeatRows=1 if entete else 0)
        st = [("GRID", (0, 0), (-1, -1), 0.3, GRAY_BORDER), ("VALIGN", (0, 0), (-1, -1), "TOP"),
              ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]
        if entete:
            st.append(("BACKGROUND", (0, 0), (-1, 0), GRAY_LIGHT))
        t.setStyle(TableStyle(st))
        return t

    def encadre(texte, fond, couleur):
        t = Table([[Paragraph(_x(texte), ms(fontSize=9.5, textColor=couleur, leading=13))]], colWidths=[16 * cm])
        t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), fond), ("BOX", (0, 0), (-1, -1), 0.5, couleur),
                               ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                               ("LEFTPADDING", (0, 0), (-1, -1), 9)]))
        return t

    v   = versions_outils()
    d   = res.get("decision") or {}
    dp  = res.get("dossier_patient") or {}
    story = []

    # En-tete
    h = Table([
        [Paragraph("RAPPORT D'ANALYSE GÉNÉTIQUE — AURORA", ms(fontSize=16, textColor=white, fontName="Helvetica-Bold",
                                                         leading=21, alignment=TA_CENTER))],
        [Paragraph(_x(f"Analyse {res.get('run_id')} — {datetime.now().strftime('%d/%m/%Y %H:%M')}"
                      + (f" — configuration d'ablation {res['ablation']}" if res.get("ablation") else "")),
                   ms(fontSize=9.5, textColor=HexColor("#CECBF6"), leading=13, alignment=TA_CENTER))],
        [Paragraph(_x(f"Exomiser {v['exomiser']} (données {v['exomiser_donnees']}) | LIRICAL {v['lirical']} | "
                      f"AI-MARRVEL {v['ai_marrvel']} | HPO {v['ontologie_hpo']} | LLM {v['llm']}"),
                   ms(fontSize=8, textColor=HexColor("#AFA9EC"), leading=11, alignment=TA_CENTER))],
    ], colWidths=[16 * cm])
    h.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), PURPLE_DARK),
                           ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]))
    story += [h, sp(0.4)]

    # 1. Variant retenu
    story += [section("1. Variant retenu par l'agent"), sp(0.2)]
    if d.get("gene"):
        var = (f"chr{d['chrom']}:{d['pos']} {d['ref']}>{d['alt']}" if d.get("chrom")
               else "non applicable (configuration sans variants)")
        story.append(tableau([["Gène", "Variant (GRCh38)", "Génotype (VCF)", "Confiance du LLM"],
                              [d["gene"], var, d.get("zygosite", "-"),
                               f"{d['confiance']} %" if d.get("confiance") is not None else "-"]],
                             [3, 6, 3.5, 3.5]))
        story.append(sp(0.15))
        story.append(Paragraph(_x("La confiance est l'estimation donnée par le LLM ; elle n'est pas une "
                                  "probabilité calibrée."), petit))
    else:
        story.append(encadre("Aucune décision n'a pu être produite pour cette analyse "
                             "(voir section « Avertissements »).", RED_LIGHT, RED))
    story.append(sp(0.3))

    # 2. Phenotype
    story += [section("2. Phénotype (HPO, ontologie " + str(v["ontologie_hpo"]) + ")", TEAL), sp(0.2)]
    try:
        from outils.hpo_converter import label_officiel
    except Exception:
        def label_officiel(c): return ""
    lignes = [["Code", "Libellé officiel"]] + [[c, label_officiel(c) or ""] for c in res.get("codes_hpo", [])]
    story.append(tableau(lignes, [3, 13]))
    modifs = [r for r in res.get("rapport_hpo", []) if r.get("statut") != "accepte"]
    if modifs:
        story.append(sp(0.15))
        story.append(tableau([["Entrée", "Statut", "Détail"]] +
                             [[f"{r.get('code_propose')} {r.get('label_propose') or ''}".strip(),
                               r.get("statut"), r.get("raison")] for r in modifs], [4.5, 2.5, 9]))
    story.append(sp(0.3))

    # 3. Candidats des outils
    story += [section("3. Candidats proposés par les outils", TEAL), sp(0.2)]
    top_k = res.get("top_k") or []
    if res.get("exomiser_execute") is False:
        story.append(Paragraph("Exomiser non utilisé (configuration d'ablation).", corps))
    elif res.get("exomiser_vide"):
        story.append(Paragraph("Exomiser : aucun variant retenu après filtres pour ce patient.", corps))
        if top_k and top_k[0].get("gene") != "UNKNOWN":
            story.append(sp(0.15))
            story.append(Paragraph("<b>AI-MARRVEL — liste de candidats de repli (top 5)</b>, utilisée "
                                   "à la place d'Exomiser", corps))
            story.append(tableau([["#", "Gène", "Variant", "Confiance AI-MARRVEL"]] +
                                 [[str(i + 1), x.get("gene"), f"chr{x.get('chrom')}:{x.get('pos')} "
                                   f"{str(x.get('ref'))[:12]}>{str(x.get('alt'))[:12]}",
                                   f"{float(x.get('combined_score') or 0) * 100:.1f} %"]
                                  for i, x in enumerate(top_k)], [0.6, 2.4, 8.5, 4.5]))
    else:
        story.append(Paragraph("<b>Exomiser — top 5</b> (classification ACMG issue d'Exomiser)", corps))
        story.append(tableau([["#", "Gène", "Variant", "Score", "ACMG", "Génotype"]] +
                             [[str(i + 1), x.get("gene"), f"chr{x.get('chrom')}:{x.get('pos')} "
                               f"{str(x.get('ref'))[:12]}>{str(x.get('alt'))[:12]}",
                               _nombre(x.get("combined_score"), 2), str(x.get("acmg")).replace("_", " "), str(x.get("zygosity", "-"))]
                              for i, x in enumerate(top_k)], [0.6, 2.0, 4.3, 1.5, 4.4, 3.2]))
    story.append(sp(0.15))
    aim = res.get("top1_aimarrvel") or {}
    exo_ok = res.get("exomiser_execute") is not False and not res.get("exomiser_vide")
    if res.get("aimarrvel_execute") is False:
        story.append(Paragraph("AI-MARRVEL non utilisé (configuration d'ablation).", corps))
    elif aim:
        try:
            conf_aim = f"{float(aim.get('confidence')):.1f}"
        except (TypeError, ValueError):
            conf_aim = str(aim.get("confidence"))
        story.append(Paragraph(_x(f"<b>AI-MARRVEL — top 1</b> : {aim.get('gene')} "
                                  f"chr{aim.get('chrom')}:{aim.get('pos')} (confiance {conf_aim} %, "
                                  f"{aim.get('status')}) — concordance avec Exomiser : "
                                  f"{res.get('concordance') if exo_ok else 'sans objet (Exomiser sans résultat)'}")
                               .replace("&lt;b&gt;", "<b>").replace("&lt;/b&gt;", "</b>"), corps))
    else:
        story.append(Paragraph("AI-MARRVEL : résultats non disponibles.", corps))
    story.append(sp(0.3))

    # 4. Preuves LIRICAL
    story += [section("4. Validation phénotypique LIRICAL", AMBER), sp(0.2)]
    sl, sla = res.get("score_lirical") or {}, res.get("score_lirical_aim") or {}
    src = str(res.get("source_candidat") or "-")
    src_court = "Exomiser" if src == "Exomiser" else ("AI-MARRVEL, repli" if src.startswith("AI-MARRVEL") else src)

    def cellule(t):
        return Paragraph(t, corps)

    lig = [[Paragraph(c, tete) for c in ["Candidat", "Maladie", "Probabilité post-test", "LR composite"]],
           [cellule(_x(f"{dp.get('gene', '-')} ({src_court})")), cellule(_x(sl.get("disease_id", "-"))),
            cellule(_nombre(sl.get("posttest_probability"))), cellule(_nombre(sl.get("composite_lr")))]]
    if dp.get("aim_gene") and sla and sla is not sl and dp.get("aim_gene") != dp.get("gene"):
        lig.append([cellule(_x(f"{dp['aim_gene']} (AI-MARRVEL)")), cellule(_x(sla.get("disease_id", "-"))),
                    cellule(_nombre(sla.get("posttest_probability"))), cellule(_nombre(sla.get("composite_lr")))])
    t4 = Table(lig, colWidths=[w * cm for w in [5, 3.5, 4, 3.5]])
    t4.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, GRAY_BORDER), ("VALIGN", (0, 0), (-1, -1), "TOP"),
                            ("BACKGROUND", (0, 0), (-1, 0), GRAY_LIGHT),
                            ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]))
    story += [t4, sp(0.3)]

    # 5. Verification SKE
    story += [section("5. Vérification de cohérence (SKE)", PURPLE), sp(0.2)]
    if res.get("ske_tentatives"):
        txt = (f"Analyses évaluées : {res['ske_tentatives']}. Gène avant vérification : "
               f"{res.get('gene_pre_ske') or 'non indiqué'} ; gène final : {d.get('gene', '-')}.")
        story.append(Paragraph(_x(txt), corps))
        for a in res.get("ske_alertes") or []:
            story.append(Paragraph(_x("• Alerte restante : " + a), petit))
    else:
        story.append(Paragraph("Vérification non appliquée pour cette configuration.", corps))
    story.append(sp(0.3))

    # 6. Analyse LLM
    story += [section("6. Analyse et recommandations (LLM)", PURPLE), sp(0.2)]
    style_llm  = ms(fontSize=9, textColor=TEXT, leading=12.5, alignment=TA_JUSTIFY)
    style_titr = ms(fontSize=9.5, textColor=PURPLE_DARK, fontName="Helvetica-Bold", leading=13, spaceBefore=4)
    style_cel  = ms(fontSize=8, textColor=TEXT, leading=10.5)

    def md(t):
        t = re.sub(r"^[*-]\s+", "• ", t)                          # puces Markdown
        t = _x(t)
        t = re.sub(r"&lt;br\s*/?&gt;", "<br/>", t, flags=re.I)      # <br> dans les tableaux
        t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)          # **gras** Markdown
        t = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?!\w)", r"<i>\1</i>", t)
        return t.replace("**", "")

    def tableau_md(lignes):
        rangs = [[c.strip() for c in l.strip().strip("|").split("|")] for l in lignes
                 if not set(l.strip()) <= set("-:| ")]
        if not rangs:
            return
        n = max(len(r) for r in rangs)
        rangs = [r + [""] * (n - len(r)) for r in rangs]
        data = [[Paragraph(md(c), style_cel) for c in r] for r in rangs]
        t = Table(data, colWidths=[16 * cm / n] * n, repeatRows=1)
        t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, GRAY_BORDER), ("VALIGN", (0, 0), (-1, -1), "TOP"),
                               ("BACKGROUND", (0, 0), (-1, 0), GRAY_LIGHT),
                               ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
        story.extend([sp(0.1), t, sp(0.1)])

    bloc = []
    for para in (res.get("analyse_llm") or "").split("\n") + [""]:
        brut = para.strip()
        if brut.startswith("|"):                 # ligne de tableau Markdown
            bloc.append(brut)
            continue
        if bloc:
            tableau_md(bloc)
            bloc = []
        if not brut or set(brut) <= set("-*_|: "):
            continue
        titre = brut.startswith("#")
        story.append(Paragraph(md(brut.lstrip("#").strip()), style_titr if titre else style_llm))
    story.append(sp(0.3))

    # 7. Avertissements
    if res.get("erreurs"):
        story += [section("7. Avertissements", RED), sp(0.2)]
        story.append(encadre("; ".join(res["erreurs"]), RED_LIGHT, RED))
        story.append(sp(0.3))

    story.append(HRFlowable(width="100%", thickness=0.5, color=GRAY_BORDER, spaceAfter=5, spaceBefore=5))
    story.append(Paragraph(_x(
        "Rapport généré automatiquement par AURORA. Les phénotypes et les candidats sont transmis à des "
        "services externes (NCBI, fournisseur LLM). Usage de recherche uniquement : ce document ne remplace "
        "pas l'interprétation d'un généticien clinicien. Le journal d'audit JSON associé contient le détail "
        "complet (prompt, réponses, preuves)."), ms(fontSize=7.5, textColor=GRAY_TEXT, leading=10,
                                                     alignment=TA_CENTER)))

    def pagination(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 8)
        canvas.setFillColor(GRAY_TEXT)
        canvas.drawCentredString(W / 2, 1.1 * cm, f"Page {canvas.getPageNumber()}")
        canvas.restoreState()

    SimpleDocTemplate(chemin, pagesize=A4, leftMargin=2.5 * cm, rightMargin=2.5 * cm,
                      topMargin=2 * cm, bottomMargin=2 * cm).build(story, onFirstPage=pagination,
                                                                   onLaterPages=pagination)
    print(f"  → Rapport PDF : {chemin} ✅")
    return chemin


def sauvegarder_tout(res, log_file=None):
    """Ecrit le journal d'audit JSON et le rapport PDF d'une analyse.
    Retourne (chemin_json, chemin_pdf)."""
    os.makedirs(RESULTATS_DIR, exist_ok=True)
    base = os.path.join(RESULTATS_DIR,
                        f"aurora_{_nom_sur(res.get('run_id'))}_{datetime.now().strftime('%Y%m%d_%H%M%S')}")
    return sauvegarder_json(res, base + "_audit.json", log_file), sauvegarder_pdf(res, base + "_rapport.pdf")
