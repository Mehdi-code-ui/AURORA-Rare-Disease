# ─────────────────────────────────────────────────────────────
# app.py — Interface web Flask d'AURORA (appelle main.lancer_pipeline)
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import os
import sys
import json
import re
import uuid
import threading
from datetime import datetime
from flask import Flask, render_template, request, jsonify, send_file, redirect, url_for
from dotenv import load_dotenv

load_dotenv()

# ── Chemins depuis .env ────────────────────────────────────────
AGENT_DIR     = os.getenv("AGENT_DIR",     r"C:\agent_variants")
RESULTATS_DIR = os.getenv("RESULTATS_DIR", r"C:\agent_variants\resultats_flask")

sys.path.insert(0, AGENT_DIR)
os.makedirs(RESULTATS_DIR, exist_ok=True)

app = Flask(__name__)
app.secret_key = os.urandom(24)

# ── Stockage en mémoire des analyses en cours / terminées
analyses = {}   # { run_id: { status, progress, result, error, created_at } }


# ─────────────────────────────────────────────────────────────
# PAGE PRINCIPALE — Dashboard
# ─────────────────────────────────────────────────────────────
@app.route("/")
def index():
    historique = _charger_historique()
    return render_template("index.html", historique=historique)


# ─────────────────────────────────────────────────────────────
# PAGE NOUVELLE ANALYSE
# ─────────────────────────────────────────────────────────────
@app.route("/nouvelle-analyse")
def nouvelle_analyse():
    return render_template("nouvelle_analyse.html")


# ─────────────────────────────────────────────────────────────
# LANCEMENT ANALYSE — mode formulaire
# ─────────────────────────────────────────────────────────────
@app.route("/lancer-analyse", methods=["POST"])
def lancer_analyse():
    run_id = f"analyse_{datetime.now().strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:6]}"

    mode = request.form.get("mode", "formulaire")

    if mode == "auto":
        json_path = request.form.get("json_path",
                    os.path.join(AGENT_DIR, "donnees", "patient.json"))
        vcf_path  = request.form.get("vcf_path",
                    os.path.join(AGENT_DIR, "donnees", "patient_multi_sorted.vcf"))
        try:
            with open(json_path, encoding="utf-8") as f:
                dossier = json.load(f)
            nom_patient = dossier.get("nom", "Patient").replace(" ", "_")
        except Exception as e:
            return jsonify({"error": f"Impossible de lire patient.json : {e}"}), 400
    else:
        nom_patient  = request.form.get("nom_patient", "Patient")
        hpos_raw     = request.form.get("hpos", "")
        vcf_path     = request.form.get("vcf_path",
                       os.path.join(AGENT_DIR, "donnees", "patient_multi_sorted.vcf"))

        hpos = [h.strip() for h in re.split(r"[,\n;]", hpos_raw) if h.strip()]
        if not hpos:
            return jsonify({"error": "Veuillez entrer au moins un code HPO (format HP:XXXXXXX)"}), 400

        # Pas de gene suspect, variant HGVS, zygosite ni diagnostic :
        # les candidats viennent des outils, le genotype est lu dans le VCF.
        dossier = {
            "nom":           nom_patient,
            "phenotype_hpo": hpos,
            "age":           request.form.get("age", ""),
            "origine":       request.form.get("origine", ""),
            "sex":           request.form.get("sex", "UNKNOWN"),
        }

    analyses[run_id] = {
        "status":      "en_cours",
        "progress":    0,
        "etape":       "Initialisation...",
        "result":      None,
        "error":       None,
        "created_at":  datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "nom_patient": nom_patient if mode == "formulaire" else dossier.get("nom", "Patient"),
    }

    t = threading.Thread(
        target=_executer_pipeline,
        args=(run_id, dossier, vcf_path),
        daemon=True
    )
    t.start()

    return jsonify({"run_id": run_id, "redirect": f"/analyse/{run_id}"})


# ─────────────────────────────────────────────────────────────
# PAGE RÉSULTAT / SUIVI EN TEMPS RÉEL
# ─────────────────────────────────────────────────────────────
@app.route("/analyse/<run_id>")
def page_analyse(run_id):
    if run_id not in analyses:
        return redirect(url_for("index"))
    return render_template("analyse.html", run_id=run_id)


@app.route("/api/status/<run_id>")
def api_status(run_id):
    if run_id not in analyses:
        return jsonify({"error": "Analyse introuvable"}), 404
    a = analyses[run_id]
    return jsonify({
        "status":   a["status"],
        "progress": a["progress"],
        "etape":    a["etape"],
        "result":   a["result"],
        "error":    a["error"],
    })


# ─────────────────────────────────────────────────────────────
# TÉLÉCHARGEMENT PDF
# ─────────────────────────────────────────────────────────────
@app.route("/telecharger-pdf/<run_id>")
def telecharger_pdf(run_id):
    if run_id not in analyses:
        return "Analyse introuvable", 404
    a = analyses[run_id]
    if a["result"] and a["result"].get("pdf_path"):
        pdf = a["result"]["pdf_path"]
        if os.path.exists(pdf):
            return send_file(pdf, as_attachment=True,
                             download_name=f"rapport_{run_id}.pdf")
    return "PDF non disponible", 404


# ─────────────────────────────────────────────────────────────
# HISTORIQUE
# ─────────────────────────────────────────────────────────────
@app.route("/historique")
def historique():
    return render_template("historique.html", analyses=analyses)


@app.route("/api/historique")
def api_historique():
    hist = []
    for rid, a in sorted(analyses.items(),
                         key=lambda x: x[1]["created_at"], reverse=True):
        hist.append({
            "run_id":      rid,
            "nom_patient": a.get("nom_patient", "?"),
            "status":      a["status"],
            "created_at":  a["created_at"],
            "gene":        a["result"]["gene_llm"] if a["result"] else None,
            "confiance":   a["result"]["confiance"] if a["result"] else None,
        })
    return jsonify(hist)


@app.route("/api/detail/<run_id>")
def api_detail(run_id):
    if run_id not in analyses:
        return jsonify({"error": "introuvable"}), 404
    return jsonify(analyses[run_id])


# ─────────────────────────────────────────────────────────────
# PIPELINE — exécution en arrière-plan
# ─────────────────────────────────────────────────────────────
def _update(run_id, progress, etape):
    if run_id in analyses:
        analyses[run_id]["progress"] = progress
        analyses[run_id]["etape"]    = etape


def _executer_pipeline(run_id, dossier, vcf_path):
    """Execute le pipeline de production (main.lancer_pipeline) en arriere-plan."""
    try:
        import main as aurora
        sortie = aurora.lancer_pipeline(
            dossier, vcf_path, progression=lambda p, txt: _update(run_id, p, txt))
        res = sortie.get("resultat") or {}
        d   = res.get("decision") or {}
        top_k = res.get("top_k") or [{}]
        sl  = res.get("score_lirical") or {}
        ctx = res.get("contexte_externe") or {}

        if not d:
            analyses[run_id]["status"] = "erreur"
            analyses[run_id]["error"]  = sortie.get("erreur") or "Aucune decision produite"
            analyses[run_id]["etape"]  = f"Erreur : {analyses[run_id]['error'][:100]}"
            analyses[run_id]["result"] = None
            return

        # Annotations (ACMG, effet) du variant RETENU par l'agent, s'il figure
        # dans le top-5 Exomiser ; sinon "non evalue" (jamais celles d'un autre variant)
        from benchmark.scoring import variant_egal
        v_retenu = next((v for v in top_k if variant_egal(v, d)), None) if d.get("chrom") else None
        analyses[run_id]["result"] = {
            "gene_llm":        d.get("gene"),
            "variant_causal":  (f"chr{d.get('chrom')}:{d.get('pos')} {d.get('ref')}>{d.get('alt')}"
                                if d.get("chrom") else "—"),
            "zygosite":        d.get("zygosite"),
            "confiance":       d.get("confiance"),
            "acmg":            v_retenu.get("acmg") if v_retenu else "non evalue",
            "effet":           v_retenu.get("variant_effect", "?") if v_retenu else "non evalue",
            "rang_exomiser":   (top_k.index(v_retenu) + 1) if v_retenu else None,
            "exomiser_top1":   top_k[0] if res.get("exomiser_execute", True) and not res.get("exomiser_vide") else None,
            "exomiser_score":  top_k[0].get("combined_score"),
            "source_candidat": res.get("source_candidat"),
            "llm_model":       res.get("llm_model"),
            "gene_avant_ske":  res.get("gene_pre_ske"),
            "ske_alertes":     res.get("ske_alertes"),
            "lirical_prob":    round((sl.get("posttest_probability") or 0) * 100, 1),
            "lirical_lr":      sl.get("composite_lr", 0),
            "disease_id":      sl.get("disease_id", "N/A"),
            "concordance":     res.get("concordance"),
            "ske_tentatives":  res.get("ske_tentatives"),
            "top_k":           top_k,
            "analyse_llm":     res.get("analyse_llm"),
            "pubmed":          ctx.get("pubmed", []),
            "clinvar_nb":      (ctx.get("clinvar") or {}).get("nb_variants_patho", 0),
            "omim_titre":      (ctx.get("omim") or {}).get("titre", ""),
            "pdf_path":        sortie.get("pdf_path"),
            "json_path":       sortie.get("json_path"),
            "ai_marrvel_top1": res.get("top1_aimarrvel"),
            "rapport_hpo":     sortie.get("rapport_hpo"),
            "avertissements":  res.get("erreurs"),
        }
        analyses[run_id]["status"] = "termine"
        _update(run_id, 100, "Analyse terminee")
        _sauvegarder_historique(run_id, analyses[run_id])

    except Exception as e:
        analyses[run_id]["status"] = "erreur"
        analyses[run_id]["error"]  = str(e)
        analyses[run_id]["etape"]  = f"Erreur : {str(e)[:100]}"


# ─────────────────────────────────────────────────────────────
# HISTORIQUE — persistance JSON
# ─────────────────────────────────────────────────────────────
def _charger_historique():
    hist_file = os.path.join(RESULTATS_DIR, "historique.json")
    if os.path.exists(hist_file):
        try:
            with open(hist_file, encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return []
    return []


def _sauvegarder_historique(run_id, data):
    hist_file = os.path.join(RESULTATS_DIR, "historique.json")
    historique = _charger_historique()
    entry = {
        "run_id":      run_id,
        "nom_patient": data.get("nom_patient", "?"),
        "status":      data["status"],
        "created_at":  data["created_at"],
        "gene":        data["result"]["gene_llm"]       if data["result"] else None,
        "confiance":   data["result"]["confiance"]      if data["result"] else None,
        "variant":     data["result"]["variant_causal"] if data["result"] else None,
    }
    historique.insert(0, entry)
    historique = historique[:50]
    with open(hist_file, "w", encoding="utf-8") as f:
        json.dump(historique, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    # Par defaut : accessible uniquement depuis ce PC, sans le debogueur Flask
    # (le debogueur permet d'executer du code a distance s'il est expose au reseau).
    hote  = os.getenv("AURORA_HOST", "127.0.0.1")
    port  = int(os.getenv("AURORA_PORT", "5000"))
    debug = os.getenv("AURORA_DEBUG", "0") == "1"
    app.run(debug=debug, host=hote, port=port, threaded=True)