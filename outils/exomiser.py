# ─────────────────────────────────────────────────────
# outils/exomiser.py — Lance Exomiser et lit les résultats
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import subprocess
import json
import os
import logging
from dotenv import load_dotenv

load_dotenv()

#tous les chemins depuis .env
EXOMISER_JAR  = os.getenv("EXOMISER_JAR",
                r"E:\exomiser\exomiser-cli-14.0.0\exomiser-cli-14.0.0.jar")
EXOMISER_DIR  = os.getenv("EXOMISER_DIR",
                r"E:\exomiser\exomiser-cli-14.0.0")
EXOMISER_DATA = os.getenv("EXOMISER_DATA",
                r"E:\exomiser\data")
OUTPUT_DIR    = os.getenv("EXOMISER_OUTPUT_DIR",
                r"E:\exomiser\test\resultats")
SAMPLE_FILE   = os.getenv("EXOMISER_SAMPLE_FILE",
                r"E:\exomiser\test\patient_test.yml")
VCF_FILE      = os.getenv("EXOMISER_VCF_FILE",
                r"E:\exomiser\test\patient_test.vcf")
OUTPUT_FILE   = os.getenv("EXOMISER_OUTPUT_FILE",
                r"E:\exomiser\test\resultats\patient_test-exomiser.json")


# Cause du dernier resultat vide de lancer_exomiser_vcf_complet (None si resultats) :
#   "erreur_java"  : Exomiser a plante (code retour != 0)  -> probleme technique
#   "json_absent"  : pas de fichier de sortie                -> probleme technique
#   "aucun_variant_retenu" : Exomiser a tourne, JSON vide (tous les variants filtres)
statut_exomiser = [None]


def sexe_phenopacket(sex):
    """MALE / FEMALE / tout le reste -> UNKNOWN_SEX (valeurs Phenopacket v2)."""
    s = str(sex or "").strip().upper()
    return s if s in ("MALE", "FEMALE") else "UNKNOWN_SEX"


def _generer_yml(codes_hpo, sex="UNKNOWN", fichier=None):
    """Génère le fichier YML phenopacket pour Exomiser (sexe du patient inclus)."""
    fichier = fichier or SAMPLE_FILE
    hpo_liste = "\n".join([
        f"  - type:\n      id: {hpo}\n      label: {hpo}"
        for hpo in codes_hpo
    ])
    
    contenu = f"""---
id: patient
phenopacketVersion: "2.0"
subject:
  id: patient
  sex: {sexe_phenopacket(sex)}
phenotypicFeatures:
{hpo_liste}
"""
    with open(fichier, "w", encoding="utf-8") as f:
        f.write(contenu)


def _generer_vcf(chrom, pos, ref, alt, assembly="GRCh38", fichier=None,
                 zygosity="heterozygote"):
    """Génère un VCF temporaire avec un seul variant."""
    fichier = fichier or VCF_FILE

    asm_header = "GRCh38" if assembly in ["GRCh38", "hg38"] else "GRCh37"
    # FIX Zygosity — génotype basé sur la zygosité réelle du cas
    gt = "1/1" if zygosity in ("homozygote", "homozygous", "HOM", "hemizygote", "hemizygous") else "0/1"
    contenu = (
        "##fileformat=VCFv4.1\n"
        f"##assembly={asm_header}\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tpatient\n"
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t.\tGT:AD:DP\t{gt}:15,12:27\n"
    )
    with open(fichier, "w", encoding="utf-8") as f:
        f.write(contenu)


def lancer_exomiser(dossier, assembly="GRCh38"):
    """Lance Exomiser sur un seul variant."""
    print("Génération des fichiers patient...")

    #chemin absolu pour VCF et SAMPLE_FILE
    vcf_abs    = os.path.abspath(VCF_FILE)
    sample_abs = os.path.abspath(SAMPLE_FILE)

    sex = dossier.get("sex", "UNKNOWN")
    _generer_yml(dossier["phenotype_hpo"], sex=sex, fichier=sample_abs)
    _generer_vcf(
        dossier["vcf_chrom"], dossier["vcf_pos"],
        dossier["vcf_ref"],   dossier["vcf_alt"],
        assembly=assembly, fichier=vcf_abs,
        zygosity=dossier.get("zygosity", "heterozygote")  # FIX Zygosity
    )

    asm_exo = "hg38" if assembly in ["GRCh38", "hg38"] else "hg19"
    print(f"Lancement d'Exomiser (assembly={asm_exo})...")
    commande = [
        "java", "-jar", EXOMISER_JAR,
        "--sample",           sample_abs,
        "--vcf",              vcf_abs,
        "--assembly",         asm_exo,
        "--preset",           "exome",
        "--output-directory", OUTPUT_DIR,
        "--output-format",    "JSON"
    ]
    resultat = subprocess.run(
        commande, cwd=EXOMISER_DIR,
        capture_output=True, text=True
    )
    if resultat.returncode != 0:
        print("Erreur Exomiser :", resultat.stderr[-500:])
        return None
    print("Exomiser terminé ✅")
    return lire_resultats()


#assembly par défaut GRCh38
def lancer_exomiser_vcf_complet(chemin_vcf, codes_hpo,
                                 k=50, assembly="GRCh38", sex="UNKNOWN"):
    """Lance Exomiser sur un VCF complet et retourne Top-K variants."""
    statut_exomiser[0] = None

    
    
    chemin_vcf = os.path.abspath(chemin_vcf)

    vcf_basename = os.path.splitext(os.path.basename(chemin_vcf))[0][:30]
    output_name  = f"exo_{vcf_basename}"
    json_out     = os.path.join(OUTPUT_DIR, f"{output_name}.json")

    # Générer YML (le meme fichier sert ensuite a analyser_variants_individuels)
    _generer_yml(codes_hpo, sex=sex)

    if os.path.exists(json_out):
        os.remove(json_out)

    #assembly paramétré
    asm_exo = "hg38" if assembly in ["GRCh38", "hg38"] else "hg19"
    print(f"  → VCF complet : {chemin_vcf} (assembly={asm_exo})")

    commande = [
        "java", "-jar", EXOMISER_JAR,
        "--sample",            SAMPLE_FILE,
        "--vcf",               chemin_vcf,
        "--assembly",          asm_exo,
        "--preset",            "exome",
        "--output-directory",  OUTPUT_DIR,
        "--output-filename",   output_name,
        "--output-format",     "JSON"
    ]
    resultat = subprocess.run(
        commande, cwd=EXOMISER_DIR,
        capture_output=True, text=True
    )
    if resultat.returncode != 0:
        statut_exomiser[0] = "erreur_java"
        logging.error(f"  Exomiser ERREUR (code retour {resultat.returncode}) : "
                      f"{(resultat.stderr or '')[-800:]}")
        return []

    if not os.path.exists(json_out):
        statut_exomiser[0] = "json_absent"
        logging.error(f"  Exomiser : fichier resultat introuvable ({json_out})")
        return []

    with open(json_out, "r", encoding="utf-8") as f:
        data = json.load(f)

    if not data:
        statut_exomiser[0] = "aucun_variant_retenu"
        logging.warning("  Exomiser : execution normale, JSON vide (aucun variant retenu apres filtres)")
        return []

    variants_scores = []
    for gene_entry in data:
        gene          = gene_entry.get("geneSymbol", "?")
        combined      = round(gene_entry.get("combinedScore",  0), 4)
        variant_score = round(gene_entry.get("variantScore",   0), 4)

        acmg = "UNKNOWN"
        for gs in gene_entry.get("geneScores", []):
            for a in gs.get("acmgAssignments", []):
                acmg = a.get("acmgClassification", "UNKNOWN")
                break

        top_disease = "?"
        for gs in gene_entry.get("geneScores", []):
            matches = gs.get("compatibleDiseaseMatches", [])
            if matches:
                top_disease = matches[0]["model"]["diseaseName"]
                break

        for ve in gene_entry.get("variantEvaluations", []):
            variants_scores.append({
                "chrom":          str(ve.get("contigName", "?")),
                "pos":            str(ve.get("start",      "?")),
                "ref":            ve.get("ref",            "?"),
                "alt":            ve.get("alt",            "?"),
                "gene":           gene,
                "combined_score": combined,
                "variant_score":  variant_score,
                "acmg":           acmg,
                "top_disease":    top_disease,
                "variant_effect": ve.get("variantEffect",  "?"),
            })

    variants_scores.sort(key=lambda x: x["combined_score"], reverse=True)
    return variants_scores[:k]


def lire_resultats(output_file=None):
    """Lit le fichier JSON Exomiser et retourne le top résultat."""
    output_file = output_file or OUTPUT_FILE
    if not os.path.exists(output_file):
        print(f"Fichier résultat introuvable : {output_file}")
        return None
    with open(output_file, "r", encoding="utf-8") as f:
        data = json.load(f)
    if not data:
        return None
    top = data[0]
    resume = {
        "gene":           top.get("geneSymbol",   "?"),
        "combined_score": round(top.get("combinedScore",  0), 4),
        "variant_score":  round(top.get("variantScore",   0), 4),
        "priority_score": round(top.get("priorityScore",  0), 4),
        "p_value":        top.get("pValue",        None),
        "acmg":           None,
        "top_disease":    None,
        "variant_effect": None,
    }
    for gs in top.get("geneScores", []):
        for acmg in gs.get("acmgAssignments", []):
            resume["acmg"] = acmg.get("acmgClassification")
            break
    for gs in top.get("geneScores", []):
        matches = gs.get("compatibleDiseaseMatches", [])
        if matches:
            resume["top_disease"] = matches[0]["model"]["diseaseName"]
            break
    variants = top.get("variantEvaluations", [])
    if variants:
        resume["variant_effect"] = variants[0].get("variantEffect")
    return resume


# assembly par défaut GRCh38
def analyser_variants_individuels(variants, codes_hpo,
                                   assembly="GRCh38", zygosity="heterozygote"):  # FIX Zygosity
    """
    Analyse chaque variant individuellement pour obtenir
    le score précis et la classification ACMG.
    Utilisé pour départager les variants ex-aequo.
    """
    resultats = []

    # chemin tmp depuis .env
    vcf_tmp_base = os.path.abspath(
        os.getenv("EXOMISER_VCF_TMP", r"E:\exomiser\test\variant_tmp.vcf")
    )
    sample_abs = os.path.abspath(SAMPLE_FILE)

    # assembly paramétré
    asm_exo = "hg38" if assembly in ["GRCh38", "hg38"] else "hg19"

    for variant in variants:
        json_file = os.path.join(OUTPUT_DIR, "patient_test.json")
        if os.path.exists(json_file):
            os.remove(json_file)

        # utiliser vcf_tmp_base comme chemin temporaire
        vcf_tmp = vcf_tmp_base
        _generer_vcf(
            variant["chrom"], variant["pos"],
            variant["ref"],   variant["alt"],
            assembly=assembly, fichier=vcf_tmp,
            zygosity=variant.get("zygosity", zygosity)  # FIX Zygosity v2 — GT du variant
        )

        # Générer YML
        _generer_yml(codes_hpo)

         
        # EXOMISER_DATA depuis .env
        commande = [
            "java", "-jar", EXOMISER_JAR,
            f"--exomiser.data-directory={EXOMISER_DATA}",
            "--sample",            sample_abs,
            "--vcf",               vcf_tmp,
            "--assembly",          asm_exo,
            "--preset",            "exome",
            "--output-directory",  OUTPUT_DIR,
            "--output-filename",   "patient_test",
            "--output-format",     "JSON"
        ]
        resultat = subprocess.run(
            commande, cwd=EXOMISER_DIR,
            capture_output=True, text=True
        )

        # supprimer VCF temporaire après utilisation
        try:
            if os.path.exists(vcf_tmp):
                os.remove(vcf_tmp)
        except Exception:
            pass

        if resultat.returncode != 0:
            continue

        if not os.path.exists(json_file):
            continue

        with open(json_file, "r", encoding="utf-8") as f:
            data = json.load(f)

        if not data:
            continue

        top    = data[0]
        scores = top.get("geneScores", [])
        acmg   = "UNKNOWN"
        if scores and scores[0].get("acmgAssignments"):
            acmg = scores[0]["acmgAssignments"][0].get(
                "acmgClassification", "UNKNOWN")

        variant_effect = "?"
        variants_eval  = top.get("variantEvaluations", [])
        if variants_eval:
            variant_effect = variants_eval[0].get("variantEffect", "?")

        resultats.append({
            **variant,
            "combined_score_ind": round(top.get("combinedScore", 0), 4),
            "variant_score_ind":  round(top.get("variantScore",  0), 4),
            "acmg":               acmg,
            "variant_effect":     variant_effect,
        })

        print(f"    chr{variant['chrom']}:{variant['pos']} "
              f"{variant['ref']}>{variant['alt']} → "
              f"score={round(top.get('combinedScore', 0), 4)} "
              f"ACMG={acmg} effet={variant_effect}")

    # Trier par ACMG puis par score décroissant
    resultats.sort(
        key=lambda x: (
            {"PATHOGENIC": 4, "LIKELY_PATHOGENIC": 3,
             "UNCERTAIN_SIGNIFICANCE": 2, "LIKELY_BENIGN": 1,
             "BENIGN": 0, "UNKNOWN": 0}.get(x["acmg"], 0),
            x["combined_score_ind"]
        ),
        reverse=True
    )
    return resultats