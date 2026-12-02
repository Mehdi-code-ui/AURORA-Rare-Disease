# ─────────────────────────────────────────────────────
# outils/lirical.py — Lance LIRICAL et lit les résultats
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import subprocess
import json
import os
import hashlib
from dotenv import load_dotenv

load_dotenv()

# ── Chemins depuis .env ────────────────────────────────
#tous les chemins depuis .env
LIRICAL_JAR   = os.getenv("LIRICAL_JAR",
                r"E:\lirical\lirical-cli-2.2.1\lirical-cli-2.2.1.jar")
LIRICAL_DIR   = os.getenv("LIRICAL_DIR",
                r"E:\lirical\lirical-cli-2.2.1")
LIRICAL_DATA  = os.getenv("LIRICAL_DATA",
                r"E:\lirical\data")
EXOMISER_HG19 = os.getenv("EXOMISER_HG19",
                r"E:\exomiser\data\2406_hg19")
EXOMISER_HG38 = os.getenv("EXOMISER_HG38",
                r"E:\exomiser\data\2406_hg38")
OUTPUT_DIR    = os.getenv("LIRICAL_OUTPUT_DIR",
                r"E:\lirical\resultats")
LIRICAL_TMP   = os.getenv("LIRICAL_TMP",
                r"E:\lirical")


#assembly par défaut hg38 
def lancer_lirical(dossier, assembly="hg38"):
    hpo_str  = ",".join(dossier["phenotype_hpo"])
    assembly = dossier.get("assembly", assembly)
    sexe     = str(dossier.get("sex", "UNKNOWN")).strip().upper()
    sexe     = sexe if sexe in ("MALE", "FEMALE") else "UNKNOWN"   # valeurs acceptees par LIRICAL

    # ── VCF temporaire unique par cas ──────────────────
    vcf_key  = (str(dossier.get("vcf_chrom", "")) +
                str(dossier.get("vcf_pos",   "")) +
                str(dossier.get("vcf_ref",   "")) +
                str(dossier.get("vcf_alt",   "")))
    vcf_hash = hashlib.md5(vcf_key.encode()).hexdigest()[:8]
    vcf_tmp  = os.path.join(LIRICAL_TMP, f"vcf_tmp_{vcf_hash}.vcf")

    #LIRICAL génère toujours "lirical.json" dans OUTPUT_DIR
    # On le lit immédiatement après le run et on le supprime
    lirical_output = os.path.join(OUTPUT_DIR, "lirical.json")

    # ── Générer VCF temporaire ─────────────────────────
    asm_header = "GRCh38" if assembly in ["hg38", "GRCh38"] else "GRCh37"
    # FIX Zygosity — génotype basé sur la zygosité réelle du cas
    zyg = dossier.get('zygosity', 'heterozygote')
    gt  = "1/1" if zyg in ("homozygote", "homozygous", "HOM", "hemizygote", "hemizygous") else "0/1"
    contenu_vcf = (
        f"##fileformat=VCFv4.1\n"
        f"##assembly={asm_header}\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tpatient\n"
        f"{dossier['vcf_chrom']}\t{dossier['vcf_pos']}\t.\t"
        f"{dossier['vcf_ref']}\t{dossier['vcf_alt']}\t"
        f"100\tPASS\t.\tGT:AD:DP\t{gt}:15,12:27\n"
    )
    with open(vcf_tmp, "w", encoding="utf-8") as f:
        f.write(contenu_vcf)

    print(f"Lancement de LIRICAL (assembly={assembly}, hash={vcf_hash})...")

    # ── Commande LIRICAL ───────────────────────────────
    if assembly in ["hg38", "GRCh38"]:
        commande = [
            "java", "-jar", LIRICAL_JAR,
            "prioritize",
            "-p", hpo_str,
            "--sex", sexe,
            "--vcf", vcf_tmp,
            "--assembly", "hg38",
            "-d", LIRICAL_DATA,
            "--exomiser-hg38-dir", EXOMISER_HG38,
            "--transcript-db", "REFSEQ",
            "--output-directory", OUTPUT_DIR,
            "--output-format", "json"
        ]
    else:
        commande = [
            "java", "-jar", LIRICAL_JAR,
            "prioritize",
            "-p", hpo_str,
            "--sex", sexe,
            "--vcf", vcf_tmp,
            "--assembly", "hg19",
            "-d", LIRICAL_DATA,
            "--exomiser-hg19-dir", EXOMISER_HG19,
            "--transcript-db", "ENSEMBL",
            "--output-directory", OUTPUT_DIR,
            "--output-format", "json"
        ]

    try:
        resultat = subprocess.run(
            commande, cwd=LIRICAL_DIR,
            capture_output=True, text=True
        )
        if resultat.returncode != 0:
            print("Erreur LIRICAL :", resultat.stderr[-500:])
            return None
        print("LIRICAL terminé ✅")
    finally:
        #supprimer VCF temporaire après utilisation
        if os.path.exists(vcf_tmp):
            try:
                os.remove(vcf_tmp)
            except Exception:
                pass

    # lire lirical.json 
    return lire_resultats(lirical_output)


def lire_resultats(output_file):
    # lire lirical.json 
    if not os.path.exists(output_file):
        print(f"Fichier résultat LIRICAL introuvable : {output_file}")
        return None

    with open(output_file, "r", encoding="utf-8") as f:
        data = json.load(f)

    resultats = data.get("analysisResults", [])
    if not resultats:
        return None

    # Trouver le meilleur résultat (posttest probability max)
    top = max(resultats, key=lambda x: x.get("posttestProbability", 0) or 0)
    if top is None:
        return None

    resume = {
        "disease_id":           top.get("diseaseId"),
        "posttest_probability":  round(top.get("posttestProbability", 0) or 0, 4),
        "composite_lr":          round(top.get("compositeLR", 0) or 0, 2),
        "gene":                  None,
        "phenotype_matches":     [],
    }

    
    gt        = top.get("genotypeLR") or {}
    gene_info = (gt.get("geneId") or {}) if gt else {}
    resume["gene"] = gene_info.get("symbol") if gene_info else None

    # Extraire les correspondances phénotypiques
    for ph in (top.get("observedPhenotypicFeatures") or []):
        resume["phenotype_matches"].append({
            "hpo":   ph.get("query"),
            "match": ph.get("matchType"),
            "lr":    round(ph.get("lr", 0) or 0, 2),
        })

    # supprimer le fichier après lecture pour éviter
    # que le prochain run lise un ancien résultat
    try:
        os.remove(output_file)
    except Exception:
        pass

    return resume


if __name__ == "__main__":
    dossier_test = {
        "phenotype_hpo": ["HP:0003002", "HP:0100615"],
        "vcf_chrom": "17",
        "vcf_pos":   "43094692",
        "vcf_ref":   "G",
        "vcf_alt":   "A",
        "assembly":  "hg38",
    }
    resultat = lancer_lirical(dossier_test)
    if resultat:
        print("\n=== Résumé LIRICAL ===")
        for k, v in resultat.items():
            print(f"  {k}: {v}")