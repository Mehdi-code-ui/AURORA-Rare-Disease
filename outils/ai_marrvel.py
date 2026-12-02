# ─────────────────────────────────────────────────────
# outils/ai_marrvel.py — Intégration AI-MARRVEL
# Lit les résultats pré-calculés par Nextflow/WSL
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import os
import logging
import pandas as pd
from dotenv import load_dotenv

load_dotenv()

# ── Chemins depuis .env ────────────────────────────────
# chemins depuis .env
AURORA_RESULTS_DIR = os.getenv("AURORA_RESULTS_DIR",
                                r"C:\agent_variants\resultats")
AGENT_DIR          = os.getenv("AGENT_DIR",
                                r"C:\agent_variants")
AIMARRVEL_WORK     = os.getenv("AIMARRVEL_WORK",
                                r"E:\aimarrvel_work")
AIMARRVEL_REF      = os.getenv("AIMARRVEL_REF",
                                r"/mnt/e/aimarrvel_ref_clean")


# AI-MARRVEL numerote les chromosomes sexuels/mitochondrial 23/24/25 :
# on les convertit en X/Y/MT pour rester coherent avec le VCF et Exomiser.
_CHROM_AIM = {"23": "X", "24": "Y", "25": "MT", "M": "MT", "CHRM": "MT"}


def normaliser_chrom(c):
    c = str(c).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return _CHROM_AIM.get(c.upper(), c.upper() if c.upper() in ("X", "Y", "MT") else c)



def chemin_long(p):
    """Windows : un chemin de plus de 260 caracteres est refuse (MAX_PATH).
    Avec le prefixe "\\\\?\\" devant le chemin absolu, Windows l'accepte.
    Sans effet hors Windows et pour les chemins courts."""
    if os.name != "nt":
        return p
    a = os.path.abspath(p)
    if len(a) < 240 or a.startswith("\\\\?\\"):
        return a
    if a.startswith("\\\\"):                      # chemin reseau \\serveur\partage
        return "\\\\?\\UNC\\" + a[2:]
    return "\\\\?\\" + a


def normaliser_variant_id(v):
    """'23_24211279_A_G' -> 'X_24211279_A_G'."""
    p = str(v).split("_")
    if p:
        p[0] = normaliser_chrom(p[0])
    return "_".join(p)


def genes_depuis_vep(outdir: str, run_id: str, variants) -> dict:
    """
    Symbole du gene de chaque variant, lu dans l'annotation VEP produite par
    AI-MARRVEL lui-meme (<outdir>/<run_id>/vep/chr*.vcf-vep.txt, colonne SYMBOL).
    Le fichier de predictions d'AI-MARRVEL ne contient pas le gene.
    Si plusieurs transcrits : celui marque CANONICAL=YES, sinon le premier
    transcrit avec un symbole. Variant sans gene (intergenique) : absent du dict.
    variants : identifiants normalises 'chrom_pos_ref_alt'.
    """
    voulus = {normaliser_variant_id(v) for v in variants}
    if not voulus:
        return {}
    dossier = os.path.join(outdir, run_id, "vep")
    if not os.path.isdir(chemin_long(dossier)):
        return {}
    chroms = {v.split("_")[0] for v in voulus}
    fichiers = [os.path.join(dossier, f) for f in sorted(os.listdir(chemin_long(dossier)))
                if f.endswith(".vcf-vep.txt")
                and normaliser_chrom(f.split(".")[0]) in chroms]
    trouves = {}                               # variant -> (canonique, symbole)
    for chemin in fichiers:
        try:
            with open(chemin_long(chemin), encoding="utf-8", errors="replace") as f:
                cols = None
                for ligne in f:
                    if ligne.startswith("##"):
                        continue
                    champs = ligne.rstrip("\n").split("\t")
                    if ligne.startswith("#"):
                        cols = {c.lstrip("#"): i for i, c in enumerate(champs)}
                        continue
                    if not cols or "SYMBOL" not in cols:
                        break
                    vid = normaliser_variant_id(champs[cols["Uploaded_variation"]])
                    if vid not in voulus:
                        continue
                    sym = champs[cols["SYMBOL"]] if len(champs) > cols["SYMBOL"] else "-"
                    if not sym or sym == "-":
                        continue
                    canon = "CANONICAL" in cols and len(champs) > cols["CANONICAL"] \
                        and champs[cols["CANONICAL"]] == "YES"
                    if vid not in trouves or (canon and not trouves[vid][0]):
                        trouves[vid] = (canon, sym)
        except OSError as e:
            logging.warning(f"Lecture VEP impossible ({chemin}) : {e}")
    return {v: sym for v, (_, sym) in trouves.items()}


def preparer_hpo_aimarrvel(codes_hpo: list, chemin_sortie: str) -> list:
    """
    Prépare le fichier HPO pour AI-MARRVEL.
    Utilise les codes HPO originaux directement.
    HPO_SIM gère les codes incompatibles avec || touch (fallback fichiers vides).
    """
    codes_uniques = list(dict.fromkeys(codes_hpo))

    with open(chemin_sortie, 'w') as f:
        for code in codes_uniques:
            f.write(code + '\n')

    logging.info(f"  [HPO] {len(codes_uniques)} codes HPO écrits pour AI-MARRVEL : {codes_uniques}")
    print(f"  [HPO] {len(codes_uniques)} codes HPO écrits : {codes_uniques}")
    return codes_uniques


def lire_resultats_aimarrvel(outdir: str, run_id: str) -> pd.DataFrame:
    """
    Lit le CSV de prédiction AI-MARRVEL et retourne un DataFrame propre.
    """
    csv_path = os.path.join(
        outdir, run_id, "prediction", "conf_4Model",
        f"{run_id}_default_predictions.csv"
    )

    if not os.path.exists(chemin_long(csv_path)):
        logging.warning(f"Fichier résultats AI-MARRVEL non trouvé : {csv_path}")
        return pd.DataFrame()

    try:
        df = pd.read_csv(chemin_long(csv_path), index_col=0)

        #extraire colonne 'gene' si disponible
        gene_col = None
        for col in ['gene', 'Gene', 'GENE', 'gene_symbol', 'geneSymbol']:
            if col in df.columns:
                gene_col = col
                break

        df_clean = pd.DataFrame({
            'variant':    [normaliser_variant_id(v) for v in df.index],
            'ranking':    df['ranking'],
            'confidence': df['confidence'],
            'status':     df['confidence level'],
            'predict':    df['predict'],
            'gene':       df[gene_col] if gene_col else df.index.str.split('_').str[4] if df.index.str.count('_').max() >= 4 else 'UNKNOWN',
        })
        # Ordre deterministe : AI-MARRVEL donne le meme rang a beaucoup de variants
        # (ex. tous les non retenus au rang 32) -> departage par confiance puis identifiant
        df_clean = df_clean.sort_values(['ranking', 'confidence', 'variant'],
                                        ascending=[True, False, True],
                                        kind='mergesort').reset_index(drop=True)

        # Gene : absent du fichier de predictions -> annotation VEP d'AI-MARRVEL
        if not gene_col:
            top = list(df_clean['variant'].head(10))
            genes = genes_depuis_vep(outdir, run_id, top)
            df_clean['gene'] = [genes.get(v, 'UNKNOWN') if i < 10 else 'UNKNOWN'
                                for i, v in enumerate(df_clean['variant'])]
            logging.info(f"AI-MARRVEL : gene lu dans VEP pour {len(genes)}/{len(top)} variants du top-10")

        logging.info(f"AI-MARRVEL : {len(df_clean)} variants chargés depuis {csv_path}")
        print(f"\n  Résultats AI-MARRVEL ({len(df_clean)} variants) :")
        print(f"  {'Rang':<6} {'Variant':<28} {'Confiance':<12} {'Statut'}")
        print(f"  {'-'*70}")
        for _, row in df_clean.head(5).iterrows():
            print(f"  #{int(row['ranking']):<5} {row['variant']:<28} "
                  f"{row['confidence']:.1f}%{'':<6} {row['status']}")

        return df_clean

    except Exception as e:
        logging.error(f"Erreur lecture résultats AI-MARRVEL : {e}")
        print(f"  [ERREUR] Lecture résultats AI-MARRVEL : {e}")
        return pd.DataFrame()


def lancer_aimarrvel(vcf_path: str, hpo_codes: list,
                     run_id: str = "patient") -> pd.DataFrame:
    """
    Intègre AI-MARRVEL dans le pipeline :
    1. Vérifie si les résultats existent déjà (mode rapide)
    2. Si non → affiche les instructions pour WSL et passe à la suite

    NOTE : AI-MARRVEL est lancé manuellement dans WSL AVANT main.py
    pour éviter les problèmes de timeout subprocess Windows→WSL.
    """
    logging.info("ETAPE 4 — AI-MARRVEL")
    print()
    print("=" * 60)
    print("ÉTAPE 4 — AI-MARRVEL (résultats pré-calculés)")
    print("=" * 60)

    #chemins depuis .env
    hpo_file   = os.path.join(AGENT_DIR, "donnees", "hpo_aimarrvel.txt")
    outdir     = os.path.join(AURORA_RESULTS_DIR, f"aimarrvel_{run_id}")
    csv_path   = os.path.join(
        outdir, run_id, "prediction", "conf_4Model",
        f"{run_id}_default_predictions.csv"
    )

    #Préparer le fichier HPO compatible ──────────────
    preparer_hpo_aimarrvel(hpo_codes, hpo_file)

    #Vérifier si résultats déjà disponibles ──────────
    if os.path.exists(chemin_long(csv_path)):
        logging.info("AI-MARRVEL : résultats disponibles → lecture directe")
        print("  AI-MARRVEL : résultats trouvés → lecture directe ✅")
        return lire_resultats_aimarrvel(outdir, run_id)

    # Résultats non trouvés → instructions WSL ────────
    # ref_ver hg38 
    hpo_wsl    = "/mnt/c/agent_variants/donnees/hpo_aimarrvel.txt"
    vcf_wsl    = vcf_path.replace("C:\\", "/mnt/c/").replace("\\", "/")
    outdir_wsl = f"/mnt/c/agent_variants/resultats/aimarrvel_{run_id}"
    work_wsl   = AIMARRVEL_WORK.replace("\\", "/")
    if not work_wsl.startswith("/mnt"):
        work_wsl = work_wsl.replace("E:", "/mnt/e")

    msg = f"""
  ⚠️  Résultats AI-MARRVEL non trouvés.

  Lance dans WSL AVANT de relancer main.py :
  ─────────────────────────────────────────────────────
  sudo mount -t drvfs E: /mnt/e
  sudo ln -sf {AIMARRVEL_REF} /ref_data
  cd /mnt/c/AI_MARRVEL
  nextflow run main.nf \\
    -profile docker \\
    -c conf/custom.config \\
    -resume \\
    --input_vcf {vcf_wsl} \\
    --input_hpo {hpo_wsl} \\
    --ref_ver hg38 \\
    --ref_dir /ref_data \\
    --outdir {outdir_wsl} \\
    --run_id {run_id} \\
    -w {work_wsl}
  ─────────────────────────────────────────────────────
  Puis relance : python main.py

  Le pipeline continue sans AI-MARRVEL pour cette exécution.
"""
    print(msg)
    logging.warning(
        f"AI-MARRVEL : résultats non trouvés dans {csv_path} — "
        f"pipeline continue sans AI-MARRVEL"
    )
    return pd.DataFrame()


def get_top1_aimarrvel(df_results: pd.DataFrame) -> dict:
    """
    Retourne le variant #1 d'AI-MARRVEL sous forme de dict exploitable.
    Retourne un dict vide si aucun résultat disponible.
    """
    if df_results is None or df_results.empty:
        return {}

    top1  = df_results.iloc[0]
    parts = str(top1['variant']).split('_')

    return {
        'variant':    str(top1['variant']),
        'chrom':      normaliser_chrom(parts[0]) if len(parts) > 0 else '?',
        'pos':        parts[1] if len(parts) > 1 else '?',
        'ref':        parts[2] if len(parts) > 2 else '?',
        'alt':        parts[3] if len(parts) > 3 else '?',
        'gene':       str(top1.get('gene', 'UNKNOWN')),
        'ranking':    int(top1['ranking']),
        'confidence': float(top1['confidence']),
        'status':     str(top1['status']),
    }


def get_resume_aimarrvel(df_results: pd.DataFrame, run_id: str) -> str:
    """
    Retourne un résumé textuel des résultats AI-MARRVEL
    pour inclusion dans le prompt LLM.
    """
    if df_results is None or df_results.empty:
        return "  AI-MARRVEL : non exécuté pour cette analyse."

    lignes = []
    for _, row in df_results.head(5).iterrows():
        lignes.append(
            f"  #{int(row['ranking'])} {row['variant']} | "
            f"Confiance: {row['confidence']:.1f}% | {row['status']}"
        )
    return "\n".join(lignes)


# ══════════════════════════════════════════════════════
# TEST DIRECT
# ══════════════════════════════════════════════════════
if __name__ == "__main__":
    print("=== Test lecture résultats AI-MARRVEL ===\n")

    outdir_test = os.path.join(AURORA_RESULTS_DIR, "aimarrvel_patient_patient")
    run_id_test = "patient_patient"

    df = lire_resultats_aimarrvel(outdir_test, run_id_test)

    if not df.empty:
        print(f"\nTop-1 : {get_top1_aimarrvel(df)}")
        print(f"\nRésumé :\n{get_resume_aimarrvel(df, run_id_test)}")
    else:
        print("Aucun résultat trouvé — vérifier le chemin.")