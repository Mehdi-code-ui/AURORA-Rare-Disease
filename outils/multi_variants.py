# ─────────────────────────────────────────────────────
# outils/multi_variants.py — Pipeline en entonnoir
# Exomiser VCF complet → ex-aequo individuel → Top-K
# Thèse BAADECHE Abdelhadi — Approche B
# ─────────────────────────────────────────────────────

import os
import sys
import time
from dotenv import load_dotenv

# FIX Bug 2 — chemin depuis .env au lieu de hardcodé
load_dotenv()
sys.path.insert(0, os.getenv("AGENT_DIR", r"C:\agent_variants"))


# FIX Bug 1 — assembly par défaut GRCh38 (cohérent avec benchmark)
def analyser_top_k(chemin_vcf, codes_hpo, k=5, assembly="GRCh38", sex="UNKNOWN"):
    """
    Pipeline en entonnoir :
    1. Exomiser VCF complet → Top-K gènes (rapide)
    2. Variants ex-aequo du gène #1 → Exomiser individuel
    3. Retourne Top-K avec scores précis
    """
    from outils.exomiser import (lancer_exomiser_vcf_complet,
                                  analyser_variants_individuels)

    # ── Étape 1 — Exomiser VCF complet ──────────────
    print(f"  → Etape 1 : Exomiser VCF complet (assembly={assembly})...")
    t0 = time.time()
    top_genes = lancer_exomiser_vcf_complet(chemin_vcf, codes_hpo,
                                             k=50, assembly=assembly, sex=sex)

    # Afficher Top-5 gènes suspects
    genes_uniques = []
    genes_vus = set()
    for v in top_genes:
        if v["gene"] not in genes_vus:
            genes_uniques.append(v)
            genes_vus.add(v["gene"])
        if len(genes_uniques) == 5:
            break

    print(f"\n{'='*55}")
    print(f"  → {len(genes_uniques)} gènes suspects identifiés "
          f"en {round(time.time()-t0, 1)}s")
    print(f"TOP 5 GENES SUSPECTS (Exomiser)")
    print(f"{'='*55}")
    for rang, g in enumerate(genes_uniques, 1):
        print(f"  #{rang} Gene: {g['gene']} | "
              f"Score: {g['combined_score']} | "
              f"Maladie: {g.get('top_disease', '?')[:50]}")
    print(f"{'='*55}\n")

    if not top_genes:
        return []

    # FIX Zygosity v2 — genotype de CHAQUE variant lu dans le VCF du patient
    from outils.vcf_utils import zygosite_depuis_vcf
    for v in top_genes:
        v["zygosity"] = zygosite_depuis_vcf(chemin_vcf, v["chrom"], v["pos"], sex=sex)

    # ── Étape 2 — Identifier variants ex-aequo du gène #1 ──
    gene_top1  = top_genes[0]["gene"]
    score_top1 = top_genes[0]["combined_score"]

    variants_exaequo = [
        v for v in top_genes
        if v["gene"] == gene_top1
        and v["combined_score"] == score_top1
    ]

    print(f"\n  → Gène #1 : {gene_top1} "
          f"({len(variants_exaequo)} variants ex-aequo score={score_top1})")

    # ── Étape 3 — Exomiser individuel sur variants ex-aequo ──
    if len(variants_exaequo) > 1:
        print(f"  → Etape 2 : Exomiser individuel sur "
              f"{len(variants_exaequo)} variants ex-aequo...")
        top_individuels = analyser_variants_individuels(
            variants_exaequo, codes_hpo, assembly=assembly)  # GT de chaque variant lu dans le VCF

        if top_individuels:
            autres = [v for v in top_genes
                      if not (v["gene"] == gene_top1
                              and v["combined_score"] == score_top1)]
            top_final = top_individuels + autres
        else:
            top_final = top_genes
    else:
        print(f"  → Pas d'ex-aequo — variant #1 unique")
        top_final = top_genes

    # ── Affichage Top-K ─────────────────────────────
    top_k = top_final[:k]
    print(f"\n{'='*55}")
    print(f"TOP {k} VARIANTS PATHOGENES")
    print(f"{'='*55}")
    for rang, v in enumerate(top_k, 1):
        score = v.get("combined_score_ind", v.get("combined_score", 0))
        acmg  = v.get("acmg", "?")
        effet = v.get("variant_effect", "?")
        print(f"  #{rang} chr{v['chrom']}:{v['pos']} "
              f"{v['ref']}>{v['alt']} | "
              f"Gene: {v['gene']} | "
              f"Score: {score} | "
              f"ACMG: {acmg} | "
              f"Effet: {effet}")

    return top_k


if __name__ == "__main__":
    codes_hpo  = ["HP:0003002", "HP:0100615"]
    chemin_vcf = r"C:\agent_variants\donnees\patient_multi.vcf"
    top_k = analyser_top_k(chemin_vcf, codes_hpo, k=5)
