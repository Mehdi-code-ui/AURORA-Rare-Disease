# ─────────────────────────────────────────────────────
# benchmark/verifier_phenopackets.py — Confronte les 300 cas a leur phenopacket
# d'origine (lecture seule).
#
# Pour chaque cas de benchmark_index_300.json : retrouve le phenopacket source
# (par son identifiant), liste TOUS ses variants causaux avec leur zygosite,
# le sexe du patient, et compare avec le genotype ecrit dans notre VCF
# (verification_vcfs.csv, produit par verifier_vcfs.py).
#
# Usage (CMD) :
#   cd /d C:\agent_variants\benchmark
#   python verifier_phenopackets.py <dossier_phenopacket_store>
# Exemple :
#   python verifier_phenopackets.py C:\phenopacket-store\notebooks
# Sorties : verification_phenopackets.csv + resume a l'ecran.
# ─────────────────────────────────────────────────────

import csv
import json
import os
import sys
from collections import Counter

ICI      = os.path.dirname(os.path.abspath(__file__))
INDEX    = os.path.join(ICI, "benchmark_index_300.json")
VERIF    = os.path.join(ICI, "verification_vcfs.csv")
SORTIE   = os.path.join(ICI, "verification_phenopackets.csv")


def cle(identifiant):
    """Meme transformation que generate_vcfs.py pour construire run_id."""
    return str(identifiant).replace("/", "_").replace(" ", "_")[:60]


def norm_chrom(c):
    c = str(c).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return {"23": "X", "24": "Y", "25": "MT", "M": "MT"}.get(c.upper(), c.upper())


def indexer_phenopackets(racine):
    """run_id -> liste des chemins de phenopackets ayant cet identifiant."""
    trouves = {}
    n = 0
    for dossier, _, fichiers in os.walk(racine):
        for nom in fichiers:
            if not nom.endswith(".json"):
                continue
            chemin = os.path.join(dossier, nom)
            try:
                with open(chemin, encoding="utf-8") as f:
                    pp = json.load(f)
            except Exception:
                continue
            if not isinstance(pp, dict) or "id" not in pp or "interpretations" not in pp:
                continue
            n += 1
            trouves.setdefault(cle(pp["id"]), []).append(chemin)
    print(f"Phenopackets lus : {n}")
    return trouves


def variants_du_phenopacket(pp):
    """Tous les variants des interpretations : (gene, chrom, pos, ref, alt, zygosite, assemblage, statut)."""
    out = []
    for interp in pp.get("interpretations", []):
        diag = interp.get("diagnosis", {})
        for gi in diag.get("genomicInterpretations", []):
            vi = gi.get("variantInterpretation", {})
            vd = vi.get("variationDescriptor", {})
            rec = vd.get("vcfRecord", {}) or {}
            out.append({
                "gene":       (vd.get("geneContext") or {}).get("symbol", ""),
                "chrom":      norm_chrom(rec.get("chrom", "")) if rec else "",
                "pos":        str(rec.get("pos", "")),
                "ref":        str(rec.get("ref", "")).upper(),
                "alt":        str(rec.get("alt", "")).upper(),
                "assemblage": rec.get("genomeAssembly", ""),
                "zygosite":   (vd.get("allelicState") or {}).get("label", "<absente>"),
                "statut":     gi.get("interpretationStatus", ""),
                "acmg":       vi.get("acmgPathogenicityClassification", ""),
            })
    return out


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage : python verifier_phenopackets.py <dossier_phenopacket_store>")
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)
    gt_vcf = {}
    if os.path.exists(VERIF):
        with open(VERIF, encoding="utf-8") as f:
            gt_vcf = {l["run_id"]: l.get("gt_causal", "") for l in csv.DictReader(f)}
    else:
        print("⚠️ verification_vcfs.csv absent : lance d'abord verifier_vcfs.py")

    pps = indexer_phenopackets(sys.argv[1])
    lignes, categories = [], Counter()
    for cas in index:
        rid = cas["run_id"]
        l = {"run_id": rid, "gene_index": cas.get("gene"), "gt_vcf": gt_vcf.get(rid, "")}
        chemins = pps.get(rid, [])
        if not chemins:
            l["categorie"] = "phenopacket_introuvable"
        else:
            with open(chemins[0], encoding="utf-8") as f:
                pp = json.load(f)
            vs = variants_du_phenopacket(pp)
            sexe = (pp.get("subject") or {}).get("sex", "<absent>")
            idx_c, idx_p = norm_chrom(cas["chrom"]), str(cas["pos"])
            ce_variant = [v for v in vs if v["chrom"] == idx_c and v["pos"] == idx_p]
            genes = sorted({v["gene"] for v in vs if v["gene"]})
            zyg = ce_variant[0]["zygosite"] if ce_variant else "<variant non retrouve>"
            l.update(phenopacket=os.path.basename(chemins[0]), doublons=len(chemins) - 1,
                     sexe=sexe, nb_variants=len(vs), genes=";".join(genes),
                     zygosite_phenopacket=zyg,
                     tous_variants=" | ".join(f"{v['gene']} {v['chrom']}:{v['pos']} {v['ref'][:10]}>{v['alt'][:10]} "
                                               f"[{v['zygosite']}]" for v in vs))
            z = zyg.lower()
            attendu = ("1/1" if z in ("homozygous", "hemizygous") else
                       "0/1" if z == "heterozygous" else "?")
            l["gt_attendu"] = attendu
            if not ce_variant:
                l["categorie"] = "variant_index_absent_du_phenopacket"
            elif len(genes) > 1:
                l["categorie"] = "plusieurs_genes"
            elif len(vs) >= 2:
                l["categorie"] = "plusieurs_variants_meme_gene"   # ex. heterozygote composite
            elif attendu == "?":
                l["categorie"] = "zygosite_non_standard"
            elif l["gt_vcf"] and l["gt_vcf"] != attendu:
                l["categorie"] = "GT_VCF_DIFFERENT"
            else:
                l["categorie"] = "coherent"
        categories[l["categorie"]] += 1
        lignes.append(l)

    champs = ["run_id", "gene_index", "categorie", "gt_vcf", "gt_attendu", "zygosite_phenopacket",
              "sexe", "nb_variants", "genes", "tous_variants", "phenopacket", "doublons"]
    with open(SORTIE, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=champs, extrasaction="ignore")
        w.writeheader()
        w.writerows(lignes)

    print("\nCategories :")
    for k, v in categories.most_common():
        print(f"  {k:40s} {v}")
    print(f"\nZygosite (phenopacket) x GT (VCF) :")
    for (z, g), n in Counter((l.get("zygosite_phenopacket", "-"), l["gt_vcf"]) for l in lignes).most_common():
        print(f"  {z:25s} {g:5s} {n}")
    print(f"\nSexe : {dict(Counter(l.get('sexe', '-') for l in lignes))}")
    print(f"\nDetail par cas : {SORTIE}")


if __name__ == "__main__":
    main()
