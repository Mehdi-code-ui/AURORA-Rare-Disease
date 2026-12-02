# ─────────────────────────────────────────────────────
# benchmark/verifier_vcfs.py — Controle des VCF du benchmark (lecture seule)
#
# Pour chaque cas de benchmark_index_300.json, retrouve le variant causal dans
# son VCF et releve : present ou non, genotype (GT), QUAL, nombre de variants,
# chromosomes presents, genotypes phases. Compte aussi les valeurs de zygosite
# des fichiers de cas sources donnes en argument.
#
# Usage (CMD) :
#   cd /d C:\agent_variants\benchmark
#   python verifier_vcfs.py phenopacket_100cases.json [autre_fichier_cas.json ...]
# Sorties : verification_vcfs.csv + resume a l'ecran. Ne modifie aucun fichier.
# ─────────────────────────────────────────────────────

import csv
import json
import os
import sys
from collections import Counter

ICI   = os.path.dirname(os.path.abspath(__file__))
INDEX = os.path.join(ICI, "benchmark_index_300.json")


def chemin_local(p):
    """/mnt/c/... (WSL) -> C:\\... ; sinon inchange. Essaie aussi benchmark\\vcfs\\<nom>."""
    if p.startswith("/mnt/") and len(p) > 6:
        p = p[5].upper() + ":" + p[6:].replace("/", os.sep)
    if not os.path.exists(p):
        alt = os.path.join(ICI, "vcfs", os.path.basename(p.replace("\\", "/")))
        if os.path.exists(alt):
            return alt
    return p


def norm_chrom(c):
    c = str(c).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return {"23": "X", "24": "Y", "25": "MT", "M": "MT"}.get(c.upper(), c.upper())


def lire_vcf(chemin, chrom, pos, ref, alt):
    trouve, n, chroms, phases, gts_fond = None, 0, Counter(), 0, Counter()
    with open(chemin, encoding="utf-8", errors="replace") as f:
        for ligne in f:
            if ligne.startswith("#"):
                continue
            p = ligne.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            n += 1
            c = norm_chrom(p[0])
            chroms[c] += 1
            gt = p[9].split(":")[0]
            if "|" in gt:
                phases += 1
            if c == chrom and p[1] == str(pos) and p[3].upper() == ref and p[4].upper() == alt:
                trouve = {"gt": gt, "qual": p[5], "format": p[8], "echantillon": p[9]}
            else:
                gts_fond[gt] += 1
    return trouve, n, chroms, phases, gts_fond


def zygosites_sources(fichiers):
    for fic in fichiers:
        with open(fic, encoding="utf-8") as f:
            cas = json.load(f)
        if isinstance(cas, dict):
            cas = cas.get("cases") or cas.get("cas") or list(cas.values())
        cles = Counter(k for c in cas for k in c)
        vals = Counter(str(c.get("zygosity", "<ABSENT>")) for c in cas)
        print(f"\n{os.path.basename(fic)} : {len(cas)} cas")
        print(f"  champs : {dict(cles)}")
        print(f"  valeurs de 'zygosity' : {dict(vals)}")
        print("  -> genotype ecrit par generate_vcfs.py : 0/1 si la valeur vaut exactement "
              "'heterozygous' ou si le champ est absent ; 1/1 pour toute autre valeur")


def main():
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)
    print(f"Index : {len(index)} cas | champs : {sorted(index[0].keys())}")

    lignes, absents, manquants = [], 0, 0
    gt_causal, qual_causal, qual_fond_ok = Counter(), Counter(), True
    tot_phases, tot_chroms, tot_gts_fond = 0, Counter(), Counter()
    for cas in index:
        chemin = chemin_local(cas.get("vcf", ""))
        chrom = norm_chrom(cas["chrom"])
        ref, alt = str(cas["ref"]).upper(), str(cas["alt"]).upper()
        l = {"run_id": cas["run_id"], "gene": cas.get("gene"), "chrom": chrom, "pos": cas["pos"],
             "ref": ref[:30], "alt": alt[:30], "vcf_trouve": os.path.exists(chemin)}
        if not os.path.exists(chemin):
            manquants += 1
            lignes.append(l)
            continue
        t, n, chroms, phases, gts_fond = lire_vcf(chemin, chrom, cas["pos"], ref, alt)
        tot_phases += phases
        tot_chroms.update(chroms.keys())
        tot_gts_fond.update(gts_fond)
        l.update(nb_variants=n, chromosomes_fond=",".join(sorted(chroms, key=lambda c: (len(c), c))),
                 gt_phases=phases)
        if t is None:
            absents += 1
            l["causal_present"] = False
        else:
            gt_causal[t["gt"]] += 1
            qual_causal[t["qual"]] += 1
            l.update(causal_present=True, gt_causal=t["gt"], qual_causal=t["qual"],
                     echantillon_causal=t["echantillon"])
        lignes.append(l)

    sortie = os.path.join(ICI, "verification_vcfs.csv")
    champs = ["run_id", "gene", "chrom", "pos", "ref", "alt", "vcf_trouve", "causal_present",
              "gt_causal", "qual_causal", "echantillon_causal", "nb_variants", "gt_phases",
              "chromosomes_fond"]
    with open(sortie, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=champs, extrasaction="ignore")
        w.writeheader()
        w.writerows(lignes)

    print(f"\nVCF introuvables          : {manquants}")
    print(f"Variant causal absent     : {absents}")
    print(f"GT du variant causal      : {dict(gt_causal)}")
    print(f"QUAL du variant causal    : {dict(qual_causal)}")
    print(f"GT des variants de fond   : {dict(tot_gts_fond.most_common(8))}")
    print(f"GT phases (|) au total    : {tot_phases}")
    print(f"Chromosomes vus           : {sorted(tot_chroms, key=lambda c: (len(c), c))}")
    print(f"Causal par chromosome X/Y/MT : "
          f"{dict(Counter(l['chrom'] for l in lignes if l['chrom'] in ('X', 'Y', 'MT')))}")
    print(f"\nDetail par cas : {sortie}")

    if len(sys.argv) > 1:
        zygosites_sources(sys.argv[1:])


if __name__ == "__main__":
    main()
