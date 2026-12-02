# ─────────────────────────────────────────────────────────────
# benchmark/mesurer_exomiser_brut.py — Exomiser seul, sans le departage d'AURORA
#
# Pourquoi : dans le pipeline, analyser_top_k (outils/multi_variants.py) reordonne
# les variants ex-aequo du gene classe 1er par Exomiser (Exomiser relance sur chaque
# variant, tri par classe ACMG puis score individuel). Le benchmark note Exomiser sur
# top_k[0], donc APRES ce reordonnancement. Ce script mesure Exomiser brut :
# meme VCF, memes codes HPO valides, meme sexe, memes reglages, et compare son
# top-1 brut au top-1 "Exomiser" enregistre dans le CSV d'un run.
#
# Top-1 brut = premier variant du gene classe 1er dans la sortie JSON d'Exomiser
# (ordre d'Exomiser, sans aucun reordonnancement), via lancer_exomiser_vcf_complet.
#
# N'appelle ni le LLM, ni AI-MARRVEL, ni LIRICAL, ni NCBI. Ne modifie aucun fichier
# du pipeline. Reprise possible : les cas deja presents dans le CSV de sortie sont sautes.
#
# Usage : python mesurer_exomiser_brut.py <csv_d_un_run> [n_cas] [--nouveau]
#   --nouveau : ignore un fichier de sortie existant et en cree un autre
#   ex.   python mesurer_exomiser_brut.py benchmark_results_20261124_184700.csv
# Sortie : exomiser_brut_<date>.csv + resume a l'ecran et dans exomiser_brut_<date>.log
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import csv
import glob
import json
import logging
import os
import sys
from datetime import datetime

from dotenv import load_dotenv

load_dotenv()

AGENT_DIR     = os.getenv("AGENT_DIR", r"C:\agent_variants")
BENCHMARK_DIR = os.getenv("BENCHMARK_DIR", os.path.join(AGENT_DIR, "benchmark"))
INDEX_FILE    = os.path.join(BENCHMARK_DIR, "benchmark_index_300.json")
sys.path.insert(0, AGENT_DIR)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from outils.exomiser import lancer_exomiser_vcf_complet, statut_exomiser  # noqa: E402
from outils.hpo_converter import valider_codes_hpo                         # noqa: E402
from scoring import variant_egal, gene_egal, parse_variant, rang_variant   # noqa: E402


def convertir_vcf_path(vcf_linux):
    """/mnt/c/... -> C:\\... (copie exacte de run_benchmark.py, sans l'importer :
    l'importer lancerait sa configuration de journal)."""
    import re
    vcf = re.sub(r'^/mnt/([a-zA-Z])/', lambda m: m.group(1).upper() + ':\\', vcf_linux)
    return vcf.replace('/', '\\') if os.name == "nt" else vcf_linux

CHAMPS = ["run_id", "gene_causal", "verite",
          "brut_top1_gene", "brut_top1_variant", "brut_variant_r1", "brut_gene_r1",
          "brut_rang_variant", "departage_declenche", "nb_exaequo_gene1",
          "aurora_exo_top1_variant", "aurora_exo_variant_r1",
          "top1_different", "meme_gene1", "statut_exomiser", "erreur"]


def _vstr(v):
    return f"{v.get('chrom', '')}:{v.get('pos', '')}:{v.get('ref', '')}:{v.get('alt', '')}" if v else ""


def main():
    nouveau = "--nouveau" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--nouveau"]
    if not args:
        sys.exit("Usage : python mesurer_exomiser_brut.py <csv_d_un_run> [n_cas]")
    csv_run = args[0] if os.path.isabs(args[0]) else os.path.join(BENCHMARK_DIR, args[0])
    n_cas = int(args[1]) if len(args) > 1 else None

    with open(csv_run, encoding="utf-8") as f:
        run = {r["run_id"]: r for r in csv.DictReader(f)}
    with open(INDEX_FILE, encoding="utf-8") as f:
        index = json.load(f)
    if n_cas:
        index = index[:n_cas]

    # Reprise : dernier fichier de sortie existant, sinon nouveau
    existants = sorted(glob.glob(os.path.join(BENCHMARK_DIR, "exomiser_brut_*.csv")))
    sortie = existants[-1] if existants and not nouveau else \
        os.path.join(BENCHMARK_DIR, f"exomiser_brut_{datetime.now():%Y%m%d_%H%M%S}.csv")
    deja = {}
    if os.path.exists(sortie):
        with open(sortie, encoding="utf-8") as f:
            deja = {r["run_id"]: r for r in csv.DictReader(f)}
    journal = sortie.replace(".csv", ".log")
    logging.basicConfig(filename=journal, level=logging.INFO, encoding="utf-8",
                        format="[%(asctime)s] %(message)s", datefmt="%H:%M:%S")
    logging.getLogger().addHandler(logging.StreamHandler())
    logging.info(f"CSV du run compare : {csv_run}")
    logging.info(f"Sortie : {sortie} ({len(deja)} cas deja faits)")

    nouveau_fichier = not os.path.exists(sortie)
    with open(sortie, "a", newline="", encoding="utf-8") as fo:
        w = csv.DictWriter(fo, fieldnames=CHAMPS)
        if nouveau_fichier:
            w.writeheader()
        for i, cas in enumerate(index, 1):
            rid = cas["run_id"]
            if rid in deja:
                continue
            verite = {"chrom": cas["chrom"], "pos": cas["pos"],
                      "ref": cas.get("ref", ""), "alt": cas.get("alt", "")}
            ligne = {k: "" for k in CHAMPS}
            ligne.update(run_id=rid, gene_causal=cas["gene"], verite=_vstr(verite))
            try:
                codes_hpo, _ = valider_codes_hpo(cas["hpos"])          # meme validation qu'au run
                liste = lancer_exomiser_vcf_complet(convertir_vcf_path(cas["vcf"]), codes_hpo,
                                                    k=50, assembly="GRCh38",
                                                    sex=cas.get("sex", "UNKNOWN"))
                ligne["statut_exomiser"] = statut_exomiser[0] or "ok"
                if liste:
                    t1 = liste[0]
                    exaequo = [v for v in liste if v["gene"] == t1["gene"]
                               and v["combined_score"] == t1["combined_score"]]
                    ligne.update(
                        brut_top1_gene=t1["gene"], brut_top1_variant=_vstr(t1),
                        brut_variant_r1=int(variant_egal(t1, verite)),
                        brut_gene_r1=int(gene_egal(t1["gene"], cas["gene"])),
                        brut_rang_variant=rang_variant(liste, verite),
                        departage_declenche=int(len(exaequo) > 1),
                        nb_exaequo_gene1=len(exaequo))
                else:
                    ligne.update(brut_variant_r1=0, brut_gene_r1=0, departage_declenche=0)
            except Exception as e:
                ligne["erreur"] = str(e)[:150]

            r = run.get(rid, {})
            ligne["aurora_exo_top1_variant"] = r.get("exomiser_top1_variant", "")
            ligne["aurora_exo_variant_r1"] = r.get("exomiser_variant_r1", "")
            a = parse_variant(ligne["aurora_exo_top1_variant"])
            b = parse_variant(ligne["brut_top1_variant"])
            ligne["top1_different"] = int(bool(a or b) and not (a and b and variant_egal(a, b)))
            ligne["meme_gene1"] = int(gene_egal(ligne["brut_top1_gene"], r.get("exomiser_top1_gene", "")))
            w.writerow(ligne)
            fo.flush()
            deja[rid] = ligne
            logging.info(f"{i}/{len(index)} {rid} | brut={ligne['brut_variant_r1']} "
                         f"aurora_exo={ligne['aurora_exo_variant_r1']} "
                         f"departage={ligne['departage_declenche']} different={ligne['top1_different']}")

    # ── Resume ───────────────────────────────────────────────
    lignes = [deja[c["run_id"]] for c in index if c["run_id"] in deja]
    n = len(lignes)
    s = lambda k: sum(1 for l in lignes if str(l[k]) == "1")
    logging.info("\n" + "=" * 60)
    logging.info(f"RESUME sur {n} cas")
    logging.info(f"  Exomiser brut          : variant {s('brut_variant_r1')}/{n} | gene {s('brut_gene_r1')}/{n}")
    logging.info(f"  Exomiser dans le run   : variant {s('aurora_exo_variant_r1')}/{n}")
    logging.info(f"  Departage declenche    : {s('departage_declenche')} cas")
    logging.info(f"  Top-1 different        : {s('top1_different')} cas")
    incoh = [l["run_id"] for l in lignes if l["brut_top1_gene"] and str(l["meme_gene1"]) != "1"]
    logging.info(f"  Gene 1er different (incoherence, doit etre 0) : {len(incoh)} {incoh[:10]}")
    for l in lignes:
        if str(l["top1_different"]) == "1":
            logging.info(f"    {l['run_id']} ({l['gene_causal']}) : brut {l['brut_top1_variant']} "
                         f"[{l['brut_variant_r1']}] -> run {l['aurora_exo_top1_variant']} "
                         f"[{l['aurora_exo_variant_r1']}]")
    erreurs = [l["run_id"] for l in lignes if l["erreur"]]
    logging.info(f"  Erreurs : {len(erreurs)} {erreurs[:10]}")
    logging.info(f"  CSV : {sortie}")


if __name__ == "__main__":
    main()
