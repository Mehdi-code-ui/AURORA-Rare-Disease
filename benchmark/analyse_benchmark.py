# ─────────────────────────────────────────────────────────────
# benchmark/analyse_benchmark.py — Statistiques du benchmark AURORA
#
# Recalcule TOUS les scores a partir des colonnes brutes des CSV
# (variants proposes + verite terrain) avec benchmark/scoring.py :
# les statistiques publiees sont reproductibles depuis les donnees.
# Bibliotheque standard uniquement.
#
# Usage :
#   python analyse_benchmark.py --complet run1.csv run2.csv run3.csv \
#          [--ablation A=ablA.csv B=ablB.csv C=ablC.csv D=ablD.csv] [--sortie analyse]
#          [--phenopackets verification_phenopackets.csv]
# Produit : <sortie>/rapport_analyse.md et <sortie>/resultats_par_cas.csv
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import argparse
import csv
import math
import os
import statistics
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scoring import variant_egal, gene_egal, parse_variant, norm_chrom  # noqa: E402

OUTILS = (("exomiser", "Exomiser"), ("aimarrvel", "AI-MARRVEL"), ("agent", "AURORA agent"))


# ══════════════════════════════════════════════════
# Chargement et re-scoring
# ══════════════════════════════════════════════════
def _score(ligne, outil, niveau):
    """1 / 0 / None (non evaluable). Recalcule depuis les colonnes brutes ;
    la colonne pre-calculee ne sert qu'a savoir si l'outil etait evaluable (-1)."""
    pre = ligne.get(f"{outil}_{niveau}_r1", ligne.get(f"{outil}_r1", ""))   # compatibilite anciens CSV
    if str(pre).strip() == "-1":
        return None
    verite = {"chrom": ligne["chrom"], "pos": ligne["pos"], "ref": ligne["ref"], "alt": ligne["alt"]}
    if niveau == "variant":
        v = parse_variant(ligne.get(f"{outil}_top1_variant" if outil != "agent" else "agent_variant"))
        return int(bool(v) and variant_egal(v, verite))
    g = ligne.get(f"{outil}_top1_gene" if outil != "agent" else "agent_gene")
    return int(gene_egal(g, ligne["gene_causal"]))


def charger(chemin):
    if not os.path.exists(chemin) and os.path.exists(chemin + ".csv"):
        chemin += ".csv"
    if not os.path.exists(chemin):
        sys.exit(f"❌ Fichier introuvable : {chemin}\n   (lancez la commande depuis le dossier qui contient "
                 f"les CSV, ou donnez le chemin complet avec l'extension .csv)")
    with open(chemin, encoding="utf-8") as f:
        lignes = list(csv.DictReader(f))
    for l in lignes:
        for outil, _ in OUTILS:
            for niveau in ("variant", "gene"):
                l[f"S_{outil}_{niveau}"] = _score(l, outil, niveau)
        try:
            l["conf"] = int(l.get("llm_confidence", -1))
        except ValueError:
            l["conf"] = -1
    return lignes


# ══════════════════════════════════════════════════
# Statistiques
# ══════════════════════════════════════════════════
def taux(lignes, cle):
    v = [l[cle] for l in lignes if l[cle] is not None]
    return (sum(v), len(v))


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    e = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - e), 100 * (c + e))


def fmt(k, n, ic=True):
    if n == 0:
        return "n/a"
    s = f"{k}/{n} ({100*k/n:.1f}%"
    if ic:
        a, b = wilson(k, n)
        s += f", 95% CI {a:.1f}–{b:.1f}"
    return s + ")"


def mcnemar_exact(b, c):
    """Test de McNemar exact (binomial bilateral) sur les paires discordantes."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def auroc(positifs, negatifs):
    """AUROC (statistique de Mann-Whitney), ex aequo comptes 0,5."""
    if not positifs or not negatifs:
        return float("nan")
    s = sum(1.0 if p > q else 0.5 if p == q else 0.0 for p in positifs for q in negatifs)
    return s / (len(positifs) * len(negatifs))


def est_x_mt(l):
    return norm_chrom(l["chrom"]) in ("X", "Y", "MT")


# ══════════════════════════════════════════════════
# Rapport
# ══════════════════════════════════════════════════
def analyser(fichiers_complets, ablations, sortie, phenopackets=None):
    runs = [charger(f) for f in fichiers_complets]
    noms_runs = [f"Run {i+1}" for i in range(len(runs))]
    ids = [l["run_id"] for l in runs[0]]
    for r in runs[1:]:
        if [l["run_id"] for l in r] != ids:
            sys.exit("Les CSV complets ne contiennent pas les memes cas dans le meme ordre.")
    par_id = [{l["run_id"]: l for l in r} for r in runs]
    M = []

    M.append("# AURORA — benchmark analysis\n")
    M.append(f"Cases: {len(ids)} | complete-pipeline runs: {len(runs)} | "
             f"ablations: {', '.join(sorted(ablations)) or 'none'}\n")
    M.append("Scoring (benchmark/scoring.py), identical for all tools: **variant-level** = chromosome, "
             "position, REF and ALT identical to the truth after normalisation (minimal allele "
             "representation, chromosome naming); **gene-level** = identical gene symbol (no aliases). "
             "A tool that was run but returned no result counts as a failure for that case; "
             "only a tool not used in a configuration (ablation) is excluded from its denominator.\n")

    # 1. Recall@1 par run
    M.append("## 1. Recall@1 per run\n")
    M.append("| Run | Tool | Variant-level | Gene-level |\n|---|---|---|---|")
    pourcent = {(o, n): [] for o, _ in OUTILS for n in ("variant", "gene")}
    for nom, r in zip(noms_runs, runs):
        for o, lab in OUTILS:
            kv, nv = taux(r, f"S_{o}_variant")
            kg, ng = taux(r, f"S_{o}_gene")
            M.append(f"| {nom} | {lab} | {fmt(kv, nv)} | {fmt(kg, ng)} |")
            if nv:
                pourcent[(o, "variant")].append(100 * kv / nv)
            if ng:
                pourcent[(o, "gene")].append(100 * kg / ng)
    if len(runs) > 1:
        M.append("\n**Mean ± SD across runs**\n")
        M.append("| Tool | Variant-level | Gene-level |\n|---|---|---|")
        for o, lab in OUTILS:
            cel = []
            for n in ("variant", "gene"):
                v = pourcent[(o, n)]
                cel.append(f"{statistics.mean(v):.2f} ± {statistics.stdev(v):.2f}%" if len(v) > 1 else "n/a")
            M.append(f"| {lab} | {cel[0]} | {cel[1]} |")

    # 2. Comparaisons par paires (McNemar exact)
    M.append("\n## 2. Pairwise comparisons (variant-level, paired exact McNemar)\n")
    M.append("Each comparison uses only the cases where both tools are evaluable. "
             "p-values are not adjusted for the three comparisons.\n")
    paires_outils = (("agent", "AURORA agent", "exomiser", "Exomiser"),
                     ("agent", "AURORA agent", "aimarrvel", "AI-MARRVEL"),
                     ("exomiser", "Exomiser", "aimarrvel", "AI-MARRVEL"))
    M.append("| Comparison | Run | Paired cases | Only first correct | Only second correct | p-value |\n|---|---|---|---|---|---|")
    for o1, l1, o2, l2 in paires_outils:
        for nom, r in zip(noms_runs, runs):
            paires = [l for l in r if l[f"S_{o1}_variant"] is not None and l[f"S_{o2}_variant"] is not None]
            b_ = [l for l in paires if l[f"S_{o1}_variant"] == 1 and l[f"S_{o2}_variant"] == 0]
            c_ = [l for l in paires if l[f"S_{o1}_variant"] == 0 and l[f"S_{o2}_variant"] == 1]
            M.append(f"| {l1} vs {l2} | {nom} | {len(paires)} | "
                     f"{len(b_)} ({', '.join(l['gene_causal'] for l in b_[:10]) or '–'}{'…' if len(b_) > 10 else ''}) | "
                     f"{len(c_)} ({', '.join(l['gene_causal'] for l in c_[:10]) or '–'}{'…' if len(c_) > 10 else ''}) | "
                     f"{mcnemar_exact(len(b_), len(c_)):.3f} |")

    # 3. Stabilite et echecs
    M.append("\n## 3. Run-to-run stability and failures (agent, variant-level)\n")
    instables, echecs = [], []
    for i in ids:
        res = [p[i]["S_agent_variant"] for p in par_id]
        if len(set(res)) > 1:
            instables.append((i, res))
        elif res[0] == 0:
            echecs.append(i)
    M.append(f"Cases with a different outcome across runs: **{len(instables)}**\n")
    for i, res in instables:
        l = par_id[0][i]
        M.append(f"- {i} ({l['gene_causal']}): " + ", ".join(f"{n}={'✓' if x else '✗'}" for n, x in zip(noms_runs, res))
                 + " — proposals: " + ", ".join(p[i]['agent_gene'] or '–' for p in par_id))
    M.append(f"\nCases failed in every run: **{len(echecs)}**\n")
    if echecs:
        M.append("| Case | Causal gene | Chr | Exomiser top-1 | AI-MARRVEL top-1 | Agent | Errors |\n|---|---|---|---|---|---|---|")
        for i in echecs:
            l = par_id[0][i]
            M.append(f"| {i} | {l['gene_causal']} | {l['chrom']} | {l['exomiser_top1_gene'] or '–'} | "
                     f"{l['aimarrvel_top1_gene'] or '–'} | {l['agent_gene'] or '–'} | {l['erreur'] or '–'} |")

    # 4. Variant vs gene
    M.append("\n## 4. Gene-level vs variant-level disagreements (agent, Run 1)\n")
    dg = [l for l in runs[0] if l["S_agent_gene"] == 1 and l["S_agent_variant"] == 0]
    dv = [l for l in runs[0] if l["S_agent_variant"] == 1 and l["S_agent_gene"] == 0]
    M.append(f"- Correct gene, wrong variant: {len(dg)} " + (f"({', '.join(l['gene_causal'] + ' → ' + l['agent_variant'] for l in dg)})" if dg else ""))
    M.append(f"- Correct variant, different gene symbol (annotation): {len(dv)} " + (f"({', '.join(l['gene_causal'] + ' annotated ' + l['agent_gene'] for l in dv)})" if dv else ""))

    # 5. Confiance LLM
    M.append("\n## 5. LLM confidence vs correctness (pooled runs, variant-level)\n")
    pool = [l for r in runs for l in r if l["conf"] >= 0 and l["S_agent_variant"] is not None]
    pos = [l["conf"] for l in pool if l["S_agent_variant"] == 1]
    neg = [l["conf"] for l in pool if l["S_agent_variant"] == 0]
    M.append(f"Predictions with a confidence value: {len(pool)} (correct {len(pos)}, incorrect {len(neg)}); "
             f"missing confidence: {sum(1 for r in runs for l in r if l['conf'] < 0)}\n")
    if pos:
        M.append(f"- Mean confidence — correct: {statistics.mean(pos):.1f}%, "
                 f"incorrect: {statistics.mean(neg):.1f}%" if neg else f"- Mean confidence — correct: {statistics.mean(pos):.1f}%")
    if pos and neg:
        M.append(f"- AUROC (confidence → correct): {auroc(pos, neg):.3f} (based on {len(neg)} incorrect predictions; "
                 f"the runs share the same cases, so pooled predictions are not independent)")
        for nom, r in zip(noms_runs, runs):
            pr = [l["conf"] for l in r if l["conf"] >= 0 and l["S_agent_variant"] == 1]
            ne = [l["conf"] for l in r if l["conf"] >= 0 and l["S_agent_variant"] == 0]
            M.append(f"  - {nom}: AUROC {auroc(pr, ne):.3f} ({len(ne)} incorrect)" if pr and ne
                     else f"  - {nom}: AUROC not computable")
        M.append("")
    else:
        M.append("- AUROC (confidence → correct): not computable (no " +
                 ("incorrect" if not neg else "correct") + " prediction)\n")
    M.append("| Confidence threshold | Predictions ≥ threshold | Accuracy ≥ threshold | Predictions < threshold | Accuracy < threshold |\n|---|---|---|---|---|")
    for s in (50, 70, 90):
        h = [l for l in pool if l["conf"] >= s]
        b = [l for l in pool if l["conf"] < s]
        M.append(f"| {s}% | {len(h)} | {fmt(sum(l['S_agent_variant'] for l in h), len(h), False)} | "
                 f"{len(b)} | {fmt(sum(l['S_agent_variant'] for l in b), len(b), False)} |")

    # 6. Sensibilite sans X / Y / MT
    M.append("\n## 6. Sensitivity analysis excluding chrX / chrY / mitochondrial cases\n")
    nx = sum(1 for l in runs[0] if est_x_mt(l))
    M.append(f"Excluded cases: {nx}\n")
    M.append("| Run | Tool | Variant-level (all) | Variant-level (autosomal only) |\n|---|---|---|---|")
    for nom, r in zip(noms_runs, runs):
        auto = [l for l in r if not est_x_mt(l)]
        for o, lab in OUTILS:
            M.append(f"| {nom} | {lab} | {fmt(*taux(r, f'S_{o}_variant'), False)} | {fmt(*taux(auto, f'S_{o}_variant'), False)} |")

    # 6b. Sensibilite : cas dont le VCF ne contient qu'une partie du genotype causal
    if phenopackets:
        with open(phenopackets, encoding="utf-8") as f:
            cat = {l["run_id"]: l.get("categorie", "") for l in csv.DictReader(f)}
        manquants = [i for i in ids if i not in cat]
        if manquants:
            sys.exit(f"{phenopackets} : {len(manquants)} cas du benchmark absents (ex. {manquants[0]})")
        exclus = {i for i in ids if cat[i] != "coherent"}
        M.append("\n## 6b. Sensitivity analysis excluding cases whose VCF carries only part of the "
                 "causal genotype\n")
        M.append(f"Excluded cases: {len(exclus)} ({dict(Counter(cat[i] for i in exclus))}). In these "
                 "cases the source phenopacket reports two causal variants in the same gene "
                 "(compound heterozygous), but the benchmark VCF contains only one of them.\n")
        M.append("| Run | Tool | Variant-level (all) | Variant-level (excluded cases removed) | "
                 "Variant-level (excluded cases only) |\n|---|---|---|---|---|")
        for nom, r in zip(noms_runs, runs):
            gard = [l for l in r if l["run_id"] not in exclus]
            seul = [l for l in r if l["run_id"] in exclus]
            for o, lab in OUTILS:
                M.append(f"| {nom} | {lab} | {fmt(*taux(r, f'S_{o}_variant'), False)} | "
                         f"{fmt(*taux(gard, f'S_{o}_variant'), False)} | {fmt(*taux(seul, f'S_{o}_variant'), False)} |")

    # 7. Divergence Exomiser / AI-MARRVEL
    M.append("\n## 7. Cases where Exomiser and AI-MARRVEL disagree (Run 1)\n")
    div = [l for l in runs[0] if l.get("concordance") == "DIVERGENCE"]
    M.append(f"Discordant cases: {len(div)}\n")
    if div:
        M.append("| Tool | Variant-level on discordant cases |\n|---|---|")
        for o, lab in OUTILS:
            M.append(f"| {lab} | {fmt(*taux(div, f'S_{o}_variant'), False)} |")

    # 8. SKE et erreurs
    M.append("\n## 8. SKE verification and technical errors\n")
    for nom, r in zip(noms_runs, runs):
        rethink = sum(1 for l in r if str(l.get("ke_tentatives", "0")).isdigit() and int(l["ke_tentatives"]) > 1)
        chg = sum(1 for l in r if str(l.get("ske_gene_change")) == "1")
        types = {}
        for l in r:
            for e in filter(None, str(l.get("erreur", "")).split(";")):
                types[e] = types.get(e, 0) + 1
        M.append(f"- {nom}: re-analysis triggered in {rethink} cases; final gene changed by SKE in {chg} cases; "
                 f"errors: {', '.join(f'{k}={v}' for k, v in sorted(types.items())) or 'none'}")

    # 9. Ablations
    if ablations:
        M.append("\n## 9. Ablation study\n")
        M.append("Reference for case-level comparison: majority outcome of the complete-pipeline runs.\n")
        M.append("| Configuration | Variant-level | Gene-level | Cases lost vs complete | Cases gained vs complete |\n|---|---|---|---|---|")
        for cfg in sorted(ablations):
            ab = {l["run_id"]: l for l in charger(ablations[cfg])}
            niveau = "gene" if all(l["S_agent_variant"] is None for l in ab.values()) else "variant"
            perdus, gagnes = [], []
            for i, l in ab.items():
                if i not in par_id[0] or l[f"S_agent_{niveau}"] is None:
                    continue
                ref = [p[i][f"S_agent_{niveau}"] for p in par_id if p[i][f"S_agent_{niveau}"] is not None]
                if not ref:
                    continue
                maj = int(sum(ref) * 2 > len(ref))
                if maj == 1 and l[f"S_agent_{niveau}"] == 0:
                    perdus.append(l["gene_causal"])
                elif maj == 0 and l[f"S_agent_{niveau}"] == 1:
                    gagnes.append(l["gene_causal"])
            lv = list(ab.values())
            M.append(f"| {cfg} | {fmt(*taux(lv, 'S_agent_variant'), False)} | {fmt(*taux(lv, 'S_agent_gene'), False)} | "
                     f"{len(perdus)} ({', '.join(perdus[:15])}{'…' if len(perdus) > 15 else ''}) | "
                     f"{len(gagnes)} ({', '.join(gagnes[:15])}{'…' if len(gagnes) > 15 else ''}) |")
        M.append("\nA: candidate lines withheld from the prompt; B: without Exomiser; C: without AI-MARRVEL; "
                 "D: HPO terms only (gene-level scoring only).")

    os.makedirs(sortie, exist_ok=True)
    with open(os.path.join(sortie, "rapport_analyse.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(M) + "\n")

    # Tableau par cas
    with open(os.path.join(sortie, "resultats_par_cas.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        tete = ["run_id", "gene_causal", "chrom", "pos", "ref", "alt"]
        for n in noms_runs:
            tete += [f"{n}_{o}_{niv}" for o, _ in OUTILS for niv in ("variant", "gene")] + [f"{n}_agent_proposal", f"{n}_confidence"]
        w.writerow(tete)
        for i in ids:
            l0 = par_id[0][i]
            ligne = [i, l0["gene_causal"], l0["chrom"], l0["pos"], l0["ref"], l0["alt"]]
            for p in par_id:
                l = p[i]
                ligne += ["" if l[f"S_{o}_{niv}"] is None else l[f"S_{o}_{niv}"] for o, _ in OUTILS for niv in ("variant", "gene")]
                ligne += [f"{l['agent_gene']} {l['agent_variant']}".strip(), l["conf"] if l["conf"] >= 0 else ""]
            w.writerow(ligne)
    print(f"✅ {os.path.join(sortie, 'rapport_analyse.md')}")
    print(f"✅ {os.path.join(sortie, 'resultats_par_cas.csv')}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Statistiques du benchmark AURORA")
    ap.add_argument("--complet", nargs="+", required=True, help="CSV des runs du pipeline complet")
    ap.add_argument("--ablation", nargs="*", default=[], help="CFG=fichier.csv (ex. A=ablation_A.csv)")
    ap.add_argument("--sortie", default="analyse", help="Dossier de sortie")
    ap.add_argument("--phenopackets", default=None,
                    help="verification_phenopackets.csv (analyse de sensibilite 6b)")
    a = ap.parse_args()
    abl = {}
    for x in a.ablation:
        cfg, _, chemin = x.partition("=")
        abl[cfg.upper()] = chemin
    analyser(a.complet, abl, a.sortie, a.phenopackets)
