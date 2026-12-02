# ─────────────────────────────────────────────────────────────
# benchmark/run_benchmark.py — Benchmark AURORA sur 300 cas
#
# N'implemente AUCUNE logique d'analyse : chaque cas passe par
# main.analyser_patient(), le code de production. Ce script ne fait que :
#   1. charger le cas (HPO + VCF) et valider les HPO comme en production
#   2. appeler main.analyser_patient()
#   3. comparer chaque proposition a la verite terrain (benchmark/scoring.py :
#      variant exact = metrique principale, gene = metrique secondaire, meme
#      regle pour Exomiser, AI-MARRVEL et l'agent) et ecrire le CSV
# La verite terrain (gene, chrom, pos, ref, alt) n'est lue QUE pour le scoring.
#
# Usage : python run_benchmark.py [n_cas] [--ablation A|B|C|D]
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import os
import sys
import json
import csv
import re
import logging
from datetime import datetime
from dotenv import load_dotenv

load_dotenv()

AGENT_DIR      = os.getenv("AGENT_DIR",      r"C:\agent_variants")
BENCHMARK_DIR  = os.getenv("BENCHMARK_DIR",  os.path.join(AGENT_DIR, "benchmark"))
AIMARRVEL_BASE = os.getenv("AURORA_RESULTS_DIR", os.path.join(AGENT_DIR, "resultats"))
INDEX_FILE     = os.path.join(BENCHMARK_DIR, "benchmark_index_300.json")
sys.path.insert(0, AGENT_DIR)

import main as aurora                                            # noqa: E402
from outils.hpo_converter import valider_codes_hpo, version_hpo  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scoring import variant_egal, gene_egal, rang_variant          # noqa: E402

# ── Arguments ────────────────────────────────────────────────
_args    = [a for a in sys.argv[1:]]
ABLATION = None
if "--ablation" in _args:
    i = _args.index("--ablation")
    ABLATION = _args[i + 1].upper()
    del _args[i:i + 2]
    if ABLATION not in ("A", "B", "C", "D"):
        sys.exit("--ablation doit valoir A, B, C ou D")
N_CAS = int(_args[0]) if _args else None

_horodatage  = datetime.now().strftime('%Y%m%d_%H%M%S')
_prefixe     = f"ablation_{ABLATION}" if ABLATION else "benchmark"
RESULTS_FILE = os.path.join(BENCHMARK_DIR, f"{_prefixe}_results_{_horodatage}.csv")
LOG_FILE     = os.path.join(BENCHMARK_DIR, f"{_prefixe}_{_horodatage}.log")
os.makedirs(BENCHMARK_DIR, exist_ok=True)

logging.basicConfig(filename=LOG_FILE, level=logging.INFO, encoding="utf-8",
                    format="[%(asctime)s] %(message)s", datefmt="%H:%M:%S")
_console = logging.StreamHandler()
_console.setLevel(logging.INFO)
_console.setFormatter(logging.Formatter("[%(asctime)s] %(message)s", "%H:%M:%S"))
logging.getLogger().addHandler(_console)


def convertir_vcf_path(vcf_linux):
    """/mnt/c/... -> C:\\... (lancement depuis Windows)."""
    vcf = re.sub(r'^/mnt/([a-zA-Z])/', lambda m: m.group(1).upper() + ':\\', vcf_linux)
    return vcf.replace('/', '\\') if os.name == "nt" else vcf_linux


def _variant_str(v):
    if not v or not v.get('chrom'):
        return ""
    return f"{v.get('chrom', '')}:{v.get('pos', '')}:{v.get('ref', '')}:{v.get('alt', '')}"


_DERNIER_PROMPT = [""]

# Scores : 1 = juste, 0 = faux, -1 = non applicable (outil non utilise,
# resultats absents, ou variant non demande en configuration D)
FIELDNAMES = [
    'run_id', 'gene_causal', 'chrom', 'pos', 'ref', 'alt', 'disease', 'sexe', 'nb_hpo', 'hpo_modifies',
    'exomiser_top1_gene', 'exomiser_top1_variant', 'exomiser_variant_r1', 'exomiser_gene_r1',
    'exomiser_rang_variant',
    'aimarrvel_top1_gene', 'aimarrvel_top1_variant', 'aimarrvel_variant_r1', 'aimarrvel_gene_r1',
    'agent_gene', 'agent_variant', 'agent_variant_r1', 'agent_gene_r1',
    'llm_confidence', 'lirical_prob', 'lirical_aim_prob', 'concordance', 'source_candidat',
    'ke_tentatives', 'gene_pre_ske', 'ske_gene_change', 'erreur',
]


def traiter_cas(cas, idx_num, total):
    run_id   = cas['run_id']
    vcf_path = convertir_vcf_path(cas['vcf'])
    # Verite terrain — utilisee UNIQUEMENT pour le scoring ci-dessous
    gene, chrom, pos = cas['gene'], cas['chrom'], cas['pos']
    verite = {'chrom': chrom, 'pos': pos, 'ref': cas.get('ref', ''), 'alt': cas.get('alt', '')}

    logging.info(f"\n{'='*55}\nCAS {idx_num}/{total} : {run_id}")
    logging.info(f"  [verite terrain, scoring uniquement] {gene} | chr{chrom}:{pos}")

    result = {k: '' for k in FIELDNAMES}
    result.update({
        'run_id': run_id, 'gene_causal': gene, 'chrom': chrom, 'pos': pos,
        'ref': cas.get('ref', ''), 'alt': cas.get('alt', ''), 'disease': cas['disease'],
        'sexe': cas.get('sex', 'UNKNOWN'),
        'nb_hpo': len(cas['hpos']),
        'exomiser_variant_r1': -1, 'exomiser_gene_r1': -1, 'exomiser_rang_variant': -1,
        'aimarrvel_variant_r1': -1, 'aimarrvel_gene_r1': -1,
        'agent_variant_r1': 0, 'agent_gene_r1': 0,
        'lirical_prob': 0, 'lirical_aim_prob': 0, 'concordance': 'N/A',
        'ke_tentatives': 0, 'ske_gene_change': 0, 'llm_confidence': -1,
    })

    # 1. HPO : meme validation qu'en production
    try:
        codes_hpo, rapport = valider_codes_hpo(cas['hpos'])
    except Exception as e:
        result['erreur'] = f"HPO: {str(e)[:100]}"
        return result
    result['hpo_modifies'] = sum(1 for r in rapport if r['statut'] != 'accepte')

    # 2. Pipeline de production
    res = aurora.analyser_patient(codes_hpo, vcf_path, run_id,
                                  sex=cas.get('sex', 'UNKNOWN'), age="", origine="",
                                  ablation=ABLATION, lancer_aimarrvel_si_absent=False)

    _DERNIER_PROMPT[0] = res.get('prompt', '')

    # 3. Scoring — meme regle pour les trois (benchmark/scoring.py)
    result['source_candidat'] = res.get('source_candidat', '')
    top_k = res['top_k']
    if res.get('exomiser_execute', True):
        if top_k and not res['exomiser_vide']:
            t1 = top_k[0]
            result['exomiser_top1_gene']    = t1.get('gene', '')
            result['exomiser_top1_variant'] = _variant_str(t1)
            result['exomiser_variant_r1']   = int(variant_egal(t1, verite))
            result['exomiser_gene_r1']      = int(gene_egal(t1.get('gene'), gene))
            result['exomiser_rang_variant'] = rang_variant(top_k, verite)
        else:                                   # Exomiser execute mais sans resultat
            result['exomiser_variant_r1'] = result['exomiser_gene_r1'] = 0

    aim = res['top1_aimarrvel']
    if res.get('aimarrvel_execute', True):
        if aim:
            result['aimarrvel_top1_gene']    = aim.get('gene', '')
            result['aimarrvel_top1_variant'] = _variant_str(aim)
            result['aimarrvel_variant_r1']   = int(variant_egal(aim, verite))
            result['aimarrvel_gene_r1']      = int(gene_egal(aim.get('gene'), gene))
        else:                                   # AI-MARRVEL utilise mais sans resultat : echec,
            result['aimarrvel_variant_r1'] = result['aimarrvel_gene_r1'] = 0   # comme Exomiser

    result['lirical_prob']     = (res['score_lirical'] or {}).get('posttest_probability', 0)
    result['lirical_aim_prob'] = (res['score_lirical_aim'] or {}).get('posttest_probability', 0)
    result['concordance']      = res['concordance']
    result['ke_tentatives']    = res['ske_tentatives']
    result['gene_pre_ske']     = res['gene_pre_ske']

    d = res['decision']
    if d:
        result['agent_gene']     = d['gene']
        result['agent_variant']  = _variant_str(d)
        result['agent_gene_r1']  = int(gene_egal(d['gene'], gene))
        result['agent_variant_r1'] = (int(variant_egal(d, verite)) if ABLATION != "D" else -1)
        result['llm_confidence'] = d['confiance'] if d['confiance'] is not None else -1
        result['ske_gene_change'] = int(bool(res['gene_pre_ske']) and
                                        res['gene_pre_ske'].upper() != d['gene'].upper())
    elif ABLATION == "D":
        result['agent_variant_r1'] = -1
    result['erreur'] = ";".join(res['erreurs'])
    logging.info(f"  Exomiser variant={result['exomiser_variant_r1']} gene={result['exomiser_gene_r1']} | "
                 f"AI-MARRVEL variant={result['aimarrvel_variant_r1']} | Agent → {result['agent_gene']} "
                 f"variant={result['agent_variant_r1']} gene={result['agent_gene_r1']}")
    return result


def _taux(resultats, cle):
    val = [r[cle] for r in resultats if r[cle] in (0, 1)]
    return f"{sum(val)}/{len(val)} = {100*sum(val)/len(val):.1f}%" if val else "n/a"


def _resume(resultats):
    return (f"Exomiser {_taux(resultats, 'exomiser_variant_r1')} | "
            f"Agent {_taux(resultats, 'agent_variant_r1')} (variant exact)")


def main():
    with open(INDEX_FILE, encoding="utf-8") as f:
        index = json.load(f)
    if N_CAS:
        index = index[:N_CAS]
    rerun_file = os.path.join(BENCHMARK_DIR, "rerun_ids.txt")
    if os.path.exists(rerun_file):
        with open(rerun_file, encoding="utf-8") as f:
            ids = {l.strip() for l in f if l.strip() and l.strip() != "run_id"}
        index = [c for c in index if c['run_id'] in ids]
        logging.info(f"MODE RERUN : {len(index)} cas filtres depuis rerun_ids.txt")
    else:
        logging.info(f"MODE COMPLET : {len(index)} cas")

    from collections import Counter
    sexes = Counter(str(c.get('sex', '<absent>')) for c in index)
    logging.info(f"Sexe des patients (index) : {dict(sexes)}")
    if sexes.get('<absent>'):
        logging.warning(f"⚠️ {sexes['<absent>']} cas sans champ 'sex' dans l'index : "
                        f"lancer d'abord ajouter_sexe_index.py")
    logging.info(f"{'='*55}")
    logging.info(f"BENCHMARK — {len(index)} cas | ablation={ABLATION or 'aucune'} | "
                 f"LLM={aurora.LLM_MODEL} {aurora.LLM_PARAMS} | HPO {version_hpo()}")
    logging.info(f"CSV : {RESULTS_FILE}")
    logging.info(f"{'='*55}")

    debut, resultats = datetime.now(), []
    with open(RESULTS_FILE, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=FIELDNAMES)
        writer.writeheader()
        for i, cas in enumerate(index):
            r = traiter_cas(cas, i + 1, len(index))
            if i == 0 and _DERNIER_PROMPT[0]:
                with open(os.path.join(BENCHMARK_DIR, f"{_prefixe}_prompt_exemple.txt"),
                          "w", encoding="utf-8") as f:
                    f.write(_DERNIER_PROMPT[0])
            resultats.append(r)
            writer.writerow(r)
            csvfile.flush()
            if (i + 1) % 10 == 0:
                n = i + 1
                logging.info(f"RESUME {n}/{len(index)} : " + _resume(resultats))

    duree = (datetime.now() - debut).seconds
    logging.info(f"\n{'='*55}\nRESULTATS FINAUX — {len(resultats)} cas | {duree//60}min {duree%60}sec")
    logging.info("Recall@1 (variant exact | gene) — cas evaluables seulement :")
    for nom, cle in (("Exomiser    ", "exomiser"), ("AI-MARRVEL  ", "aimarrvel"), ("Agent AURORA", "agent")):
        logging.info(f"  {nom} : {_taux(resultats, cle + '_variant_r1')} | {_taux(resultats, cle + '_gene_r1')}")
    logging.info(f"Erreurs      : {sum(1 for r in resultats if r['erreur'])}/{len(resultats)}")
    from outils.llm import reponses_tronquees
    logging.info(f"Reponses LLM coupees a max_tokens : {reponses_tronquees[0]}")
    from outils.llm import erreurs_techniques
    logging.info(f"Erreurs techniques LLM : requete trop grande (413) = "
                 f"{erreurs_techniques['requete_trop_grande']} | reseau non recupere = "
                 f"{erreurs_techniques['reseau']} | reseau recupere apres nouvel essai = "
                 f"{erreurs_techniques['reseau_recupere']}")
    logging.info(f"CSV          : {RESULTS_FILE}\n{'='*55}")


if __name__ == "__main__":
    main()
