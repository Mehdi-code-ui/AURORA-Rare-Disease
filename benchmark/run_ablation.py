# ─────────────────────────────────────────────────────────────
# benchmark/run_ablation.py — Etude d'ablation
#
# Raccourci vers run_benchmark.py --ablation A|B : meme pipeline de
# production (main.analyser_patient), meme scoring ; seul le contenu
# transmis au LLM change (voir main.construire_prompt) :
#   A : sans les lignes "Candidat" (le LLM choisit seul dans les preuves)
#   B : sans Exomiser          C : sans AI-MARRVEL
#   D : sans aucun outil (HPO seuls -> gene, score au niveau du gene)
#
# Usage : python run_ablation.py A|B|C|D [n_cas]
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import os
import sys
import runpy

if len(sys.argv) < 2 or sys.argv[1].upper() not in ("A", "B", "C", "D"):
    sys.exit("Usage : python run_ablation.py A|B|C|D [n_cas]")

mode = sys.argv[1].upper()
sys.argv = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "run_benchmark.py")] \
    + sys.argv[2:] + ["--ablation", mode]
runpy.run_path(sys.argv[0], run_name="__main__")
