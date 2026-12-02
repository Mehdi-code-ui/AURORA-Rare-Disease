# ─────────────────────────────────────────────────────
# benchmark/construction/5_fusionner_index.py
# Etape 5 de la construction du benchmark : index des 300 cas = index des
# 100 cas de l'etape 1 suivi de l'index des 200 cas de l'etape 2 (meme ordre
# qu'en mai 2026). Les etapes suivantes completent cet index :
#   6. ../ajouter_sexe_index.py      (sexe du patient, subject.sex)
#   7. ../restaurer_hpo_complets.py  (HPO complets, sans la coupure a 10)
#
# Usage :
#   python 5_fusionner_index.py index_100.json index_200.json benchmark_index_300.json
# ─────────────────────────────────────────────────────

import json
import sys

if len(sys.argv) != 4:
    sys.exit("Usage : python 5_fusionner_index.py index_100.json index_200.json benchmark_index_300.json")

premier, second = (json.load(open(p, encoding="utf-8")) for p in sys.argv[1:3])
ids = [c["run_id"] for c in premier + second]
if len(set(ids)) != len(ids):
    sys.exit("❌ Des cas apparaissent dans les deux index : arret.")
with open(sys.argv[3], "w", encoding="utf-8") as f:
    json.dump(premier + second, f, indent=2)
print(f"✅ {len(ids)} cas ({len(premier)} + {len(second)}) -> {sys.argv[3]}")
