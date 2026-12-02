# AURORA — Guide de lancement

> Priorisation du variant causal dans les maladies rares monogéniques (Exomiser + AI-MARRVEL + LIRICAL + littérature NCBI + LLM, avec vérification SKE)

---

## Prérequis

- Python 3.12 (testé avec 3.12.10) et les paquets figés de `requirements.txt`
- Java 17 ou plus (Exomiser 14.0.0 et LIRICAL 2.2.1)
- AI-MARRVEL 1.1.3 installé dans WSL (Nextflow + Docker)
- Fichier `.env` rempli (chemins, clés Groq) — copier `.env.example` vers `.env`
- Connexion Internet (Groq et NCBI)

> ⚠️ Chaque analyse envoie les codes HPO et les variants candidats à Groq (LLM) et à NCBI. Ne pas analyser de vraies données patient sans accord de traitement des données.

---

## Installation (une seule fois)

```cmd
cd /d C:\agent_variants
python -m venv venv
venv\Scripts\activate
pip install -r requirements.txt
copy .env.example .env
python outils\build_hpo_dict.py
python verifier_installation.py --reseau
```

`build_hpo_dict.py` construit `donnees\hpo_index.json` à partir de la version HPO figée (2026-02-16). Remplir `.env` avant les deux dernières commandes.

`verifier_installation.py` vérifie Python et les versions des paquets, la clé Groq, Java (17 ou plus), les fichiers d'Exomiser et de LIRICAL, l'index HPO, les dossiers de sortie et les outils d'AI-MARRVEL ; `--reseau` teste aussi la clé Groq et l'accès à NCBI. Il ne lance aucune analyse et renvoie le code 1 si une vérification échoue.

---

## Préparer le dossier patient

Chaque analyse demande **2 fichiers**.

### 1. Le dossier clinique (JSON)

```json
{
  "nom": "PMID_9312167_A_I_2",
  "phenotype_hpo": ["HP:0001250", "HP:0002315"],
  "sex": "MALE",
  "age": "5 ans",
  "origine": "Non spécifié"
}
```

- Les codes HPO sont vérifiés strictement : un code inconnu ou hors « Phenotypic abnormality » est rejeté, un code obsolète est remplacé par le terme actuel. Le détail figure dans le rapport. S'il ne reste aucun code valide, l'analyse s'arrête.
- À la place de `phenotype_hpo`, on peut donner `phenotype_description` (texte libre) : le LLM propose des termes HPO, et chacun n'est gardé que si son code et son libellé correspondent exactement à la version figée.
- Les champs `gene`, `variant_hgvs` et `zygosity` des anciennes versions sont **ignorés** (un avertissement est affiché). La zygosité de chaque candidat est lue dans le VCF.

### 2. Le VCF (GRCh38)

Un VCF standard du patient, avec le génotype (`GT`) de chaque variant.

---

## AI-MARRVEL — à lancer avant AURORA (WSL)

AURORA lit les résultats dans `resultats\aimarrvel_<nom>\`. S'ils n'existent pas, AURORA affiche la commande exacte à lancer dans WSL et continue **sans** AI-MARRVEL (avertissement dans le rapport). Exemple :

```bash
sudo mount -t drvfs E: /mnt/e
cd /mnt/c/AI_MARRVEL
nextflow run main.nf \
  -profile docker \
  -c conf/custom.config \
  --input_vcf /mnt/c/agent_variants/donnees/patient.vcf \
  --input_hpo /mnt/c/agent_variants/donnees/hpo_aimarrvel.txt \
  --ref_ver hg38 \
  --ref_dir /ref_data \
  --outdir /mnt/c/agent_variants/resultats/aimarrvel_NOM_PATIENT \
  --run_id NOM_PATIENT \
  -w /mnt/e/aimarrvel_work
```

`NOM_PATIENT` doit être identique au champ `nom` du dossier JSON.

---

## Mode 1 — Ligne de commande

```cmd
cd /d C:\agent_variants
python main.py --dossier donnees\patient.json --vcf C:\agent_variants\donnees\patient.vcf
```

> Utiliser le **chemin absolu** du VCF.

Étapes affichées : validation HPO → Exomiser → LIRICAL → littérature (PubMed, ClinVar, OMIM) → AI-MARRVEL → LLM → vérification SKE → rapport.

Fichiers produits :

```
C:\agent_variants\resultats\
├── aurora_<nom>_<date>_rapport.pdf   ← rapport clinique
└── aurora_<nom>_<date>_audit.json    ← journal d'audit complet
C:\agent_variants\logs\
└── agent_<date>.log                  ← journal d'exécution
```

Le journal d'audit contient les versions des outils et des données, le modèle LLM, le prompt exact, les réponses du LLM avant et après SKE, les réponses NCBI et les erreurs éventuelles.

Si un outil échoue, l'erreur est notée et l'analyse continue avec les autres outils. La commande renvoie le code 1 si aucune décision n'a pu être prise.

---

## Mode 2 — Interface web

```cmd
cd /d C:\agent_variants
python flask_agent\app.py
```

Ouvrir http://localhost:5000, puis **Nouvelle analyse**.

| Champ | Exemple |
|---|---|
| Identifiant du patient | `PMID_28468610` |
| Codes HPO (un par ligne) | `HP:0030890` |
| Chemin du VCF (absolu) | `C:\agent_variants\donnees\patient.vcf` |
| Sexe | `MALE` / `FEMALE` / `UNKNOWN` |
| Âge, origine | `8 ans`, `Non spécifié` |

La page de résultat affiche le variant retenu et sa zygosité, la confiance donnée par le LLM, les candidats de chaque outil, les vérifications SKE et les avertissements, avec le rapport PDF à télécharger. Les 50 dernières analyses sont dans `/historique`.

Par défaut, le serveur n'est accessible que depuis ce PC. Pour l'ouvrir au réseau local : `set AURORA_HOST=0.0.0.0` avant de le lancer.

---

## Benchmark et ablations

```cmd
cd /d C:\agent_variants\benchmark
python run_benchmark.py
python run_ablation.py A
python analyse_benchmark.py --complet run1.csv run2.csv run3.csv --ablation A=ablation_A.csv
```

`run_ablation.py` accepte A, B, C ou D (voir le tableau du `README.md`). Pour relancer seulement certains cas, mettre leurs identifiants dans `benchmark\rerun_ids.txt`.

---

## Dépannage

| Problème | Cause | Solution |
|---|---|---|
| Problème d'installation | Chemin, clé ou version incorrects | `python verifier_installation.py --reseau` |
| `vcf file not found` | Chemin relatif | Utiliser le chemin absolu |
| `Aucune clé Groq` | `.env` incomplet | Vérifier `GROQ_API_KEY` |
| Aucun code HPO valide | Codes inconnus ou hors phénotype | Voir le rapport HPO dans le journal |
| `hpo_index.json` introuvable | Index non construit | `python outils\build_hpo_dict.py` |
| AI-MARRVEL absent | Résultats non calculés | Lancer la commande WSL affichée |
| Exomiser vide | Aucun variant retenu par Exomiser | Normal : l'analyse continue avec AI-MARRVEL |
| Port 5000 occupé | Autre processus | `netstat -ano \| findstr :5000` |

---

## Contact

**Abdelhadi Baadeche** — ORCID [0009-0001-7384-8745](https://orcid.org/0009-0001-7384-8745)
