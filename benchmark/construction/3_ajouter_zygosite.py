# ─────────────────────────────────────────────────────
# benchmark/construction/3_ajouter_zygosite.py
# Etape 3/4 de la construction du benchmark : ajoute la zygosite du variant
# causal (allelicState du phenopacket source) aux fichiers de cas.
#
# Reproduit A L'IDENTIQUE add_zygosity.py, execute le 18/11/2026 ; seuls les
# fichiers a traiter sont devenus des parametres. Regle d'origine : premier
# variant de la premiere interpretation ; homozygous (GENO:0000136),
# hemizygous (GENO:0000134), sinon heterozygous.
# (benchmark/verifier_phenopackets.py confirme que, pour les 300 cas, cette
# zygosite est celle du variant retenu dans l'index.)
#
# Usage (Windows CMD ou WSL) :
#   python 3_ajouter_zygosite.py phenopacket_100cases.json phenopacket_200new_cases.json
# Les fichiers sont modifies sur place (champ 'zygosity' ajoute).
# ─────────────────────────────────────────────────────

import json
import os
import sys


def fix_path(path):
    """Convertit /mnt/c/... en C:\\... sous Windows."""
    if os.name == 'nt' and path.startswith('/mnt/'):
        parts = path[5:].split('/', 1)
        return parts[0].upper() + ':\\' + (parts[1].replace('/', '\\') if len(parts) > 1 else '')
    return path


def extract_zygosity(phenopacket_path):
    """Lit le Phenopacket et retourne la zygosite du variant causal."""
    try:
        with open(phenopacket_path, 'r', encoding='utf-8') as f:
            pp = json.load(f)
        for interp in pp.get('interpretations', []):
            for gi in interp.get('diagnosis', {}).get('genomicInterpretations', []):
                vd = gi.get('variantInterpretation', {}).get('variationDescriptor', {})
                allelic = vd.get('allelicState', {})
                label   = allelic.get('label', '').lower()
                geno_id = allelic.get('id', '')
                if 'homozygous' in label or geno_id == 'GENO:0000136':
                    return 'homozygous'
                if 'hemizygous' in label or geno_id == 'GENO:0000134':
                    return 'hemizygous'
                return 'heterozygous'
    except Exception as e:
        print(f"  ⚠️  {phenopacket_path}: {e}")
    return 'heterozygous'


if len(sys.argv) < 2:
    sys.exit("Usage : python 3_ajouter_zygosite.py <fichier_cas.json> [autre_fichier.json ...]")

for json_file in sys.argv[1:]:
    with open(json_file, 'r', encoding='utf-8') as f:
        cases = json.load(f)

    homo = hemi = 0
    for cas in cases:
        z = extract_zygosity(fix_path(cas['file']))
        cas['zygosity'] = z
        if z == 'homozygous':
            homo += 1
        elif z == 'hemizygous':
            hemi += 1

    with open(json_file, 'w', encoding='utf-8') as f:
        json.dump(cases, f, indent=2, ensure_ascii=False)

    total = len(cases)
    print(f"✅ {os.path.basename(json_file)}: {total} cas")
    print(f"   homozygous: {homo}  |  hemizygous: {hemi}  |  heterozygous: {total - homo - hemi}")
