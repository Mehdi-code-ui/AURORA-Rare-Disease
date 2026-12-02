# ─────────────────────────────────────────────────────
# benchmark/construction/1_selectionner_100_cas.py
# Etape 1/4 de la construction du benchmark : selection des 100 premiers cas.
#
# Reproduit A L'IDENTIQUE la commande executee le 10/04/2026 (WSL), seuls les
# chemins sont devenus des parametres. Logique d'origine :
#   - phenopackets de <store>/notebooks/**/phenopackets/*.json ;
#   - premier variant avec vcfRecord de chaque interpretation ;
#   - garde si >= 3 termes phenotypiques non exclus et ACMG PATHOGENIC ou
#     LIKELY_PATHOGENIC ;
#   - melange avec random.seed(42), puis 100 cas a genes tous differents.
#
# Usage (WSL, comme en avril) :
#   python3 1_selectionner_100_cas.py <phenopacket-store>/notebooks phenopacket_100cases.json
#   python3 1_selectionner_100_cas.py <...>/notebooks /tmp/test.json --verifier phenopacket_100cases.json
# ─────────────────────────────────────────────────────

import argparse
import glob
import json
import random

ap = argparse.ArgumentParser()
ap.add_argument("notebooks", help="dossier phenopacket-store/notebooks (v0.1.21)")
ap.add_argument("sortie", help="fichier JSON des cas selectionnes")
ap.add_argument("--verifier", help="fichier de reference : compare les identifiants obtenus")
a = ap.parse_args()

phenopackets_dir = a.notebooks
cas_valides = []

for json_file in glob.glob(f'{phenopackets_dir}/**/phenopackets/*.json', recursive=True):
    with open(json_file) as f:
        pp = json.load(f)

    for interp in pp.get('interpretations', []):
        for gi in interp.get('diagnosis', {}).get('genomicInterpretations', []):
            vd = gi.get('variantInterpretation', {}).get('variationDescriptor', {})
            vcf = vd.get('vcfRecord', {})
            if vcf.get('chrom') and vcf.get('pos'):
                gene = vd.get('geneContext', {}).get('symbol', '?')
                disease = interp.get('diagnosis', {}).get('disease', {}).get('label', '?')
                hpos = [f['type']['id'] for f in pp.get('phenotypicFeatures', [])
                        if not f.get('excluded', False)]
                acmg = gi.get('variantInterpretation', {}).get('acmgPathogenicityClassification', '')

                if len(hpos) >= 3 and acmg in ['PATHOGENIC', 'LIKELY_PATHOGENIC']:
                    cas_valides.append({
                        'id': pp['id'],
                        'gene': gene,
                        'disease': disease,
                        'chrom': vcf['chrom'].replace('chr', ''),
                        'pos': int(vcf['pos']),
                        'ref': vcf['ref'],
                        'alt': vcf['alt'],
                        'hpos': hpos,
                        'acmg': acmg,
                        'file': json_file
                    })
                break

print(f'Cas qualité suffisante : {len(cas_valides)}')

# Sélectionner 100 cas avec gènes différents
genes_vus = set()
cas_selectionnes = []
random.seed(42)
random.shuffle(cas_valides)

for c in cas_valides:
    if c['gene'] not in genes_vus and len(cas_selectionnes) < 100:
        genes_vus.add(c['gene'])
        cas_selectionnes.append(c)

print(f'Cas sélectionnés : {len(cas_selectionnes)}')

with open(a.sortie, 'w') as f:
    json.dump(cas_selectionnes, f, indent=2)
print(f'Sauvegardé dans {a.sortie}')

if a.verifier:
    with open(a.verifier) as f:
        ref = [c['id'] for c in json.load(f)]
    obtenu = [c['id'] for c in cas_selectionnes]
    if obtenu == ref:
        print(f"✅ Identique a {a.verifier} : memes {len(ref)} cas, dans le meme ordre")
    else:
        communs = len(set(obtenu) & set(ref))
        print(f"❌ Different de {a.verifier} : {communs}/{len(ref)} cas en commun "
              f"(l'ordre de lecture des fichiers par glob peut differer d'un systeme a l'autre)")
