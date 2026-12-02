# ─────────────────────────────────────────────────────
# benchmark/construction/2_selectionner_200_cas.py
# Etape 2/4 de la construction du benchmark : selection des 200 cas suivants.
#
# Reproduit A L'IDENTIQUE la commande executee en mai 2026 (WSL), seuls les
# chemins sont devenus des parametres. Logique d'origine (differente de
# l'etape 1) :
#   - tous les .json de <store> (recursif), cas de l'etape 1 exclus ;
#   - >= 2 termes HP: non exclus (et non 3), 10 premiers termes seulement
#     (la liste complete est restauree a l'etape 4b) ;
#   - pas de filtre ACMG ; chromosome MT exclu ;
#   - au plus 3 cas par gene, puis random.seed(2026) : genes jamais vus
#     d'abord, 200 cas.
#
# Usage (WSL) :
#   python3 2_selectionner_200_cas.py <phenopacket-store> phenopacket_100cases.json phenopacket_200new_cases.json
#   ... --verifier phenopacket_200new_cases.json   (avec une autre sortie)
# ─────────────────────────────────────────────────────

import argparse
import glob
import json
import random

ap = argparse.ArgumentParser()
ap.add_argument("store", help="dossier racine phenopacket-store (v0.1.21)")
ap.add_argument("cas_etape1", help="phenopacket_100cases.json (cas deja utilises)")
ap.add_argument("sortie", help="fichier JSON des 200 cas selectionnes")
ap.add_argument("--verifier", help="fichier de reference : compare les identifiants obtenus")
a = ap.parse_args()

# Cas déjà utilisés
existing = json.load(open(a.cas_etape1))
existing_ids = {c['id'] for c in existing}
print(f"Cas existants : {len(existing_ids)}")

# Scanner tous les phenopackets disponibles
store = a.store
all_jsons = glob.glob(f'{store}/**/*.json', recursive=True)
print(f"Fichiers JSON disponibles : {len(all_jsons)}")


# Parser chaque phenopacket
def parse_phenopacket(path):
    try:
        with open(path) as f:
            pp = json.load(f)

        pid = pp.get('id', '')
        if not pid or pid in existing_ids:
            return None

        # HPO terms
        hpos = []
        for pf in pp.get('phenotypicFeatures', []):
            t = pf.get('type', {})
            hpo = t.get('id', '')
            if hpo.startswith('HP:') and not pf.get('excluded', False):
                hpos.append(hpo)
        if len(hpos) < 2:
            return None

        # Variant causal
        interp = pp.get('interpretations', [])
        if not interp:
            return None

        diag = interp[0].get('diagnosis', {})
        gene = ''
        chrom = pos = ref = alt = acmg = ''

        for gv in diag.get('genomicInterpretations', []):
            vi = gv.get('variantInterpretation', {})
            acmg = vi.get('acmgPathogenicityClassification', 'UNCERTAIN_SIGNIFICANCE')
            vd = vi.get('variationDescriptor', {})

            gene_ctx = vd.get('geneContext', {})
            gene = gene_ctx.get('symbol', '')

            # VCF record
            vcf_record = vd.get('vcfRecord', {})
            if vcf_record:
                chrom = vcf_record.get('chrom', '').replace('chr', '')
                pos   = int(vcf_record.get('pos', 0))
                ref   = vcf_record.get('ref', '')
                alt   = vcf_record.get('alt', '')
                break

        if not gene or not chrom or not pos or not ref or not alt:
            return None

        # Exclure chrMT et chromosomes non standards
        if chrom in ['MT', 'M', 'chrMT']:
            return None

        # Disease
        disease = ''
        for d in diag.get('disease', {}).get('term', {}).get('label', '') if isinstance(diag.get('disease'), dict) else []:
            disease = d
        if not disease:
            disease = pp.get('diseases', [{}])[0].get('term', {}).get('label', '') if pp.get('diseases') else ''

        return {
            'id': pid,
            'gene': gene,
            'disease': disease,
            'chrom': chrom,
            'pos': pos,
            'ref': ref,
            'alt': alt,
            'hpos': hpos[:10],
            'acmg': acmg,
            'file': path
        }
    except Exception:
        return None


print("Parsing des phenopackets...")
new_cases = []
errors = 0

for path in all_jsons:
    cas = parse_phenopacket(path)
    if cas:
        # Diversité : éviter trop de cas du même gène
        gene_count = sum(1 for c in new_cases if c['gene'] == cas['gene'])
        if gene_count < 3:
            new_cases.append(cas)
    else:
        errors += 1

print(f"Cas valides trouvés : {len(new_cases)}")
print(f"Cas invalides/skippés : {errors}")

random.seed(2026)

# Trier par gène unique d'abord
genes_seen = set()
diverse = []
rest = []
for c in new_cases:
    if c['gene'] not in genes_seen:
        diverse.append(c)
        genes_seen.add(c['gene'])
    else:
        rest.append(c)

# Mélanger
random.shuffle(diverse)
random.shuffle(rest)
selected = (diverse + rest)[:200]

print(f"\nSélectionnés : {len(selected)} cas")
print(f"Gènes uniques : {len(set(c['gene'] for c in selected))}")

with open(a.sortie, 'w') as f:
    json.dump(selected, f, indent=2)
print(f"\n✅ Sauvegardé : {a.sortie}")

if a.verifier:
    with open(a.verifier) as f:
        ref = [c['id'] for c in json.load(f)]
    obtenu = [c['id'] for c in selected]
    if obtenu == ref:
        print(f"✅ Identique a {a.verifier} : memes {len(ref)} cas, dans le meme ordre")
    else:
        communs = len(set(obtenu) & set(ref))
        print(f"❌ Different de {a.verifier} : {communs}/{len(ref)} cas en commun "
              f"(l'ordre de lecture des fichiers par glob peut differer d'un systeme a l'autre)")
