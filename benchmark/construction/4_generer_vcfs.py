# ─────────────────────────────────────────────────────
# benchmark/construction/4_generer_vcfs.py
# Etape 4 de la construction du benchmark : VCF synthetiques (1 variant causal
# + 2000 variants de fond GIAB NA12878, HG001_GRCh38_1_22_v4.2.1).
#
# C'est generate_vcfs.py tel qu'utilise le 18/11/2026 pour regenerer les 300
# VCF (avec la zygosite du variant causal). Seuls les chemins sont devenus des
# parametres ; la logique et la graine (random.seed(42), fixee une fois par
# execution) sont inchangees. Le 18/11/2026, le script a ete lance deux fois,
# une fois par fichier de cas, donc chaque fois avec la graine 42 :
#   python3 4_generer_vcfs.py <giab.vcf.gz> phenopacket_100cases.json vcfs index_100.json
#   python3 4_generer_vcfs.py <giab.vcf.gz> phenopacket_200new_cases.json vcfs index_200.json
# Limites connues (declarees) : QUAL 100 (causal) / 50 (fond) ; fond limite aux
# chromosomes 1-22 et tire d'une reserve commune de 50 000 variants ; AD/DP
# tires au hasard, independamment du genotype ; un seul variant par cas
# (les heterozygotes composites n'ont qu'un de leurs deux variants).
# ─────────────────────────────────────────────────────

import argparse
import json, gzip, random, os

ap = argparse.ArgumentParser()
ap.add_argument("giab", help="HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz")
ap.add_argument("cas", help="fichier de cas (avec champ zygosity)")
ap.add_argument("sortie_vcf", help="dossier des VCF produits")
ap.add_argument("index", help="index JSON des cas produits")
a = ap.parse_args()

print("Chargement VCF GIAB NA12878...")

# Lire et simplifier le VCF GIAB
# Garder seulement ~2000 variants aléatoires comme fond
GIAB_VCF = a.giab
N_BRUIT = 2000  # variants de fond par cas

print("Parsing GIAB VCF (peut prendre 1-2 min)...")
bruit_pool = []
with gzip.open(GIAB_VCF, 'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        chrom = parts[0].replace('chr', '')
        pos   = int(parts[1])
        ref   = parts[3]
        alt   = parts[4]
        fmt   = parts[8]
        samp  = parts[9]
        
        # Garder seulement SNV simples (pas multi-alléliques, pas indels longs)
        if (',' not in alt and 
            len(ref) <= 3 and 
            len(alt) <= 3 and
            chrom in [str(i) for i in range(1, 23)]):
            
            # Extraire GT depuis FORMAT complexe
            fmt_fields = fmt.split(':')
            samp_fields = samp.split(':')
            gt_idx = fmt_fields.index('GT') if 'GT' in fmt_fields else 0
            gt = samp_fields[gt_idx] if gt_idx < len(samp_fields) else '0/1'
            
            bruit_pool.append((chrom, pos, ref, alt, gt))

print(f"Pool de bruit : {len(bruit_pool)} variants GIAB")

# Sous-échantillonner aléatoirement
random.seed(42)
random.shuffle(bruit_pool)
bruit_pool = bruit_pool[:50000]  # garder 50k pour tirage rapide

# Header hg38 simplifié
def get_header():
    contigs = {
        "1":248956422,"2":242193529,"3":198295559,"4":190214555,
        "5":181538259,"6":170805979,"7":159345973,"8":145138636,
        "9":138394717,"10":133797422,"11":135086622,"12":133275309,
        "13":114364328,"14":107043718,"15":101991189,"16":90338345,
        "17":83257441,"18":80373285,"19":58617616,"20":64444167,
        "21":46709983,"22":50818468,"X":156040895
    }
    lines = [
        "##fileformat=VCFv4.1",
        "##assembly=GRCh38",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">',
    ]
    for c, l in contigs.items():
        lines.append(f"##contig=<ID={c},length={l}>")
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tpatient")
    return lines

def sort_key(v):
    c = v[0]
    try:
        return (int(c), v[1])
    except:
        return (23 if c == 'X' else 24, v[1])

def generer_vcf(cas, outdir):
    run_id = cas['id'].replace('/', '_').replace(' ', '_')[:60]
    chrom  = cas['chrom']
    pos    = cas['pos']
    ref    = cas['ref']
    alt    = cas['alt']

    # Tirer N_BRUIT variants depuis le pool GIAB
    # Exclure le même chromosome/position que le variant causal
    bruit = []
    seen_pos = {(chrom, pos)}
    indices = random.sample(range(len(bruit_pool)), min(N_BRUIT * 3, len(bruit_pool)))
    for i in indices:
        b = bruit_pool[i]
        if (b[0], b[1]) not in seen_pos and len(bruit) < N_BRUIT:
            bruit.append(b)
            seen_pos.add((b[0], b[1]))

    # Construire liste variants
    zyg = cas.get('zygosity', 'heterozygous')
    gt  = '0/1' if zyg == 'heterozygous' else '1/1'
    variants = [(chrom, pos, ref, alt, gt, 100)]
    for b in bruit:
        gt = b[4]
        variants.append((b[0], b[1], b[2], b[3], gt, 50))

    # Trier
    variants.sort(key=lambda v: sort_key(v))

    # Écrire VCF
    vcf_path = os.path.join(outdir, f"{run_id}.vcf")
    with open(vcf_path, 'w') as f:
        for h in get_header():
            f.write(h + '\n')
        for v in variants:
            dp = random.randint(20, 40)
            ad_alt = random.randint(8, 18)
            ad_ref = dp - ad_alt
            chrom_vcf = f"chr{v[0]}" if not str(v[0]).startswith('chr') else v[0]
            f.write(f"{chrom_vcf}\t{v[1]}\t.\t{v[2]}\t{v[3]}\t{v[5]}\tPASS\t.\tGT:AD:DP\t{v[4]}:{ad_ref},{ad_alt}:{dp}\n")

    return vcf_path, run_id

# Charger les cas
with open(a.cas) as f:
    cas_list = json.load(f)

vcf_dir = a.sortie_vcf
os.makedirs(vcf_dir, exist_ok=True)

print(f"\nGénération des {len(cas_list)} VCF...")
index = []
for i, cas in enumerate(cas_list):
    vcf_path, run_id = generer_vcf(cas, vcf_dir)
    index.append({
        'run_id':  run_id,
        'vcf':     vcf_path,
        'gene':    cas['gene'],
        'disease': cas['disease'],
        'chrom':   cas['chrom'],
        'pos':     cas['pos'],
        'ref':     cas['ref'],
        'alt':     cas['alt'],
        'hpos':    cas['hpos'],
        'acmg':    cas['acmg'],
    })
    if (i+1) % 10 == 0:
        print(f"  {i+1}/{len(cas_list)} VCF générés...")

# Sauvegarder index
with open(a.index, 'w') as f:
    json.dump(index, f, indent=2)

print(f"\n✅ {len(index)} VCF générés dans {vcf_dir}/")
print(f"✅ Chaque VCF : 1 variant causal + {N_BRUIT} variants GIAB réels")
print(f"✅ Index : {a.index}")
