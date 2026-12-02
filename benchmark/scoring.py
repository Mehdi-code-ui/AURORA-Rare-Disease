# ─────────────────────────────────────────────────────────────
# benchmark/scoring.py — Regles de scoring du benchmark AURORA
#
# UNE seule definition, appliquee a l'identique a Exomiser, AI-MARRVEL
# et a l'agent (run_benchmark.py et analyse_benchmark.py l'importent).
#
# Metrique principale — VARIANT EXACT :
#   chromosome + position + REF + ALT identiques a la verite terrain,
#   apres normalisation :
#     - chromosome : prefixe "chr" retire ; 23/24/25/M -> X/Y/MT
#     - representation minimale des alleles : les bases communes en fin
#       puis en debut des deux alleles sont retirees (la position est
#       decalee d'autant). Deux ecritures d'un meme indel deviennent identiques.
#     - allele tronque dans le prompt ("AAAAAAAAAA...[60206bp]") : accepte
#       s'il a la longueur annoncee et le meme debut que l'allele de reference.
#
# Metrique secondaire — GENE :
#   symbole identique (casse et tirets normalises). Aucun alias n'est
#   accepte : un variant juste annote sous un autre symbole (ex. RNU4-2
#   annote PXN) compte comme juste au niveau variant et faux au niveau gene.
#
# Un gene juste avec un mauvais variant n'est PAS un succes au niveau variant.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────────────

import re

_CHROM_ALIAS = {"23": "X", "24": "Y", "25": "MT", "M": "MT"}
_TRONQUE_RE  = re.compile(r"^([ACGTNacgtn]+)\.\.\.\[(\d+)bp\]$")
_TIRETS      = str.maketrans({"‐": "-", "‑": "-", "‒": "-",
                              "–": "-", "—": "-", "−": "-"})


def norm_chrom(c):
    c = str(c or "").strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    u = c.upper()
    return _CHROM_ALIAS.get(u, u if u in ("X", "Y", "MT") else c)


def _allele_complet(allele, reference):
    """Remplace un allele tronque 'PREFIXE...[Nbp]' par l'allele de reference
    s'il est compatible (meme longueur, meme debut). Sinon le laisse tel quel."""
    m = _TRONQUE_RE.match(str(allele or ""))
    if m and reference and len(reference) == int(m.group(2)) \
            and reference.upper().startswith(m.group(1).upper()):
        return reference
    return allele


def representation_minimale(pos, ref, alt):
    """Retire les bases communes (fin puis debut). Retourne (pos, ref, alt)."""
    ref, alt = str(ref or "").upper(), str(alt or "").upper()
    pos = int(pos)
    while len(ref) > 0 and len(alt) > 0 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def variant_complet(v):
    """True si le variant a chrom, pos (entier), ref et alt."""
    if not v:
        return False
    try:
        int(str(v.get("pos", "")).strip())
    except ValueError:
        return False
    return bool(str(v.get("chrom", "")).strip() and str(v.get("ref", "")).strip()
                and str(v.get("alt", "")).strip())


def variant_egal(propose, verite):
    """Comparaison stricte au niveau du variant (voir en-tete)."""
    if not (variant_complet(propose) and variant_complet(verite)):
        return False
    if norm_chrom(propose["chrom"]) != norm_chrom(verite["chrom"]):
        return False
    ref_p = _allele_complet(propose["ref"], str(verite["ref"]))
    alt_p = _allele_complet(propose["alt"], str(verite["alt"]))
    a = representation_minimale(propose["pos"], ref_p, alt_p)
    b = representation_minimale(verite["pos"], verite["ref"], verite["alt"])
    return a == b


def norm_gene(g):
    return str(g or "").translate(_TIRETS).strip().upper()


def gene_egal(propose, verite):
    p, v = norm_gene(propose), norm_gene(verite)
    return bool(p) and p not in ("UNKNOWN", "NAN", ".", "?") and p == v


def parse_variant(texte):
    """'chrom:pos:ref:alt' (format des CSV) -> dict, ou None."""
    p = str(texte or "").split(":")
    if len(p) != 4 or not all(x.strip() for x in p):
        return None
    return {"chrom": p[0], "pos": p[1], "ref": p[2], "alt": p[3]}


def rang_variant(liste, verite):
    """Rang (1..n) du variant verite dans une liste de candidats, sinon -1."""
    for i, v in enumerate(liste or [], 1):
        if variant_egal(v, verite):
            return i
    return -1
