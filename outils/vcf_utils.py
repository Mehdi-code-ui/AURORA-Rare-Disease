# ─────────────────────────────────────────────────────
# outils/vcf_utils.py — Lecture du génotype d'un variant dans le VCF
# Remplace toute zygosité issue de la vérité terrain :
# le génotype de chaque CANDIDAT est lu dans le VCF du patient.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import gzip
import os
import re

_cache = {}


_CHROM_ALIAS = {"23": "X", "24": "Y", "25": "MT", "M": "MT"}


def _norm_chrom(c):
    c = str(c).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return _CHROM_ALIAS.get(c.upper(), c.upper() if c.upper() in ("X", "Y", "MT") else c)


def _charger(vcf_path):
    if vcf_path in _cache:
        return _cache[vcf_path]
    gts = {}
    ouvrir = gzip.open if str(vcf_path).endswith(".gz") else open
    with ouvrir(vcf_path, "rt", encoding="utf-8") as f:
        for ligne in f:
            if ligne.startswith("#"):
                continue
            p = ligne.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            fmt = p[8].split(":")
            smp = p[9].split(":")
            gt = smp[fmt.index("GT")] if "GT" in fmt and fmt.index("GT") < len(smp) else "./."
            gts[(_norm_chrom(p[0]), str(p[1]))] = gt
    _cache[vcf_path] = gts
    return gts


def zygosite_depuis_vcf(vcf_path, chrom, pos, defaut="heterozygote", sex=None):
    """Retourne 'homozygote' (GT 1/1, 1|1, 1) ou 'heterozygote' pour le variant
    chrom:pos du VCF. 'defaut' si le fichier ou le variant est introuvable.
    Chez un homme (sex='MALE'), un variant 1/1 sur X ou Y est 'hemizygote'
    (le genotype transmis a Exomiser et LIRICAL reste 1/1)."""
    try:
        if not vcf_path or not os.path.exists(vcf_path):
            return defaut
        gts = _charger(vcf_path)
        c = _norm_chrom(chrom)
        gt = gts.get((c, str(pos)))
        if gt is None:
            # Indels : Exomiser peut retirer la base d'ancrage (position decalee de 1)
            try:
                p = int(pos)
                gt = gts.get((c, str(p - 1))) or gts.get((c, str(p + 1)))
            except (TypeError, ValueError):
                gt = None
        if gt is None:
            return defaut
        alleles = gt.replace("|", "/").split("/")
        if all(a not in ("0", ".") for a in alleles) and len(set(alleles)) == 1:
            if str(sex or "").upper() == "MALE" and c in ("X", "Y"):
                return "hemizygote"
            return "homozygote"
        return "heterozygote"
    except Exception:
        return defaut


# ── Alleles complets de la decision ─────────────────────────────
# Dans les prompts, un allele long est raccourci ("GGGTGGTCGC...[29bp]").
# Le LLM peut recopier cette forme en la modifiant ("…", "pb", caractere
# invisible). La decision est alors completee avec l'allele exact du VCF du
# patient (entree du pipeline, jamais la verite terrain), a condition que le
# VCF contienne a cette position un seul variant compatible : meme debut et
# meme longueur annoncee pour un allele raccourci, identite sinon.

_cache_alleles = {}
_INVISIBLES = dict.fromkeys(map(ord, "\u200b\u200c\u200d\u2060\ufeff\u00ad"), None)
_COURT_RE = re.compile(r"^([ACGTN]+)\.\.\.\[(\d+)\s*(?:BP|PB)\]$")


def nettoyer_allele(a):
    """Retire caracteres invisibles et espaces, '…' -> '...', majuscules."""
    a = str(a or "").translate(_INVISIBLES).replace("\u2026", "...")
    return re.sub(r"\s+", "", a).upper()


def allele_compatible(ecrit, complet):
    """True si l'allele ecrit par le LLM designe l'allele complet du VCF."""
    e, c = nettoyer_allele(ecrit), str(complet or "").upper()
    if e == c:
        return True
    m = _COURT_RE.match(e)
    return bool(m and len(c) == int(m.group(2)) and c.startswith(m.group(1)))


def _charger_alleles(vcf_path):
    if vcf_path in _cache_alleles:
        return _cache_alleles[vcf_path]
    recs = {}
    ouvrir = gzip.open if str(vcf_path).endswith(".gz") else open
    with ouvrir(vcf_path, "rt", encoding="utf-8") as f:
        for ligne in f:
            if ligne.startswith("#"):
                continue
            p = ligne.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            for alt in p[4].split(","):
                recs.setdefault((_norm_chrom(p[0]), str(p[1])), []).append((p[3].upper(), alt.upper()))
    _cache_alleles[vcf_path] = recs
    return recs


def completer_alleles(vcf_path, chrom, pos, ref, alt):
    """Retourne (ref, alt, complete) : alleles exacts du VCF si un seul
    variant a chrom:pos est compatible avec ceux ecrits ; sinon les alleles
    ecrits inchanges et complete=False."""
    try:
        if not vcf_path or not os.path.exists(vcf_path):
            return ref, alt, False
        cands = [(r, a) for r, a in _charger_alleles(vcf_path).get((_norm_chrom(chrom), str(pos)), [])
                 if allele_compatible(ref, r) and allele_compatible(alt, a)]
        if len(cands) == 1 and (cands[0][0] != ref or cands[0][1] != alt):
            return cands[0][0], cands[0][1], True
    except Exception:
        pass
    return ref, alt, False
