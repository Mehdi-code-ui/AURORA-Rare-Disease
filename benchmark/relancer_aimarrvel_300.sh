#!/bin/bash
# ─────────────────────────────────────────────────────
# benchmark/relancer_aimarrvel_300.sh — Relance AI-MARRVEL sur les 300 VCF
# actuels, sans intervention. A lancer dans WSL APRES preparer_aimarrvel_300.py.
#
# Commande Nextflow identique a /mnt/c/AI_MARRVEL/run_aimarrvel.sh (avril 2026 ;
# meme conf/custom.config, memes references), sauf :
#   - SANS -resume : chaque cas est recalcule entierement ;
#   - dossier de travail PAR CAS sur C: (sur E:, Docker echouait en avril),
#     supprime apres succes.
#
# Robustesse (problemes rencontres en avril) :
#   - verifications avant de commencer (Docker, E:, references visibles depuis
#     un conteneur, espace disque, nextflow) ;
#   - conteneurs nxf-* restes d'un cas precedent supprimes avant chaque cas ;
#   - surveillance (principe de watchdog.sh, avril 2026) : un conteneur nxf-* arrete
#     de travailler (< 1 % de CPU pendant 90 s) est considere bloque et arrete ;
#     un conteneur qui calcule n'est jamais arrete, meme s'il dure longtemps ;
#   - duree maximale par cas : 3 h, puis le cas est note ECHEC et on passe au suivant ;
#   - second passage automatique sur les cas en echec.
# Reprend la ou il s'est arrete. Journal : benchmark/aimarrvel_300_journal.tsv
#
# Usage :  bash /mnt/c/agent_variants/benchmark/relancer_aimarrvel_300.sh
# ─────────────────────────────────────────────────────

BENCH=/mnt/c/agent_variants/benchmark
RES=/mnt/c/agent_variants/resultats
AIM=/mnt/c/AI_MARRVEL
REF=/mnt/e/aimarrvel_ref_clean
WORK_RACINE=/mnt/c/aimarrvel_work_300
LISTE="$BENCH/liste_aimarrvel_300.txt"
JOURNAL="$BENCH/aimarrvel_300_journal.tsv"
DUREE_MAX=3h          # par cas
INACTIF_MAX=3         # controles successifs (toutes les 30 s) a < 1 % de CPU avant arret = 90 s, comme watchdog.sh
ESPACE_MIN_GO=20      # espace libre minimum sur C:

log() { echo "[$(date '+%F %T')] $*"; }
stop() { echo "❌ $*"; exit 1; }

# ══════════════════ Verifications avant de commencer ══════════════════
echo "=== AI-MARRVEL — relance sur les 300 VCF actuels ==="
[ -f "$LISTE" ] || stop "$LISTE introuvable : lancer d'abord preparer_aimarrvel_300.py (CMD)."
[ -d "$RES/archive_aimarrvel_vcf_avril" ] || stop "Anciens resultats non archives : lancer d'abord preparer_aimarrvel_300.py (CMD)."
command -v nextflow >/dev/null || stop "nextflow introuvable dans WSL."
docker ps >/dev/null 2>&1 || stop "Docker ne repond pas : demarrer Docker Desktop (integration WSL activee pour Ubuntu)."

mountpoint -q /mnt/e || sudo mount -t drvfs E: /mnt/e
[ -L /ref_data ] || sudo ln -sf "$REF" /ref_data
[ -d "$REF" ] || stop "$REF inaccessible : brancher le disque E: puis relancer."

# Test d'acces a E: depuis un conteneur (image alpine, sinon aim-lite)
IMAGE=$(docker images --format '{{.Repository}}:{{.Tag}}' | grep -m1 '^alpine:')
[ -n "$IMAGE" ] || IMAGE=$(docker images --format '{{.Repository}}:{{.Tag}}' | grep -m1 'aim-lite')
if [ -n "$IMAGE" ]; then
    docker run --rm --entrypoint ls -v /mnt/e:/mnt/e "$IMAGE" /mnt/e/aimarrvel_ref_clean >/dev/null 2>&1 \
        || stop "Docker ne voit pas E: (/mnt/e). Docker Desktop > Settings > Resources > File sharing, puis Restart."
    log "✅ Docker voit les references sur E: (test avec $IMAGE)"
else
    log "⚠️ Aucune image locale pour tester l'acces a E: depuis Docker : test non fait."
fi
docker images --format '{{.Repository}}:{{.Tag}} {{.ID}}' | grep -E 'aim-lite|ensembl-vep' > /dev/null \
    || log "⚠️ Images AI-MARRVEL (aim-lite, ensembl-vep) absentes : Nextflow devra les telecharger."

LIBRE=$(df -BG --output=avail /mnt/c | tail -1 | tr -dc '0-9')
[ "${LIBRE:-0}" -ge "$ESPACE_MIN_GO" ] || stop "Seulement ${LIBRE} Go libres sur C: (minimum ${ESPACE_MIN_GO} Go)."
log "✅ ${LIBRE} Go libres sur C:"

VERSION=$(cd "$AIM" 2>/dev/null && git log -1 --format='%h %cs' 2>/dev/null)
[ -f "$JOURNAL" ] || printf "run_id\tdebut\tfin\tduree_s\tstatut\tconteneurs_arretes\n" > "$JOURNAL"
echo "# $(date '+%F %T') AI-MARRVEL commit ${VERSION:-inconnu} | sans -resume | work par cas | max $DUREE_MAX" >> "$JOURNAL"
echo "# images : $(docker images --format '{{.Repository}}:{{.Tag}}={{.ID}}' | grep -E 'aim-lite|ensembl-vep|vcftools' | tr '\n' ' ')" >> "$JOURNAL"
mkdir -p "$WORK_RACINE"

# ══════════════════ Outils ══════════════════
nettoyer_conteneurs() {
    local c; c=$(docker ps -aq --filter "name=nxf-")
    [ -n "$c" ] && docker rm -f $c >/dev/null 2>&1
}

# Arrete les conteneurs nxf-* inactifs (< 1 % CPU) pendant INACTIF_MAX controles de 30 s.
surveiller() {
    local fichier=$1 inactif=0 c cpu
    echo 0 > "$fichier"
    while sleep 30; do
        c=$(docker ps -q --filter "name=nxf-")
        if [ -z "$c" ]; then inactif=0; continue; fi
        cpu=$(docker stats --no-stream --format '{{.CPUPerc}}' $c 2>/dev/null | tr -d '%' \
              | awk '{s += $1} END {print s + 0}')
        if awk -v x="$cpu" 'BEGIN {exit !(x < 1)}'; then inactif=$((inactif + 1)); else inactif=0; fi
        if [ "$inactif" -ge "$INACTIF_MAX" ]; then
            log "  ⚠️ conteneur inactif depuis $((INACTIF_MAX * 30)) s (${cpu} % CPU) : arret"
            docker kill $c >/dev/null 2>&1
            echo $(( $(cat "$fichier") + 1 )) > "$fichier"
            inactif=0
        fi
    done
}

lancer_cas() {    # $1 run_id  $2 vcf  $3 hpo  $4 libelle
    local run_id=$1 vcf=$2 hpo=$3 lib=$4
    local OUTDIR="$RES/aimarrvel_${run_id}"
    local CSV="$OUTDIR/${run_id}/prediction/conf_4Model/${run_id}_default_predictions.csv"
    local WORK="$WORK_RACINE/$run_id" KILLS="$WORK_RACINE/${run_id}.arrets"

    log "$lib [RUN] $run_id"
    nettoyer_conteneurs
    rm -rf "$OUTDIR" "$WORK"
    surveiller "$KILLS" & local PID_SURV=$!
    local T0 D0 T1 D1; T0=$(date +%s); D0=$(date '+%F %T')
    # --foreground : sans lui, timeout place Nextflow en arriere-plan et Java
    # est suspendu des qu'il touche au terminal (processus "stopped").
    ( cd "$AIM" && timeout --foreground --kill-after=2m "$DUREE_MAX" nextflow run main.nf \
        -ansi-log false \
        -profile docker \
        -c conf/custom.config \
        --input_vcf "$vcf" \
        --input_hpo "$hpo" \
        --ref_ver hg38 \
        --ref_dir "$REF" \
        --outdir "$OUTDIR" \
        --run_id "$run_id" \
        -w "$WORK" ) < /dev/null > "$WORK_RACINE/${run_id}.log" 2>&1
    local CODE=$?
    kill "$PID_SURV" 2>/dev/null; wait "$PID_SURV" 2>/dev/null
    nettoyer_conteneurs
    T1=$(date +%s); D1=$(date '+%F %T')
    local ARRETS; ARRETS=$(cat "$KILLS" 2>/dev/null || echo 0); rm -f "$KILLS"

    local STATUT
    if [ -f "$CSV" ]; then
        STATUT=OK
        if [ -z "$(find "$OUTDIR" -type l -print -quit)" ]; then rm -rf "$WORK"
        else log "  ⚠️ resultats = liens vers $WORK : dossier de travail conserve"; fi
        log "  ✅ OK ($(( (T1 - T0) / 60 )) min)"
    else
        [ "$CODE" -eq 124 ] && STATUT=ECHEC_DUREE_MAX || STATUT=ECHEC
        log "  ❌ $STATUT ($(( (T1 - T0) / 60 )) min) — voir $WORK_RACINE/${run_id}.log"
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$run_id" "$D0" "$D1" "$((T1 - T0))" "$STATUT" "$ARRETS" >> "$JOURNAL"
}

csv_de() { echo "$RES/aimarrvel_$1/$1/prediction/conf_4Model/$1_default_predictions.csv"; }

# ══════════════════ Passage 1 puis passage 2 (cas en echec) ══════════════════
TOTAL=$(grep -c . "$LISTE")
for PASSAGE in 1 2; do
    A_FAIRE=$(while IFS='|' read -r r v h; do [ -n "$r" ] && [ ! -f "$(csv_de "$r")" ] && echo x; done < "$LISTE" | wc -l)
    [ "$A_FAIRE" -eq 0 ] && break
    log "=== Passage $PASSAGE : $A_FAIRE cas a faire sur $TOTAL ==="
    N=0
    while IFS='|' read -r run_id vcf hpo_file; do
        [ -z "$run_id" ] && continue
        N=$((N + 1))
        [ -f "$(csv_de "$run_id")" ] && continue
        lancer_cas "$run_id" "$vcf" "$hpo_file" "[passage $PASSAGE | $N/$TOTAL]"
    done < "$LISTE"
done

FAITS=$(while IFS='|' read -r r v h; do [ -n "$r" ] && [ -f "$(csv_de "$r")" ] && echo x; done < "$LISTE" | wc -l)
log "=== TERMINE : $FAITS/$TOTAL cas avec resultats AI-MARRVEL | journal : $JOURNAL ==="
if [ "$FAITS" -lt "$TOTAL" ]; then
    echo "Cas sans resultat :"
    while IFS='|' read -r r v h; do [ -n "$r" ] && [ ! -f "$(csv_de "$r")" ] && echo "   $r"; done < "$LISTE"
fi
