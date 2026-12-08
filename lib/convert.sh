#!/usr/bin/env bash
# cramit convert — convert one BAM to CRAM and prove the CRAM holds the same reads.
#
# Usage: cramit convert -r REF [-o OUTDIR] [-l LOGDIR] [-t THREADS]
#                      [-x TAGS] BAM
#   -r REF      reference FASTA the BAM was aligned to (.fa, or bgzipped .fa.gz)
#   -o OUTDIR   write the CRAM here (default: next to the BAM, as NAME.cram)
#   -l LOGDIR   log, stats and status file (default: ./cramit_logs/<name>__<hash>)
#   -t THREADS  threads (default: $SLURM_CPUS_PER_TASK, else 4)
#   -V, --check-tag-values
#               also prove every aux tag VALUE survived, over the whole file.
#               Off by default: it is taken from the stream the stats already
#               come from, so neither file is read twice, and costs about 40%
#               more wall-clock and 70% more CPU. MD and NM are left out (a
#               CRAM reader makes those up for reads that had none).
#   -x TAGS, --remove-tag TAGS
#               drop these aux tags from the CRAM, e.g. -x BI,BD (default: keep
#               every tag). The reads themselves are untouched, so validation
#               still compares every read name, base and quality. cramit checks
#               afterwards that the tags really are gone. THIS LOSES DATA: the
#               tags cannot be recovered from the CRAM, so a BAM deleted later
#               takes them with it.
#
# The BAM is read once: the same stream feeds the CRAM writer, samtools stats
# and samtools flagstat. The new CRAM is then decoded once for its own stats
# and flagstat. It is published (renamed to NAME.cram) only if both match, so
# a NAME.cram written by cramit is always complete and validated.
#
# If NAME.cram already exists, it is not overwritten: it is checked against
# the BAM and kept if it matches.
#
# Aux tags are not part of the read checksums, so cramit also compares the tag
# types of the first records of the BAM and the CRAM: every tag the BAM has
# must have reached the CRAM, bar those -x was told to drop. Tag values are
# left to `cramit deep-check`, or to -V here.
#
# Exit status: 0 validated CRAM in place, 1 not converted (input or conversion
# problem), 2 the CRAM does not match the BAM.
set -euo pipefail
source "$CRAMIT_HOME/lib/common.sh"

REF=""; OUTDIR=""; LOGDIR=""; THREADS="${SLURM_CPUS_PER_TASK:-4}"; REMOVE_TAGS=""; CHECK_TAG_VALUES=0
expand_long_opts "$@"; set -- ${CRAMIT_ARGV[@]+"${CRAMIT_ARGV[@]}"}
while getopts "r:o:l:t:x:Vh" opt; do
    case $opt in
        r) REF="$OPTARG" ;; o) OUTDIR="$OPTARG" ;; l) LOGDIR="$OPTARG" ;; t) THREADS="$OPTARG" ;;
        x) REMOVE_TAGS="$OPTARG" ;; V) CHECK_TAG_VALUES=1 ;;
        h) show_usage "$0" ;; *) show_usage "$0" 1 ;;
    esac
done
shift $((OPTIND - 1))
[ $# -eq 1 ] || show_usage "$0" 1
[ -n "$REF" ] || die "-r REF is required"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "-t must be a positive integer"
[[ "$1" == *.bam ]] || die "not a .bam file: $1"

BAM=$(abspath "$1"); REF=$(abspath "$REF"); NAME=$(basename "$BAM" .bam)
if [ -n "$OUTDIR" ]; then CRAM="$(abspath "$OUTDIR")/$NAME.cram"; else CRAM="${BAM%.bam}.cram"; fi
LOGDIR=$(abspath "${LOGDIR:-cramit_logs/$(sample_key "$BAM")}")
LOG="$LOGDIR/convert.log"
mkdir -p "$LOGDIR"

need_samtools
index_reference "$REF"

# The CRAM writer's -x arguments, empty when no tag is to be removed.
XOPT=()
if [ -n "$REMOVE_TAGS" ]; then
    REMOVE_TAGS=$(check_tags "$REMOVE_TAGS")
    check_remove_tag_support
    XOPT=(-x "$REMOVE_TAGS")
fi

# -V: a digest of every record's tags, taken from the stream that already feeds
# samtools stats, so no file is read a second time. MD and NM are left out
# because a CRAM reader invents them for reads that had none, and the two sides
# are hashed independently, so nothing could tell an invented one from a real
# one. Tags are sorted within each record, since CRAM stores them in its own
# order; sorting awk's fields in place and letting it rebuild the line is about
# twice as fast as assembling a string by hand.
TAGSKIP="MD,NM${REMOVE_TAGS:+,$REMOVE_TAGS}"
TAGSORT='NF < 2 { print; next }
{ for (i = 2; i <= NF; i++) { v = $i; j = i - 1
      while (j > 0 && $j > v) { $(j+1) = $j; j-- } $(j+1) = v } print }'
[ "$CHECK_TAG_VALUES" -eq 0 ] || check_remove_tag_support

log() { printf '%s  %s\n' "$(date '+%F %T')" "$*" | tee -a "$LOG"; }

# Record why this BAM was not converted, and stop.
fail() {   # exit_code reason detail
    write_status "$LOGDIR" failed "$2" "$3"
    log "FAILED ($2): $3"
    echo "cramit: $NAME: $2 — $3 (log: $LOG)" >&2
    exit "$1"
}

first_error() { grep -m1 -E '\[E::|rror|fail' "$1" 2>/dev/null || tail -n1 "$1" 2>/dev/null || true; }

# ── Already done? (checked before anything else, so it holds after the BAM is deleted)
if [ -f "$CRAM" ] && [ -f "$LOGDIR/status" ] \
   && [ "$(cut -f1 "$LOGDIR/status")" = ok ] && [ "$(cut -f4 "$LOGDIR/status")" = "$(stat -c%s "$CRAM")" ]; then
    echo "already done: $CRAM (validated earlier, unchanged since)"
    exit 0
fi

write_status "$LOGDIR" running
START=$(date +%s)
TMP="${CRAM%.cram}.cramit-tmp.$$.cram"
FIFO=""
cleanup() { [ -z "$FIFO" ] || rm -rf "$FIFO"; rm -f "$TMP" "$TMP.crai" "$CRAM.crai.cramit-tmp.$$"; }
on_exit() {
    local rc=$?
    cleanup
    # an unexpected error (not a signal, not fail()) must not leave "running" behind
    if [ "$rc" -ne 0 ] && [ "$rc" -lt 128 ] && [ "$(cut -f1 "$LOGDIR/status" 2>/dev/null)" = running ]; then
        write_status "$LOGDIR" failed internal_error "exit $rc — see $LOG"
    fi
}
trap on_exit EXIT
trap 'exit 143' TERM
trap 'exit 130' INT

{ echo ""; echo "=== cramit convert  $(date '+%F %T')"; } >> "$LOG"
log "BAM:  $BAM"
log "CRAM: $CRAM"
log "REF:  $REF"
[ -z "$REMOVE_TAGS" ] || log "REMOVE TAGS: $REMOVE_TAGS — dropped from the CRAM, and not recoverable from it"
[ "$CHECK_TAG_VALUES" -eq 0 ] || log "checking aux tag values over the whole file (-V)"
log "$(samtools --version | head -1), $THREADS threads, ${CRAMIT_WHERE:-local:$(hostname):$$}"

# ── Inspect the BAM header ────────────────────────────────────
[ -e "$BAM" ] || fail 1 bam_missing "BAM not found: $BAM"
HDR=$(samtools view -H "$BAM" 2> "$LOGDIR/header.err") \
    || fail 1 bam_corrupt "cannot read the BAM header: $(first_error "$LOGDIR/header.err")"
SO=$(awk -F'\t' '$1=="@HD"{for(i=2;i<=NF;i++) if($i~/^SO:/) print substr($i,4)}' <<< "$HDR")
NSQ=$(awk '$1=="@SQ"{n++} END{print n+0}' <<< "$HDR")
if   [ "$NSQ" -eq 0 ];                       then INDEX=no;    WHY="unaligned BAM"
elif [ "$SO" = coordinate ];                 then INDEX=yes;   WHY="coordinate-sorted"
elif [[ "$SO" =~ ^(queryname|unsorted)$ ]];  then INDEX=no;    WHY="$SO-sorted BAM"
else                                              INDEX=maybe; WHY="sort order not stated"
fi
log "index: $INDEX ($WHY)"
QC_OPT=""; [ "$NSQ" -gt 0 ] || QC_OPT="-u"    # quickcheck needs -u for files without @SQ

# Every BAM contig must be in the reference at the same length. Otherwise
# samtools does not fail: it quietly stores reference sequence in the CRAM.
if [ "$NSQ" -gt 0 ]; then
    BAD=$(awk -F'\t' -v fai="$REF.fai" '
        BEGIN { while ((getline l < fai) > 0) { split(l, a, "\t"); len[a[1]] = a[2] } }
        $1 == "@SQ" { sn = ""; ln = ""
            for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); else if ($i ~ /^LN:/) ln = substr($i, 4) }
            if (!(sn in len)) print sn " not in reference"
            else if (len[sn] != ln) print sn " has length " ln " in the BAM, " len[sn] " in the reference" }' <<< "$HDR")
    [ -z "$BAD" ] || fail 1 wrong_reference \
        "$(wc -l <<< "$BAD") contig(s) do not match, e.g. $(head -3 <<< "$BAD" | paste -sd ';' -)"
fi

# ── One decode pass over a file → stats + flagstat (+ optionally a CRAM) ──
# Sets RC_READ RC_PIPE RC_WRITE RC_STATS RC_FLAGSTAT.
FIFO=$(mktemp -d "${TMPDIR:-/tmp}/cramit.XXXXXX")
one_pass() {   # tag input [cram_out]
    local tag="$1" in="$2" out="${3:-}" ps pf pt p tees
    rm -f "$FIFO/s" "$FIFO/f" "$FIFO/t"; mkfifo "$FIFO/s" "$FIFO/f"
    samtools stats - < "$FIFO/s" > "$LOGDIR/$tag.stats" 2> "$LOGDIR/$tag.stats.err" & ps=$!
    samtools flagstat - < "$FIFO/f" > "$LOGDIR/$tag.flagstat" 2> "$LOGDIR/$tag.flagstat.err" & pf=$!
    tees=("$FIFO/s" "$FIFO/f"); pt=""
    if [ "$CHECK_TAG_VALUES" -eq 1 ]; then
        mkfifo "$FIFO/t"
        { samtools view -x "$TAGSKIP" - < "$FIFO/t" 2> "$LOGDIR/$tag.tags.err" \
            | cut -f12- | awk "$TAGSORT" | md5sum > "$LOGDIR/$tag.tagsum"; } & pt=$!
        tees+=("$FIFO/t")
    fi
    set +e
    if [ -n "$out" ]; then
        # 1 decompression thread is plenty; CRAM encoding gets the rest
        samtools view -h -u -@ 1 "$in" 2> "$LOGDIR/$tag.read.err" \
            | tee "${tees[@]}" \
            | samtools view -C -T "$REF" ${XOPT[@]+"${XOPT[@]}"} --output-fmt-option version=3.0 -@ "$THREADS" -o "$out" - 2> "$LOGDIR/cram.write.err"
        p=("${PIPESTATUS[@]}"); RC_WRITE=${p[2]}
    else
        samtools view -h -u -@ "$THREADS" -T "$REF" "$in" 2> "$LOGDIR/$tag.read.err" | tee "${tees[@]}" > /dev/null
        p=("${PIPESTATUS[@]}"); RC_WRITE=0
    fi
    RC_READ=${p[0]}; RC_PIPE=${p[1]}
    wait "$ps"; RC_STATS=$?
    wait "$pf"; RC_FLAGSTAT=$?
    RC_TAGSUM=0; [ -z "$pt" ] || { wait "$pt"; RC_TAGSUM=$?; }
    set -e
}

# Did the BAM pass read every record? samtools can exit 0 after a read error.
check_bam_pass() {
    if [ "$RC_READ" -ne 0 ] || grep -qE 'Read block operation failed|error reading file' "$LOGDIR/bam.read.err"; then
        fail 1 bam_corrupt "the BAM could not be read to the end (truncated or damaged): $(first_error "$LOGDIR/bam.read.err")"
    fi
    if [ "$RC_STATS" -ne 0 ] || [ "$RC_FLAGSTAT" -ne 0 ]; then
        fail 1 validate_error "samtools stats/flagstat failed on the BAM: $(first_error "$LOGDIR/bam.stats.err")"
    fi
    if [ "$RC_TAGSUM" -ne 0 ]; then
        fail 1 validate_error "could not digest the BAM's tags: $(first_error "$LOGDIR/bam.tags.err")"
    fi
}

# Same reads? flagstat must be identical, and so must the samtools stats CHK
# checksums over read names, sequences and base qualities.
same_reads() {
    local a b
    a=$(grep '^CHK' "$LOGDIR/bam.stats" | cut -f2-); b=$(grep '^CHK' "$LOGDIR/cram.stats" | cut -f2-)
    if [ -z "$a" ] || [ -z "$b" ]; then DIFF="no CHK line in samtools stats output"; return 1; fi
    if [ "$a" != "$b" ]; then DIFF="read checksums differ (BAM CHK $a, CRAM CHK $b)"; return 1; fi
    if ! cmp -s "$LOGDIR/bam.flagstat" "$LOGDIR/cram.flagstat"; then DIFF="flagstat differs (see $LOGDIR/*.flagstat)"; return 1; fi
}

# ── Aux tags: what the BAM has, and what reached the CRAM ─────
# The CRAM holds the same reads in the same order as its BAM, so the first
# records of each are the same reads: comparing the tag types found there
# compares like with like, rather than guessing.
TAGCHECK_N=100000
tag_types() {   # file → its distinct aux tag types, sorted, as a comma list
    set +o pipefail
    samtools view -T "$REF" "$1" 2>/dev/null | head -n "$TAGCHECK_N" \
        | awk '{ for (i = 12; i <= NF; i++) t[substr($i, 1, 2)] = 1 }
               END { for (k in t) print k }' \
        | LC_ALL=C sort | paste -sd, -
}
tags_and() {   # the members of list $1 that are also in list $2, in $1's order
    local t out="" IFS=,
    for t in $1; do case ",$2," in *",$t,"*) out="${out:+$out,}$t" ;; esac; done
    printf '%s\n' "$out"
}
tags_not() {   # the members of list $1 that are not in list $2
    local t out="" IFS=,
    for t in $1; do case ",$2," in *",$t,"*) ;; *) out="${out:+$out,}$t" ;; esac; done
    printf '%s\n' "$out"
}

# Same tag values? Only with -V. The digest covers every record of both files,
# so unlike the sampled type check it also catches a tag whose value changed.
same_tags() {
    local a b
    [ "$CHECK_TAG_VALUES" -eq 1 ] || return 0
    if [ "$RC_TAGSUM" -ne 0 ]; then
        DIFF="could not digest the CRAM's tags: $(first_error "$LOGDIR/cram.tags.err")"; return 1
    fi
    a=$(cut -d' ' -f1 "$LOGDIR/bam.tagsum" 2>/dev/null); b=$(cut -d' ' -f1 "$LOGDIR/cram.tagsum" 2>/dev/null)
    if [ -z "$a" ] || [ -z "$b" ]; then DIFF="no tag digest was written"; return 1; fi
    if [ "$a" != "$b" ]; then
        DIFF="aux tag values differ (BAM $a, CRAM $b) — cramit deep-check shows which records"; return 1
    fi
}

# Build an index via a temp name, so a killed run never leaves a partial .crai.
# samtools index fails when the reads are not in position order.
make_index() {   # cram final_crai
    local t="$2.cramit-tmp.$$"
    if samtools index -@ "$THREADS" -o "$t" "$1" 2>> "$LOGDIR/index.err"; then mv -f "$t" "$2"; else rm -f "$t"; return 1; fi
}
NOT_SORTED="the header says coordinate-sorted, but the reads are not in position order (samtools index failed)"

# ── A CRAM is already there: check it, never overwrite it ─────
if [ -f "$CRAM" ]; then
    log "a CRAM already exists — checking it against the BAM (it will not be modified)"
    one_pass bam "$BAM"
    check_bam_pass
    samtools quickcheck $QC_OPT "$CRAM" 2>/dev/null \
        || fail 2 existing_cram_differs "the existing CRAM is incomplete (fails samtools quickcheck): $CRAM"
    one_pass cram "$CRAM"
    if [ "$RC_READ" -ne 0 ] || [ "$RC_STATS" -ne 0 ] || [ "$RC_FLAGSTAT" -ne 0 ]; then
        fail 2 existing_cram_differs "the existing CRAM cannot be decoded with this reference: $(first_error "$LOGDIR/cram.read.err")"
    fi
    same_reads || fail 2 existing_cram_differs "the existing CRAM does not match the BAM: $DIFF"
    same_tags  || fail 2 existing_cram_differs "the existing CRAM does not match the BAM: $DIFF"
    # cramit did not write this CRAM and will not change it, so missing tags
    # are reported rather than treated as a fault of this run.
    EX_BAM_TAGS=$(tag_types "$BAM"); EX_CRAM_TAGS=$(tag_types "$CRAM")
    if [ -n "$REMOVE_TAGS" ]; then
        STILL=$(tags_and "$REMOVE_TAGS" "$EX_CRAM_TAGS")
        [ -z "$STILL" ] || log "NOTE: this CRAM was not made by this run and still carries $STILL, which this run removes — it is kept as it is"
    fi
    EX_LOST=$(tags_not "$(tags_not "$EX_BAM_TAGS" "$EX_CRAM_TAGS")" "$REMOVE_TAGS")
    [ -z "$EX_LOST" ] || log "WARNING: this CRAM does not carry $EX_LOST, which its BAM does. cramit did not write it and cannot fix it; deleting the BAM would lose those tags (cramit deep-check checks it record by record)"
    if [ "$INDEX" != no ] && [ ! -s "$CRAM.crai" ]; then
        if make_index "$CRAM" "$CRAM.crai"; then log "indexed the existing CRAM"
        elif [ "$INDEX" = yes ]; then fail 1 not_sorted "$NOT_SORTED"; fi
    fi
    write_status "$LOGDIR" ok - - "$(stat -c%s "$CRAM")"
    log "OK: the existing CRAM matches the BAM — kept as is"
    exit 0
fi

# ── Convert (single pass over the BAM) ────────────────────────
rm -f "${CRAM%.cram}".cramit-tmp.*        # left by an attempt that was killed
mkdir -p "$(dirname "$CRAM")"
log "converting (BAM read once: CRAM + stats + flagstat) → $(basename "$TMP")"
one_pass bam "$BAM" "$TMP"
check_bam_pass
if grep -q 'Enabling embed_ref' "$LOGDIR/cram.write.err"; then
    fail 1 wrong_reference "samtools had to embed reference sequence in the CRAM — the reference does not match the BAM"
fi
if [ "$RC_WRITE" -ne 0 ] || [ "$RC_PIPE" -ne 0 ]; then
    fail 1 convert_error "writing the CRAM failed: $(first_error "$LOGDIR/cram.write.err")"
fi
log "converted"

# ── Aux tags: the ones asked for are gone, and no others went with them ──
BAM_TAGS=$(tag_types "$BAM"); CRAM_TAGS=$(tag_types "$TMP")
if [ -n "$REMOVE_TAGS" ]; then
    STILL=$(tags_and "$REMOVE_TAGS" "$CRAM_TAGS")
    [ -z "$STILL" ] || fail 1 tags_not_removed \
        "asked samtools to remove $REMOVE_TAGS, but the new CRAM still carries $STILL — the CRAM was discarded, the BAM is untouched"
    WAS=$(tags_and "$REMOVE_TAGS" "$BAM_TAGS")
    if [ -z "$WAS" ]; then
        log "remove tags: the BAM's first $TAGCHECK_N reads carry none of $REMOVE_TAGS — nothing was removed (is the tag name right?)"
    else
        log "remove tags: $WAS were in the BAM, none are left in the CRAM"
    fi
fi
# Every other tag the BAM carries must have reached the CRAM. Tag values are
# not compared here (deep-check does that); a tag type vanishing altogether is
# what this catches, and that is the failure that would cost a whole cohort.
LOST=$(tags_not "$(tags_not "$BAM_TAGS" "$CRAM_TAGS")" "$REMOVE_TAGS")
[ -z "$LOST" ] || fail 2 tags_lost \
    "the BAM's first $TAGCHECK_N reads carry $LOST, and the CRAM's do not — the CRAM was discarded, the BAM is untouched. Pass --remove-tag $LOST if dropping them is what you want"
log "aux tags in the CRAM: ${CRAM_TAGS:-none} (checked over the first $TAGCHECK_N reads)"

# ── Index, as far as the read order allows ────────────────────
case "$INDEX" in
    yes)
        make_index "$TMP" "$TMP.crai" || fail 1 not_sorted "$NOT_SORTED"
        log "indexed" ;;
    maybe)
        if make_index "$TMP" "$TMP.crai"; then log "reads are in position order — indexed"
        else log "reads are not in position order — no index (expected)"; fi ;;
    no)
        log "no index: a $WHY cannot be indexed (expected)" ;;
esac

# ── Validate (single pass over the CRAM) ──────────────────────
samtools quickcheck $QC_OPT "$TMP" 2>/dev/null || fail 1 validate_error "the new CRAM fails samtools quickcheck"
log "validating (CRAM decoded once: stats + flagstat)"
one_pass cram "$TMP"
if [ "$RC_READ" -ne 0 ] || [ "$RC_STATS" -ne 0 ] || [ "$RC_FLAGSTAT" -ne 0 ]; then
    fail 1 validate_error "decoding the new CRAM failed: $(first_error "$LOGDIR/cram.read.err")"
fi
same_reads || fail 2 cram_differs "$DIFF — the CRAM was discarded, the BAM is untouched"
same_tags  || fail 2 tags_differ "$DIFF — the CRAM was discarded, the BAM is untouched"
[ "$CHECK_TAG_VALUES" -eq 0 ] || log "aux tag values match over every record"

# ── Publish: index first, CRAM last (the CRAM's presence marks completion) ──
if [ -f "$TMP.crai" ]; then mv -f "$TMP.crai" "$CRAM.crai"; else rm -f "$CRAM.crai"; fi
mv -f "$TMP" "$CRAM"
BAM_B=$(stat -c%s "$BAM"); CRAM_B=$(stat -c%s "$CRAM")
write_status "$LOGDIR" ok - - "$CRAM_B"
SECS=$(( $(date +%s) - START ))
log "OK: $(human_bytes "$BAM_B") → $(human_bytes "$CRAM_B") ($(awk -v a="$BAM_B" -v b="$CRAM_B" 'BEGIN{printf "%.0f", 100*(1-b/a)}')% smaller) in $((SECS/3600))h$(printf '%02d' $((SECS%3600/60)))m"
