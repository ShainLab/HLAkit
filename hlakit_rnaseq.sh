#!/usr/bin/env bash
# hlakit_rnaseq.sh: adds RNA_tumor_Ref, RNA_tumor_Mut, RNA_tumor_MAF to HLAkit's mutation lists.
#
# Usage:
#   hlakit_rnaseq.sh --rnabam tumor_rna.bam --resultdir /path/to/result \
#                    --hlakit /path/to/HLAkit_or_HLAkit_classII --reference hg38 [--threads 8] [--keep-intermediates]
#
#   --resultdir   HLAkit's result/ folder
#   --reference   genome build of the RNA BAM
#
# Output: result/somatic_mutations/hla_somatic_mutations{,_filt}.txt with RNA columns; result/rnaseq/ with the
# STAR BAM, the MAPQ-corrected BAM (both indexed) and copies of the two lists.
# Needs on PATH: samtools, STAR, gatk, Rscript, GNU awk.
set -euo pipefail

usage() { sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-1}"; }

rnabam="" resultdir="" hlakit="" reference="" threads=1 keep=no
while [ $# -gt 0 ]; do
    case $1 in
        -i|--rnabam)    rnabam=$2; shift 2 ;;
        -o|--resultdir) resultdir=$2; shift 2 ;;
        -P|--hlakit)    hlakit=$2; shift 2 ;;
        -r|--reference) reference=$2; shift 2 ;;
        -t|--threads)   threads=$2; shift 2 ;;
        --keep-intermediates) keep=yes; shift ;;
        -h|--help)      usage 0 ;;
        *) echo "Error: unknown option $1" >&2; usage ;;
    esac
done
[ -n "$rnabam" ] && [ -n "$resultdir" ] && [ -n "$hlakit" ] && [ -n "$reference" ] || { echo "Error: --rnabam, --resultdir, --hlakit and --reference are required" >&2; usage; }
[ "$reference" = hg19 ] || [ "$reference" = hg38 ] || { echo "Error: --reference must be hg19 or hg38 (got '$reference')" >&2; exit 1; }
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "Error: --threads must be a positive integer" >&2; exit 1; }

log() { echo "[$(date +'%Y-%m-%d %H:%M:%S')] [hlakit_rnaseq] $*"; }
die() { log "ERROR: $*" >&2; exit 1; }

rnabam=$(cd "$(dirname "$rnabam")" && pwd)/$(basename "$rnabam")
resultdir=$(cd "$resultdir" && pwd)
hlakit=$(cd "$hlakit" && pwd)
export hlakit        # rna_run_mpileup.sh reads $hlakit from the environment

if [ -f "$hlakit/hlakit_classII.sh" ]; then
    class=II; ref=$hlakit/resources/hla_gen_classII.fasta; gtf=$hlakit/resources/hla.classII.gtf; kmer=$hlakit/resources/hla_classII_38mers.txt
    aligned=hlakit_classII.Aligned.sortedByCoord.out_mapqcorrected.bam
elif [ -f "$hlakit/hlakit.sh" ]; then
    class=I;  ref=$hlakit/resources/hla.fasta;            gtf=$hlakit/resources/hla.gtf;          kmer=$hlakit/resources/kmer.txt
    aligned=Aligned.sortedByCoord.out_mapqcorrected.bam
else
    die "$hlakit contains neither hlakit.sh (class I) nor hlakit_classII.sh (class II)"
fi
for f in "$rnabam" "$ref" "$ref.fai" "$gtf" "$kmer" "$hlakit/align_rnaseq.sh" "$hlakit/rna_run_mpileup.sh" "$hlakit/rna_mpileup_counts.R"; do
    [ -s "$f" ] || die "missing or empty: $f"
done
for tool in samtools STAR gatk Rscript; do command -v "$tool" >/dev/null || die "$tool not found on PATH"; done

mutdir=$resultdir/somatic_mutations
muts=$mutdir/hla_somatic_mutations.txt
filt=$mutdir/hla_somatic_mutations_filt.txt
alleles=$resultdir/bamfiles/allelelist_updated.txt
[ -s "$muts" ] || die "HLAkit mutation file not found: $muts"
[ -s "$alleles" ] || die "HLAkit allele list not found: $alleles"

rnadir=$resultdir/rnaseq
case "$rnabam" in "$rnadir"/*) die "the RNA BAM must not be inside $rnadir (align_rnaseq.sh writes Aligned.sortedByCoord.out.bam there)" ;; esac
mkdir -p "$rnadir"
log "HLAkit class $class, RNA BAM $(basename "$rnabam") ($reference), work folder $rnadir"
cols="RNA_tumor_Ref RNA_tumor_Mut RNA_tumor_MAF"

# mutation list without RNA columns from an earlier run
awk -F'\t' -v OFS='\t' -v cols="$cols" '
    FNR == 1 { n = split(cols, C, " "); for (j = 1; j <= n; j++) rc[C[j]] = 1; for (i = 1; i <= NF; i++) if ($i in rc) skip[i] = 1 }
    { out = ""; for (i = 1; i <= NF; i++) if (!(i in skip)) out = out (out == "" ? "" : OFS) $i; print out }
' "$muts" > "$rnadir/hla_somatic_mutations.txt"

finish() {
    cp "$muts" "$rnadir/hla_somatic_mutations.txt"
    if [ -f "$filt" ]; then cp "$filt" "$rnadir/hla_somatic_mutations_filt.txt"; else rm -f "$rnadir/hla_somatic_mutations_filt.txt"; fi
    if [ "$keep" = no ]; then
        local f
        for f in "$rnadir"/* "$rnadir"/.[!.]*; do
            [ -e "$f" ] || continue
            case $(basename "$f") in
                Aligned.sortedByCoord.out.bam|Aligned.sortedByCoord.out.bam.bai|"$aligned"|"$aligned.bai"|hla_somatic_mutations.txt|hla_somatic_mutations_filt.txt) ;;
                *) rm -rf "$f" ;;
            esac
        done
    fi
}

# add_rna_columns <mutation file> <counts file or empty>
add_rna_columns() {
    local target=$1 counts=$2 tmp
    [ -f "$target" ] || return 0
    tmp=$(mktemp "${target}.XXXX")
    awk -F'\t' -v OFS='\t' -v cols="$cols" -v counts="$counts" '
        BEGIN {
            n = split(cols, C, " ")
            if (counts != "") {
                getline hdr < counts; nh = split(hdr, H, "\t")
                for (i = 1; i <= nh; i++) ci[H[i]] = i
                while ((getline line < counts) > 0) {
                    split(line, v, "\t")
                    k = v[ci["CHROM"]] SUBSEP v[ci["POS"]] SUBSEP v[ci["REF"]] SUBSEP v[ci["ALT"]]
                    for (j = 1; j <= n; j++) val[k, j] = v[ci[C[j]]]
                    have[k] = 1
                }
            }
        }
        FNR == 1 {
            for (i = 1; i <= NF; i++) ti[$i] = i
            for (j = 1; j <= n; j++) if (C[j] in ti) skip[ti[C[j]]] = 1
            out = ""; for (i = 1; i <= NF; i++) if (!(i in skip)) out = out (out == "" ? "" : OFS) $i
            for (j = 1; j <= n; j++) out = out OFS C[j]
            print out; next
        }
        {
            k = $ti["CHROM"] SUBSEP $ti["POS"] SUBSEP $ti["REF"] SUBSEP $ti["ALT"]
            out = ""; for (i = 1; i <= NF; i++) if (!(i in skip)) out = out (out == "" ? "" : OFS) $i
            for (j = 1; j <= n; j++) out = out OFS ((k in have) ? val[k, j] : "NA")
            print out
            if (!(k in have) && counts != "") missing++
        }
        END { if (missing) printf "WARNING: %d row(s) of %s had no RNA counts (set to NA)\n", missing, FILENAME > "/dev/stderr" }
    ' "$target" > "$tmp"
    mv "$tmp" "$target"
}

nmut=$(awk 'NR > 1 && NF' "$rnadir/hla_somatic_mutations.txt" | wc -l | tr -d ' ')
if [ "$nmut" -eq 0 ]; then
    log "No somatic mutations to validate; adding empty RNA columns only (no RNA alignment)"
    add_rna_columns "$muts" ""; add_rna_columns "$filt" ""
    finish
    exit 0
fi
log "$nmut mutation(s) to look up in RNA"

cp "$alleles" "$rnadir/allelelist_updated.txt"
log "[1/4] align_rnaseq.sh"
bash "$hlakit/align_rnaseq.sh" --inputbam "$rnabam" --resultdir "$rnadir" --ref "$ref" --gtf "$gtf" \
    --kmer "$kmer" --allelefile "$rnadir/allelelist_updated.txt" --reference "$reference" --threads "$threads" \
    || die "align_rnaseq.sh failed"
for f in rna.tumor.MAPQzero.bam rna.tumor.MAPQnonzero.bam Aligned.sortedByCoord.out.bam "$aligned"; do
    [ -s "$rnadir/$f" ] || die "align_rnaseq.sh did not produce $rnadir/$f"
done

log "[2/4] rna_run_mpileup.sh"
bash "$hlakit/rna_run_mpileup.sh" --resultdir "$rnadir" --somatic_mutations "$rnadir/hla_somatic_mutations.txt" \
    --fastafile "$ref" || die "rna_run_mpileup.sh failed"

log "[3/4] rna_mpileup_counts.R"
Rscript "$hlakit/rna_mpileup_counts.R" --somatic_mutations "$rnadir/hla_somatic_mutations.txt" \
    --rna_tumor_mpileupout_mapq0 "$rnadir/rna_tumor_mapq0_mpileupout.txt" \
    --rna_tumor_mpileupout_mapqnonzero "$rnadir/rna_tumor_mapqnonzero_mpileupout.txt" \
    || die "rna_mpileup_counts.R failed"
counts=$rnadir/hla_somatic_mutations.rna.mpileup_counts.txt
[ -s "$counts" ] || die "rna_mpileup_counts.R did not produce $counts"

log "[4/4] adding $cols to $(basename "$muts") and $(basename "$filt")"
add_rna_columns "$muts" "$counts"
add_rna_columns "$filt" "$counts"
finish
log "Done. RNA-annotated: $muts, $filt (copies and RNA BAMs in $rnadir/)"
