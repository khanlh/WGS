#!/usr/bin/env bash
# Paired-end WGS: Trimmomatic -> BWA-MEM -> samtools sort -> GATK HaplotypeCaller.
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage: pipeline-dna-seq.sh --ref genome.fna --fastq-dir DIR [options]

Required:
  --ref FILE        Reference genome FASTA (uncompressed)
  --fastq-dir DIR   Directory with <sample>_1.fastq.gz and <sample>_2.fastq.gz

Options:
  --out DIR         Output directory (default: results)
  --adapters FILE   Adapter FASTA for Trimmomatic (e.g. TruSeq3-PE.fa);
                    without it only quality trimming is done
  --threads N       Threads (default: 4)
USAGE
}
die() { echo "ERROR: $*" >&2; exit 1; }

REF="" FASTQ_DIR="" ADAPTERS="" OUT="results" THREADS=4

while [[ $# -gt 0 ]]; do
    case "$1" in -h|--help) usage; exit 0 ;; esac
    [[ $# -ge 2 ]] || die "Missing value for $1"
    case "$1" in
        --ref) REF=$2 ;;
        --fastq-dir) FASTQ_DIR=$2 ;;
        --out) OUT=$2 ;;
        --adapters) ADAPTERS=$2 ;;
        --threads) THREADS=$2 ;;
        *) usage >&2; die "Unknown option: $1" ;;
    esac
    shift 2
done

[[ -n "$REF" && -n "$FASTQ_DIR" ]] || { usage >&2; die "Missing required option"; }
[[ -f "$REF" ]] || die "File not found: $REF"
[[ -z "$ADAPTERS" || -f "$ADAPTERS" ]] || die "File not found: $ADAPTERS"
for t in trimmomatic bwa samtools gatk; do command -v "$t" >/dev/null || die "$t is not on PATH"; done

# Check every pair before starting hours of work.
shopt -s nullglob
SAMPLES=()
for r1 in "$FASTQ_DIR"/*_1.fastq.gz; do
    s=$(basename "$r1" _1.fastq.gz)
    [[ -f "$FASTQ_DIR/${s}_2.fastq.gz" ]] || die "Missing R2 file for sample $s"
    SAMPLES+=("$s")
done
[[ ${#SAMPLES[@]} -gt 0 ]] || die "No *_1.fastq.gz files in $FASTQ_DIR"

TRIM_DIR="$OUT/trimmed" MAP_DIR="$OUT/mapped" VCF_DIR="$OUT/vcf"
mkdir -p "$TRIM_DIR" "$MAP_DIR" "$VCF_DIR"

# ------------------ Reference indexes (created once) ------------------
[[ -f "$REF.bwt" ]] || bwa index "$REF"
[[ -f "$REF.fai" ]] || samtools faidx "$REF"
DICT="${REF%.*}.dict"
[[ -f "$DICT" ]] || gatk CreateSequenceDictionary -R "$REF" -O "$DICT"

STEPS=(LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50)
[[ -z "$ADAPTERS" ]] || STEPS=("ILLUMINACLIP:$ADAPTERS:2:30:10" "${STEPS[@]}")

for s in "${SAMPLES[@]}"; do
    echo "[$s] Trimming"
    trimmomatic PE -phred33 -threads "$THREADS" \
        "$FASTQ_DIR/${s}_1.fastq.gz" "$FASTQ_DIR/${s}_2.fastq.gz" \
        "$TRIM_DIR/${s}_1_paired.fastq.gz" "$TRIM_DIR/${s}_1_unpaired.fastq.gz" \
        "$TRIM_DIR/${s}_2_paired.fastq.gz" "$TRIM_DIR/${s}_2_unpaired.fastq.gz" \
        "${STEPS[@]}"

    echo "[$s] Mapping"
    BAM="$MAP_DIR/${s}_sorted.bam"
    # GATK requires a read group; SM becomes the sample name in the VCF.
    bwa mem -t "$THREADS" -R "@RG\tID:${s}\tSM:${s}\tLB:${s}\tPL:ILLUMINA" "$REF" \
        "$TRIM_DIR/${s}_1_paired.fastq.gz" "$TRIM_DIR/${s}_2_paired.fastq.gz" |
        samtools sort -@ "$THREADS" -o "$BAM" -
    samtools index "$BAM"

    echo "[$s] Calling variants"
    gatk HaplotypeCaller -R "$REF" -I "$BAM" -O "$VCF_DIR/${s}.vcf.gz"
done

echo "Done: ${#SAMPLES[@]} sample(s), VCFs in $VCF_DIR"
