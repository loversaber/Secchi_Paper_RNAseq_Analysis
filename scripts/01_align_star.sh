#!/bin/bash
# Align the Nestorowa et al. single-end Smart-seq2 reads (GSE81682) with STAR 2.7.3a.
# Cleaned version of the script used for the paper; the STAR options are unchanged.
#
# Usage: 01_align_star.sh FASTQ_DIR STAR_INDEX OUT_DIR [THREADS]
#   FASTQ_DIR   uncompressed <sample>.fastq files
#   STAR_INDEX  index of GRCm38 (Ensembl 81) + 92 ERCC spike-ins
set -euo pipefail
fastq_dir=$1; index=$2; out=$3; threads=${4:-24}
mkdir -p "$out"

for fq in "$fastq_dir"/*.fastq; do
  prefix="$out/$(basename "$fq" .fastq)_"
  STAR --runThreadN "$threads" \
       --genomeLoad LoadAndKeep \
       --genomeDir "$index" \
       --outSAMtype SAM \
       --outFilterMultimapNmax 1 \
       --outSAMunmapped Within \
       --outFileNamePrefix "$prefix" \
       --readFilesIn "$fq"
  samtools sort -@ "$threads" -o "${prefix}Aligned.out.sort.bam" "${prefix}Aligned.out.sam"
  samtools index "${prefix}Aligned.out.sort.bam"
  rm "${prefix}Aligned.out.sam"
done

STAR --genomeLoad Remove --genomeDir "$index" --outFileNamePrefix "$out/unload_"
