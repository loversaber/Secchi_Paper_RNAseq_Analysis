#!/bin/bash
# Count Mds1 (first two exons), Evi1 and Flt3 with featureCounts 2.0.8.
# Usage: 02_featurecounts_mds1.sh BAM_DIR [THREADS]
set -euo pipefail
bam_dir=$1; threads=${2:-20}
root=$(cd "$(dirname "$0")/.." && pwd)

find "$bam_dir" -name '*_Aligned.out.sort.bam' -print0 | sort -z |
  xargs -0 -n 100000 featureCounts -T "$threads" -t exon -g gene_id \
    -a "$root/resources/mds1_evi1_flt3_GRCm38.gtf" \
    -o "$root/data/featurecounts_mds1_evi1_flt3.txt"
