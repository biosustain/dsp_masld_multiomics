#!/usr/bin/env bash
# orphan_check.sh — are single-read genes orphan mates (mate unmapped)?
# Usage: bash orphan_check.sh M01.bam
#
# Run on the cluster where the catalog-mapped BAMs live (needs samtools). Classifies the read on
# each single-read gene by whether its mate is unmapped (SAM flag 0x8), to test whether the
# numreads==1 genes removed by the >=2 catalog filter are predominantly orphan mates.
#
# RESULT (two samples): NO — orphans are a minority of single-read genes (M01 deep 6.5%,
# M25 shallow 28.7%); most single-read genes have their mate mapped to a different gene
# (catalog redundancy). The >=2 threshold is therefore not primarily an orphan-removal filter.
# See 05_catalog_filter_characterization.Rmd.
set -euo pipefail
BAM="${1:?usage: bash orphan_check.sh <file.bam>}"

echo "### $BAM"
echo "## flagstat (overall properly-paired vs singleton/orphan context)"
samtools flagstat "$BAM"
echo
echo "## per-gene orphan breakdown"
# -F 0x704 matches 'samtools coverage' default (exclude UNMAP,SECONDARY,QCFAIL,DUP),
# so these per-gene counts line up with the numreads column.
samtools view -F 0x704 "$BAM" \
| awk '
  { g=$3; tot[g]++; if (int($2/8)%2==1) orph[g]++ }   # flag 0x8 = mate unmapped
  END {
    for (g in tot) {
      t=tot[g]; o=(g in orph)?orph[g]:0;
      b=(t>6?6:t); genes[b]++; ord[b]+=o; reads[b]+=t;
      if (t==1){ s1++; if(o==1) s1o++ }
    }
    printf "\n1-read genes: %d; read is an ORPHAN (mate unmapped): %d (%.1f%%)\n\n", s1, s1o, 100*s1o/s1;
    printf "%-14s %12s %14s %12s\n","reads/gene","genes","orphan_reads","orphan_frac";
    for (k=1;k<=6;k++) if (genes[k]) printf "%-14s %12d %14d %11.1f%%\n", (k==6?"6+":k), genes[k], ord[k], 100*ord[k]/reads[k];
  }'
