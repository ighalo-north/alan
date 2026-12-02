#!/bin/bash
awk -F'\t' 'BEGIN{OFS="\t"; print "CHROM","POS","TYPE","IMPACT","GENE"}
/^#/ {next}
{
  n = split($8, info, ";")
  ann = ""
  for (i = 1; i <= n; i++)
    if (info[i] ~ /^ANN=/) { ann = substr(info[i], 5); break }
  if (ann == "") next
  m = split(ann, a, ",")
  for (j = 1; j <= m; j++) {
    split(a[j], f, "|")
    print $1, $2, f[2], f[3], f[4]
  }
}' sig_SNPs_annotated.txt > sig_SNPs_trimmed.tsv
