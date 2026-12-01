#!/bin/bash

awk -F '\t' 'BEGIN {OFS="\t"}

# Preserve all VCF headers
/^#/ {
    print
    next
}

{
    n = split($8, info, ";")

    newinfo = ""

    for (i = 1; i <= n; i++) {
        if (info[i] ~ /^ANN=/) {
            sub(/^ANN=/, "", info[i])

            num = split(info[i], annotations, ",")

            for (j = 1; j <= num; j++) {
                split(annotations[j], ann, "|")

                if (newinfo != "") newinfo = newinfo ","

                newinfo = newinfo ann[2] "|" ann[3] "|" ann[4]
            }
        }
    }

    $8 = "ANN=" newinfo
    print
}' sig_SNPs.vcf \
> sig_SNPs_trimmed.vcf
