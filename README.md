---
title: "ALAN: Artificial Selection for Light-Avoidance in *Drosophila*"
output: github_document
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(eval = FALSE)
```

# ALAN (Artificial Light At Night)

Artificial selection for ALAN-avoidance (light-avoidance) in *Drosophila melanogaster*, and the bioinformatic pipeline used to analyse the resulting pooled sequencing data.

## Sequencing information

|               |                                                           |
|------------------------------------|------------------------------------|
| **Samples**   | 12 pooled samples of *D. melanogaster* (A1-4, S1-4, C1-4) |
| **Library**   | Shotgun sequencing with PCR                               |
| **Platform**  | Illumina NovaSeq PE150                                    |
| **Read type** | Paired-end                                                |
| **Depth**     | 1500M reads                                               |

## Bioinformatic pipeline for DNA sequencing

**Total runtime:** \~132 hours (\~60 hours without `mpileup`)

1.  Quality check with FastQC (3 hrs)
2.  Trim with BBDuk (1 hr)
3.  Quality check again with FastQC (3 hrs)
4.  Index the reference with `bwa index` (30 min)
5.  Map reads with `bwa mem`, then check mapping stats (3 hrs)
6.  `samtools fixmate` (30 min)
7.  `samtools markdup` (30 min)
8.  `samtools mpileup` (72 hrs)
9.  Extract 2L, 2R, 3L, 3R, X, Y and mitochondrial DNA with `awk` (8 hrs)
10. Call SNPs with PoolSNP, a heuristic SNP caller for pooled sequencing data by Martin Kapun (24 hrs)
11. Identify indels (3 hrs)
12. Create custom blacklist (`after_id_indels.txt`)
13. Mask repeats with RepeatMasker (3 hrs)
14. `bedtools merge` (30 min)
15. Combine per-chromosome VCFs with `sed` and `cat`
16. Add a header to the VCF
17. Blacklist regions with `bedtools` (1 hr)
18. Filter the VCF against trouble regions with `bedtools intersect -v`
19. VCF to sync, then download the sync file to your local machine (30 min)
20. grenedalf:
    - 20a. Diversity (30 min)
    - 20b. F~ST~ (30 min)
21. R scripts:
    - 21a. CMH test (local)
    - 21b. SNP hunt (local)
    - 21c. snpEff (on cluster, 10 min)
    - 21d. Candidate analysis (local)
22. grenedalf frequency sync (30 min)
23. Filter significant F~ST~ BED to VCF (2 hrs)

### Step 15: combine VCFs

Strip the first 18 header lines from each per-chromosome VCF, then concatenate:

```{bash}
sed -i.bak '1,18d' 2L.vcf
sed -i.bak '1,18d' 2R.vcf
sed -i.bak '1,18d' 3L.vcf
sed -i.bak '1,18d' 3R.vcf
sed -i.bak '1,18d' X.vcf
sed -i.bak '1,18d' Y.vcf
sed -i.bak '1,18d' mitochondrion.vcf

cat 2L.vcf 2R.vcf 3L.vcf 3R.vcf X.vcf Y.vcf mitochondrion.vcf > nov7_all_samples.vcf
```

> **Don't forget to put a header on the VCF** (step 16).

### Steps 17-18: filtering a PoolSNP VCF against a "trouble regions" BED

How `nov9_filtered.vcf` was produced from `nov9_all_samples.vcf`: removing variants that fall inside problem regions, after debugging an empty (header-only) output.

| Step | Problem | Fix |
|----------------------|--------------------------------|------------------|
| 1 | `bedtools intersect -v` returned a header-only VCF | Found whole-chromosome rows in the BED |
| 2 | BED contained whole-arm intervals | Removed intervals \> 1 Mb |
| 3 | `nov9_all_samples.vcf` had no header, so bedtools could not read it | Rebuilt a PoolSNP-style header |
| 4 | Filter run | Removed variants in small trouble regions |

#### 1. The original problem

The original job ran:

```{bash}
bedtools intersect -header -v -a all_samples.vcf -b merged_trouble_regions_sorted.bed > blacklisted_samples.vcf
```

`-v` keeps only variants that do **not** overlap the BED. The output contained only the header, so every variant had been removed.

#### 2. Cause: whole-chromosome intervals in the BED

Checking interval widths showed six rows that each spanned an entire chromosome arm (2L, 2R, 3L, 3R, X, Y):

```{bash}
awk '{print $3-$2, $0}' merged_trouble_regions_sorted.bed | sort -nr | head
awk '{s+=$3-$2} END {print s}' merged_trouble_regions_sorted.bed
wc -l merged_trouble_regions_sorted.bed
```

- Total BED coverage: 201,515,243 bp across 1,093 rows
- The six whole-arm rows accounted for about 201.4 Mb of that
- The other 1,087 rows totalled only about 127 kb and looked like real, small trouble regions (mostly \~30 bp windows)

Every variant fell inside a whole-arm row, so `-v` removed all of them.

#### 3. Fix: drop intervals longer than 1 Mb

```{bash}
awk '($3-$2) < 1000000' merged_trouble_regions_sorted.bed > trouble_regions_small.bed
```

The 1 Mb cutoff is a practical threshold, not a biological one.

#### 4. Second problem: the new VCF had no header

`nov9_all_samples.vcf` contained data lines but no `##` or `#CHROM` lines. Without a `##fileformat=VCF` header, bedtools tried to read it as a BED file and failed:

```         
Error: unable to open file or unable to determine types for file nov9_all_samples.vcf
```

The original header was not recoverable, so a new one was built using a working PoolSNP-1.05 VCF as the template. The data lines use the same layout (`GT:RD:AD:DP:FREQ`, `ADP=...;NC=...`), so only the header needed to be rebuilt.

#### 5. Rebuild the header and run the filter

```{bash}
names="a1,a2,a3, a4, s1, s2, s3, s4, c1, c2, c3, c4"
vcf=nov9_all_samples.vcf
out=nov9_all_samples.withheader.vcf

samples=$(echo "$names" | tr -d ' ' | tr ',' '\t')
ncols=$(head -1 "$vcf" | awk -F'\t' '{print NF}')
nsamp=$(echo "$samples" | awk -F'\t' '{print NF}')

if [ "$((ncols-9))" -ne "$nsamp" ]; then
  echo "MISMATCH: VCF has $((ncols-9)) sample columns, you listed $nsamp. Nothing written."
else
  {
    cat <<'EOF'
##fileformat=VCFv4.2
##Source=PoolSnp-1.05
##Reference=/path/to/dmel-all-chromosome-r6.67.fasta
##INFO=<ID=ADP,Number=1,Type=Integer,Description="Average per-sample depth of bases with Phred score >=15">
##INFO=<ID=NC,Number=1,Type=Integer,Description="Number of samples not called">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Reference Counts">
##FORMAT=<ID=AD,Number=1,Type=Integer,Description="Alternative Counts">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##FORMAT=<ID=FREQ,Number=1,Type=Float,Description="Variant allele frequency">
EOF
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$samples"
  } > header.txt
  cat header.txt "$vcf" > "$out"
  bedtools intersect -header -v -a "$out" -b trouble_regions_small.bed > nov9_filtered.vcf
  echo "Total / after filter:"
  grep -vc "^#" "$out"; grep -vc "^#" nov9_filtered.vcf
fi
```

The script checks that the number of sample names matches the number of sample columns before writing anything.

#### Result

| File                              |           Variants |
|-----------------------------------|-------------------:|
| `nov9_all_samples.withheader.vcf` |          2,579,498 |
| `nov9_filtered.vcf`               |          2,579,344 |
| **Removed**                       | **154 (\~0.006%)** |

### Steps 20-23: grenedalf and R scripts

**Order of operations**

1.  Run the **CMH test** (21a) first, because it is the input for the SNP hunting script.
2.  Run the **SNP hunt** (21b), then put its output back onto the remote computer for snpEff.
3.  Run **snpEff** (21c), then use `awk` to trim the output to: chromosome, position, type of SNP, severity, and gene name.
4.  Convert **VCF to sync** (19), then **sync to frequency** (22, grenedalf frequency, 30 min).
5.  Run the **candidate analysis** (21d), which plots frequency.

> **Note:** `dmel.etc.core.fasta` is the same `dmel.etc.fasta` file without the "core" bit in the name. It is just the reference genome, renamed.

### Step 23: filter significant F~ST~ BED to VCF

Takes \~2 hrs.
