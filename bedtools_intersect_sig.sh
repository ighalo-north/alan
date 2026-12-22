#!/bin/bash
#SBATCH -t 1:00:00
#SBATCH -A def-idworkin
#SBATCH --mem=32G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL


module load StdEnv/2020
module load bedtools/2.30.0


bedtools intersect -header -wa -a /home/ighalok/scratch/alan/nov9_filtered.vcf \
-b /home/ighalok/scratch/alan/CMH_and_FSTmerged_overlap_windows.bed \
> /home/ighalok/scratch/alan/dec22sig_SNPs.vcf
