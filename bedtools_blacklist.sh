#!/bin/bash
#SBATCH -t 2:00:00
#SBATCH -A def-idworkin
#SBATCH --mem=32G
#SBATCH --out=bedtoolsblacklist.out
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2020
module load bedtools/2.30.0

bedtools intersect -header -v -a /home/ighalok/scratch/alan/oct12_nov7_allsamples.vcf \
-b /home/ighalok/scratch/alan/merged_trouble_regions_sorted.bed \
> /home/ighalok/scratch/alan/blacklisted_samples.vcf
