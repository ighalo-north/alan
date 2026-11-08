#!/bin/bash
#SBATCH -t 0:30:00
#SBATCH -A def-idworkin
#SBATCH --mem=10G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --out=bedtoolsmerge.out
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2020
module load bedtools/2.30.0

bedtools merge -i /home/ighalok/scratch/alan/trouble_regions_sorted.bed \
> /home/ighalok/scratch/alan/merged_trouble_regions_sorted.bed
