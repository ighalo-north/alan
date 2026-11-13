#!/bin/bash
#SBATCH -t 1:30:00
#SBATCH -A def-idworkin
#SBATCH --mem=10G
#SBATCH --cpus-per-task 16
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load grenedalf/0.6.3

grenedalf sync \
 --vcf-path /home/ighalok/scratch/alan/nov9_all_samples.vcf \
--no-header
