#!/bin/bash
#SBATCH -t 3:00:00
#SBATCH -A def-idworkin
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2020
module load python/2.7.18
module load python/3

python3 /home/ighalok/scratch/VCF2sync.py \
--vcf /home/ighalok/scratch/alan/dec22sig_SNPs.vcf \
> /home/ighalok/scratch/alan/dec22sig_SNPs.sync
