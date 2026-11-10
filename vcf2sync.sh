#!/bin/bash
#SBATCH -t 01:30:00
#SBATCH -A def-idworkin
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --out=vcf2sync.out
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2020
module load python/2.7.18
module load python/3

python /home/ighalok/scratch/VCF2sync.py \
--vcf /home/ighalok/scratch/alan/nov9blacklisted_samples.vcf \
> /home/ighalok/scratch/alan/nov9blacklisted_samples.sync
