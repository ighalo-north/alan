#!/bin/bash
#SBATCH --account=def-idworkin
#SBATCH -t 24:00:00
#SBATCH --array=0-8
#SBATCH --cpus-per-task=32
#SBATCH --mem=400G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

dir=/home/ighalok/scratch/alan/SNP_calling

declare -a forward=( ${dir}/*.mpileup )

# get the individual reads.
R1=${forward[${SLURM_ARRAY_TASK_ID}]}

base=`basename ${R1} .mpileup`

bash /home/ighalok/scratch/PoolSNP-v.1.0.1/PoolSNP.sh \
mpileup=${dir}/${base}.mpileup \
output=${dir}/${base} \
reference=/home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.fasta \
names=a1,a2,a3, a4, s1, s2, s3, s4, c1, c2, c3, c4 \
max-cov=0.98 \
min-cov=25 \ #only looking at this site if at least x # of reads at a posiiton to be considered
min-count=10 \
min-freq=0.02 \ # --> 1% of alleles of interest
miss-frac=0.1 \ #decrease this to increase # of SNPs; 0.2 is between 2/12 and 2/13
jobs=32 \
BS=1 \
