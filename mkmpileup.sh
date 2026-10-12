#!/bin/bash
#SBATCH -t 72:00:00
#SBATCH -A def-idworkin
#SBATCH --mem=32G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load samtools/1.22.1


samtools mpileup -q 30 \
-f /home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.fasta \
/home/ighalok/scratch/alan/sammarkduped/*bam \
-o /home/ighalok/scratch/alan/oct10_raw_samples.mpileup
