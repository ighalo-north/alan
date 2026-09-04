#!/bin/bash
#SBATCH -t 00-00:30:00
#SBATCH -A def-idworkin
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --out=bwaindex.out
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load bwa/0.7.18

bwa index /home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.fasta
