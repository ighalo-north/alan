#!/bin/bash
#SBATCH -t 00-02:59:00
#SBATCH -A def-idworkin
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --out=repeatmaskerout.out
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2020
module load gcc/9.3.0
module load repeatmasker/4.1.1

RepeatMasker -pa 10 -species "Drosophila melanogaster" -gff /home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.fasta
