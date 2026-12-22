#!/bin/bash
#SBATCH -t 0-00:30:00
#SBATCH -A def-idworkin
#SBATCH --mem=10G
#SBATCH --cpus-per-task 16
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL


module load StdEnv/2023
module load grenedalf/0.6.3


grenedalf frequency \
--sync-path /home/ighalok/scratch/alan/dec22sig_SNPs.sync \
--reference-genome-fasta /home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.core.fasta \
--threads 16 \
--write-sample-alt-freq \
--allow-file-overwriting \
--out-dir /home/ighalok/scratch/alan/ \
--file-prefix dec22sig_SNPs
