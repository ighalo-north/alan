#!/bin/bash
#SBATCH -t 00-03:00:00
#SBATCH -A def-idworkin
#SBATCH --cpus-per-task=32
#SBATCH --mem=0 # reserve the whole node
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load fastqc/0.12.1
parallel --will-cite --jobs $SLURM_CPUS_PER_TASK fastqc -t 1  \
-o /home/ighalok/scratch/alan \
{} \
::: /home/ighalok/projects/def-idworkin/ighalok/alan_rawdna/*fastq.gz
