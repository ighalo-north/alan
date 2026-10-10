#!/bin/bash
#SBATCH -t 03:00:00
#SBATCH -A def-idworkin
#SBATCH --array=0-13
#SBATCH --cpus-per-task=32
#SBATCH --mem=20G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load samtools/1.22.1

dir=/home/ighalok/scratch/alan/mapped3
out=/home/ighalok/scratch/alan/mappingstats3

declare -a bamfiles=(${dir}/NS*.bam)

bam=${bamfiles[${SLURM_ARRAY_TASK_ID}]}
base=$(basename "${bam}" .bam)

samtools stats -@ 32 "${bam}" > "${out}/${base}.stats"
