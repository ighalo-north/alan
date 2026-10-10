#!/bin/bash
#SBATCH -t 0:30:00
#SBATCH -A def-idworkin
#SBATCH --array=0-12
#SBATCH --cpus-per-task=32
#SBATCH --mem=30G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load samtools/1.22.1

in=/home/ighalok/scratch/alan/mapped3
out=/home/ighalok/scratch/alan/samfixmated

declare -a forward=( ${in}/*.bam )


R1=${forward[${SLURM_ARRAY_TASK_ID}]}


base=`basename ${R1} .bam`


samtools sort -n -@ 32 ${in}/${base}.bam |
samtools fixmate -m -u -@ 32 - ${out}/${base}.bam
#samtools sort -@ 32 '-' |
#samtools markdup -l 125 -r -s -f stats.txt -d 100 -@ 32 '-' \
#${out}/${base}.bam
