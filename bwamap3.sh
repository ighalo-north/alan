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

module load bwa/0.7.18
module load samtools/1.22.1

dir=/home/ighalok/scratch/alan/modulo
out=/home/ighalok/scratch/alan/mapped3

declare -a forward=(${dir}/*_R1_trimmed.fastq.gz)

declare -a forward=(${dir}/*_R1_trimmed.fastq.gz)

R1=${forward[${SLURM_ARRAY_TASK_ID}]}

name=${R1}
base=`basename ${name} _R1_trimmed.fastq.gz`
bwa mem -t ${SLURM_CPUS_PER_TASK} \
-M \
/home/ighalok/scratch/alan/ref/dmel-all-chromosome-r6.67.fasta \
${dir}/${base}_R1_trimmed.fastq.gz \
${dir}/${base}_R2_trimmed.fastq.gz \
| awk '$1 ~ /^@/ || $3 ~ /^(2L|2R|3L|3R|4|X|Y|mitochondrion_genome)$/' \
| samtools view -h -b -@ 32 -q 30 -o ${out}/${base}.bam -
#goal vs bwamp2.sh: skip reads where mapq is less than 30
