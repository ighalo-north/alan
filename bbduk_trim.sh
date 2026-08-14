#!/bin/bash
#SBATCH --account=def-idworkin
#SBATCH --array=0-26
#SBATCH --cpus-per-task=8
#SBATCH --mem=10G
#SBATCH --time=1:00:00
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load bbmap/39.06

in=/home/ighalok/projects/def-idworkin/ighalok/alan_rawdna/
out=/home/ighalok/scratch/alan/trimmed/

forward=(${in}/*_R1.fastq.gz)

R1var=${forward[${SLURM_ARRAY_TASK_ID}]}
adaptors=/home/ighalok/scratch/AllAdapters.fa

filename=${R1var##*/}
base=${filename%_R1.fastq.gz}

bbduk.sh \
in1=${in}/${base}_R1.fastq.gz  \
in2=${in}/${base}_R2.fastq.gz \
out1=${out}/${base}_R1_trimmed.fastq.gz \
out2=${out}/${base}_R2_trimmed.fastq.gz \
ref=${adaptors} \
threads=32 \
ktrim=r k=27 mink=9 hdist=1 tpe tbo \
qtrim=rl trimq=30 minlength=36 maq=25

#k31
#k20
#k27
