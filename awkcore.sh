#!/bin/bash

#SBATCH --account=def-idworkin
#SBATCH --mem-per-cpu=5G
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL


in=/home/ighalok/scratch/alan
out=/home/ighalok/scratch/alan/SNP_calling
filename=oct12_raw_samples.mpileup

awk '{if ($1 == "2L") {print $0}}' \
${in}/${filename} \
> ${out}/2L.mpileup


awk '{if ($1 == "2R") {print $0}}' \
${in}/${filename} \
> ${out}/2R.mpileup


awk '{if ($1 == "3L") {print $0}}' \
${in}/${filename} \
> ${out}/3L.mpileup


awk '{if ($1 == "3R") {print $0}}' \
${in}/${filename} \
> ${out}/3R.mpileup


awk '{if ($1 == "X") {print $0}}' \
${in}/${filename} \
> ${out}/X.mpileup

awk '{if ($1 == "Y") {print $0}}' \
${in}/${filename} \
> ${out}/Y.mpileup

awk '{if ($1 == "mitochondrion_genome") {print $0}}' \
${in}/${filename} \
> ${out}/mitochondrion.mpileup
