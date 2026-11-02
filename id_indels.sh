#!/bin/bash
#SBATCH -t 3:00:00
#SBATCH -A def-idworkin
#SBATCH --mem=10G
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL


module load StdEnv/2020
module load python/2.7.18


python /home/ighalok/scratch/alan/DetectIndels.py \
--mpileup /home/ighalok/scratch/alan/oct12_raw_samples.mpileup \
--minimum-count 1 \
--mask 10 \
> /home/ighalok/scratch/alan/indel_positions_all_samples.txt


#identify sites in proximity of InDels with a minimum count of 1 across all samples pooled and mask sites 10bp up- and downstream of InDel
