#!/bin/bash
#SBATCH -t 0:30:00
#SBATCH -A def-idworkin
#SBATCH --mem=10G
#SBATCH --cpus-per-task 16
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load grenedalf/0.6.3

grenedalf diversity \
--filter-sample-min-count 5 \
--window-type interval \
--window-interval-width 2000 \
--window-average-policy window-length \
--pool-sizes poolsizes_merged.csv \
--threads 16 \
--allow-file-overwriting \
--sync-path /home/ighalok/scratch/alan/merged_treatments.sync \
--out-dir /home/ighalok/scratch/alan/ \
--file-prefix nov28_2000_mergedsamps \
--no-tajima-d
