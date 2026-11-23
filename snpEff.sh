#!/bin/bash
#SBATCH --account=def-idworkin
#SBATCH --mem-per-cpu=10G
#SBATCH --cpus-per-task=2
#SBATCH --mail-user=ighalok@mcmaster.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --time=00:10:00
#SBATCH --output=snpeff.out

module load StdEnv/2023
module load java/25.36

java -Xmx8g -jar /home/ighalok/scratch/FCscripts_DNA/dropboxera/snpEff/snpEff.jar \
-ud -download Drosophila_melanogaster /home/ighalok/scratch/alan/sig_SNPs.vcf \
> /home/ighalok/scratch/alansig_SNPs_annotated.txt
