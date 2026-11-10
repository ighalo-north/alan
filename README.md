# alan (artificial light at night)
artificial selection for alan-avoidance (or, light-avoidance)

sequencing information
12 samples of Drosophila melanogaster (A1-4, S1-4, C1-4)
Shotgun sequencing with PCR on Illumina technology
Paired-End Reads
Illumina NovaSeq PE150 1500M reads


Bioinformatic Pipeline for DNA Sequencing
Runtime: ~132 hours (60 without the mpileup)
1. fast qc 3hrs
2. trim using bbduk 1hr
3. fast qc 3hrs
4. index with bwa 30mins
5. map with bwa mem (then check mapping stats) 3hrs
6. samtools fixmate 30mins
7. samtools markdup 30mins
8. samtools mpileup 72hrs
9. awk core (extract 2L, 2R, 3L, 3R, Y, and mitochondrial DNA) 8hrs
10. pool SNP (Heuristic SNP caller for pooled sequencing data by Martin Kapun) 24hrs
11. ID indels 3hrs
12. create custom blacklist (after_id_indels.txt)
13. repeatmasker 3hrs
14. betools merge 30mins
15. combine vcf (with sed and cat)
    sed -i.bak '1,18d' 2L.vcf
    sed -i.bak '1,18d' 2R.vcf
    sed -i.bak '1,18d' 3L.vcf
    sed -i.bak '1,18d' 3R.vcf
    sed -i.bak '1,18d' X.vcf
    sed -i.bak '1,18d' Y.vcf
    sed -i.bak '1,18d' mitochondrion.vcf
    cat 2L.vcf 2R.vcf 3L.vcf 3R.vcf X.vcf Y.vcf mitochondrion.vcf > nov7_all_samples.vcf
    put a header on the vcf!!
17. bedtools blacklist 1hr
18. vcf to sync (then download sync to local machine) 30mins
19. grenedalf stuff (before
      diversity 30 mins
      fst 30 mins
20. R scripts:
      cmh test (local)      
      snp hunt (local)
      snp eff (on cluster) 10mins
      candidate analysis (local)
CHM is first because it is the input for the SNP hunting script The SNP hunting output is put back onto the remote computer for snpEff awk out the snpeff output to just be chromosome, position, type of SNP, severity, and gene name vcf to sync sync to frequency then candidate analysis (plots frequency).
note - dmel.etc.core.fasta: the same dmel.etc.fasta file without the core bit in the name. It’s just the reference genome renamed

21. grenedalf frequency sync 30mins
22. filtersigfstbedtovcf 2hrs
