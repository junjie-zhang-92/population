# population
population genetic diversity

The code in the **Call_snp** file completes the conversion from individual sample FASTQ files to gVCF files.

The code in the **Filter SNPs** file completes the merging of all gVCF files, hard filtering, soft filtering, and LD filtering.

The code for Phylogenetic, PCA, and admixture analyses is contained in the **Phylogenetic-fasttree**, **pca**, and **admixture** files, respectively. Among these, phylogenetic trees can be constructed using multiple methods, with FastTree being recommended.

The code in the **Fastq_multx** file can demultiplex pooled sequencing samples based on the adapter/barcode file.

**Extract_part_of_samples** can extract a subset of samples from a VCF file while keeping the number of SNP sites unchanged.

**Extract_part_of_SNP** can extract a subset of SNPs from a VCF file while keeping the number of samples unchanged.

**Ld_filtered** can perform LD filtering; this step is also included in the Filter SNPs file.

The code in the **Pi_hw_fst_td** file completes the assessment of population diversity.

The code in the **Vcf_missing_rate** file can calculate missingness statistics for samples and SNP sites.

The code in the **Save key snps by IBD and busco** file can perform the joint screening of key SNPs based on BUSCO and IBD. This pipeline has been optimized to select the top 50 SNP sites for subsequent marker development.

The code in the **PopLDdecay** file completes LD filtering plot generated from the VCF file without LD filtering.
