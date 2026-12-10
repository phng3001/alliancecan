# Source
https://github.com/dellytools/delly

# Container
delly_v2.8.2.sif

# Usage
## Short read
> **Notes:** For short-reads, it is recommended to use an exclude map (low-mappability regions, low-complexity regions, problematic assembly regions...)

### Structural variant (SV)
1. SV calling for each sample
- Generate scripts from the template `run_apptainer_delly_sr.template.sh`
```bash
bash GenerateScripts_apptainer_delly_variant_calling.sh <template.sh> <sample_list> <scheduler> <container> <ref_fasta_path> <exclude_bed/tsv_path> <mapping_dir_path>
```
- Launch scripts
```bash
bash run_apptainer_delly_sr.template.sh-Launch.sh
```

2. Merge SV sites into a SV site list

E.g.
```bash
apptainer run delly_v2.8.2.sif \
delly merge \
-g ../ref/TriTrypDB-68_LinfantumJPCM5_Genome_Maxicircle.fasta \
-o sv_sites.bcf \
*.delly.sv.bcf
```

3. SV genotyping
- Generate scripts from the template `run_apptainer_delly_sr_genotyping.template.sh`
```bash
bash GenerateScripts_apptainer_delly_genotyping.sh <template.sh> <sample_list> <scheduler> <container> <ref_fasta_path> <exclude_bed/tsv_path> <variant_sites_bcf> <mapping_dir_path>
```
- Launch scripts
```bash
bash run_apptainer_delly_sr_genotyping.template.sh-Launch.sh
```

4. Merge all genotyped samples into a single VCF/BCF
- Load bcftools
```bash
module load StdEnv/2023 gcc/12.3 bcftools/1.22
```

- Merge records based on their variant ID
```bash
bcftools merge \
-m id \
-O b \
-o sv_merged.bcf \
*.delly.sv.geno.bcf
```

- Convert BCF to VCF
```bash
bcftools view sv_merged.bcf > sv_merged.vcf
```

- Generate genotype (GT) matrix 
```bash
{
    printf "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    bcftools query -l sv_merged.vcf | awk '{printf "\t%s", $0}'
    printf "\n"
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO[\t%GT]\n' sv_merged.vcf
} > sv_GT_matrix.tsv
```

### Copy number variant (CNV)

1. CNV calling for each sample
- Generate scripts from the template `run_apptainer_delly_cnv.template.sh`
```bash
bash GenerateScripts_apptainer_delly_variant_calling.sh <template.sh> <sample_list> <scheduler> <container> <ref_fasta_path> <exclude_bed/tsv_path> <mapping_dir_path>
```
- Launch scripts
```bash
bash run_apptainer_delly_cnv.template.sh-Launch.sh
```

2. Merge CNV sites into a CNV site list

E.g.
```bash
apptainer run delly_v2.8.2.sif \
delly merge -e \
-o cnv_sites.bcf \
*.delly.cnv.bcf
```

3. CNV genotyping 
- Generate scripts from the template `run_apptainer_delly_cnv_genotyping.template.sh`
```bash
bash GenerateScripts_apptainer_delly_genotyping.sh <template.sh> <sample_list> <scheduler> <container> <ref_fasta_path> <exclude_bed/tsv_path> <variant_sites_bcf> <mapping_dir_path>
```
- Launch scripts
```bash
bash run_apptainer_delly_cnv_genotyping.template.sh-Launch.sh
```

4. Merge all genotyped samples into a single VCF/BCF
- Load bcftools
```bash
module load StdEnv/2023 gcc/12.3 bcftools/1.22
```

- Merge records based on their variant ID
```bash
bcftools merge \
-m id \
-O b \
-o cnv_merged.bcf \
*.delly.cnv.geno.bcf
```

- Convert BCF to VCF
```bash
bcftools view cnv_merged.bcf > cnv_merged.vcf
```

- Generate copy number (CN) matrix 
```bash
{
    printf "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tEND"
    bcftools query -l cnv_merged.vcf | awk '{printf "\t%s", $0}'
    printf "\n"
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO\t%INFO/END[\t%CN]\n' cnv_merged.vcf
} > cnv_CN_matrix.tsv
```
