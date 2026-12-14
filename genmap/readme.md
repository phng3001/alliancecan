# Source
https://github.com/cpockrandt/genmap

# Function
GenMap computes the uniqueness of k-mers for each position in the genome while allowing for up to e mismatches

# Container
genmap_v1.3.0.sif

# Usage
## Build the reference genome index
```bash
apptainer run genmap_v1.3.0.sif \
genmap index \
-F reference.fasta \ # input reference genome fasta file
-I reference_index   # output directory to store the index
```

## Compute the mappability
```bash
apptainer run genmap_v1.3.0.sif \
genmap map \
-K 150 \                           # k-mer size
-E 2 \                             # mismatches allowed
-I reference_index \               # input reference genome index directory 
-O reference_mappability_K150_E2 \ # output prefix
-t -w -bg
```

## Build exclusion BED file
- Load bedtools
```bash
module load StdEnv/2023 bedtools/2.31.0
```
- Extract genomic ranges where mappability is < 1, i.e. not unique
```bash
awk 'BEGIN {OFS="\t"}
    $4 < 1 {
        print $1, $2, $3
    }' reference_mappability_K150_E2.bedgraph \
    | bedtools sort -i - \
    | bedtools merge -i - \
    > reference_exclusion_150bp_E2.bed
```

## Combine with other exclusion BED files (optional)
E.g.
```
genmap_low_mappability.bed
windowmasker_repeats.bed
repeatmasker_repeats.bed
assembly_gaps.bed
chromosome_ends.bed
```
Merge overlapping or adjacent intervals
```bash
cat \
    genmap_low_mappability.bed \
    windowmasker_repeats.bed \
    repeatmasker_repeats.bed \
    assembly_gaps.bed \
    chromosome_ends.bed \
    > exclusion_all.bed

bedtools sort \
    -i exclusion_all.bed \
    -g reference.fasta.fai \
    | bedtools merge -i - \
    > exclusion_merged.bed
```