#!/bin/bash
# P=NP

# Check if the correct number of arguments is provided
if [ "$#" -ne 8 ]; then
    echo "Usage: bash $0 <template.sh> <sample_list> <scheduler> <container> <ref_fasta_path> <exclude_bed/tsv_path> <variant_sites_bcf> <mapping_dir_path>"
    exit 1
fi

# Parse the arguments
template="$1"
sample_list="$2"
scheduler="$3"
container="$4"
reference_path="$5"
exclude_map_path="$6"
variant_sites="$7"
mapping_dir_path="$8"

# Set variables
massiveSubmit=$template"-Launch.sh"

# Clear or create files
> "$massiveSubmit"

# Script cloning
for i in $(cat $sample_list)
do
    item=$template-$i.sh
    sed "s/__SAMPLE__/$i/g" $template > $item
    echo $scheduler $item $container $reference_path $exclude_map_path $variant_sites $mapping_dir_path >> $massiveSubmit
done
