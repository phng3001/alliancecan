# Create a shared directory
```bash
mkdir shared_dir_name
chgrp def-professor shared_dir_name # group account
chmod -R 2775 shared_dir_name # owner = rwx, group = rwx, others = r-x
setfacl -R -m g::rwx shared_dir_name
setfacl -d -m g::rwx shared_dir_name
setfacl -d -m o::r-x shared_dir_name

# Bash script: disable block
```bash
: <<'END'
echo "This line will not be executed"
END
```

# Data stream
Operator | Function | Syntax
---------|----------|-------
`>` | Redirect stdout | `command > file.txt` or `command 1> file.txt`
`2>` | Redirect stderr | `command 2> error.txt`
`&>` | Redirect all | `command &> log.txt`
`>>` | Append stdout | `command >> files.txt`
`2>>` | Append stderr | `command 2>> errors.txt`
`&>>` | Append all | `command &>> log.txt`

> **Notes:** Redirect to `/dev/null` to hide the corresponding stream (E.g. `command &> /dev/null`)

# Task status marks
Symbol | Code | Meaning
-------|------|--------
 ✅ | "\u2705" | Success / Done
 ❌ | "\u274C" | Failure
 ⚠ | "\u26A0" | Warning
 ☐ | "\u2610" | Pending / Not done

Color | Code
------|-----
Green | "\e[32m"
Red | "\e[31m"
Yellow | "\e[33m"

E.g.
```bash
# ⚠ in yellow
echo -e "\e[33m\u26A0" 
```

# Interactive job
```bash
salloc --time=3:0:0 --ntasks=1 --cpus-per-task=3 --mem-per-cpu=4Gb --account=def-professor
```

# Find files not belonging to specific users
```bash
find /path/to/directory -type f ! -user user1 ! -user user2
```

# Find files belonging to specific group
```bash
find /path/to/directory -group somegroupname
```

# Change group ownership recursively
```bash
chown -h -R owner:groupname /path/to/directory
```

# Google Colab
## Upload
```python
from google.colab import files
upload = files.upload()
```

## Download
```python
from google.colab import files
download = files.download('output.csv')
```

# Fasta header formatting
```bash
# tritrypdb
# >LINF_010005000-T1-p1 | transcript=LINF_010005000-T1 | gene=LINF_010005000 | organism=Leishmania_infantum_JPCM5 | gene_product=Protein of unknown function (DUF2946) | transcript_product=Protein of unknown function (DUF2946) | location=LinJ.01:3710-4711(-) | protein_length=333 | sequence_SO=chromosome | SO=protein_coding_gene | is_pseudo=false
sed -E 's/^>.*gene=([^ ]+).*/>\1/' input.fasta > output.fasta
# >LINF_010005000
```

```bash
# genbank
# >lcl|CP103914.1_prot_XQJ24122.1_1 [locus_tag=NXY56_000001] [protein=Protein of unknown function (DUF2946), putative] [protein_id=XQJ24122.1] [location=complement(3908..4906)] [gbkey=CDS]
sed -E 's/^>.*\[locus_tag=([^]]+)\].*/>\1/' input.fasta > output.fasta
# >NXY56_000001
```

# Parsing GFF/GTF
## GFF
```python
def parse_gff3_attributes(attr_string):
    """Parse GFF attribute string (9th column of a GFF file) into a dictionary."""
    attr_dict = {}
    for item in attr_string.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attr_dict[key] = value
    return attr_dict
```

## GTF
```python
def parse_gtf_attributes(attr_string):
    """Parse GTF attribute string (9th column of a GTF file) into a dictionary."""
    attr_dict = {}
    for key, value in re.findall(r'\s*([^ ;]+)\s+"([^"]+)"', attr_string):
        attrs[key] = value
    return attr_dict
```

# Replace string in each filename
```bash
# Replace 'genes' with 'features' in filenames
for f in *genes*; do mv -- "$f" "${f//genes/features}"; done
```
> Preview before renaming:
```bash
for f in *genes*; do echo mv -- "$f" "${f//genes/features}"; done
```

# Remove the first N lines
## tail
```bash
tail -n +$((N+1)) file.txt
```
## sed
```bash
sed '1,Nd' file.txt
```
## awk
```bash
awk 'NR>N' file.txt
```

# Merge files with the same header
```bash
awk 'FNR==1{if(!hdr){hdr=$0; print; next} if($0!=hdr){print "Headers differ!" > "/dev/stderr"; exit}} FNR>1' *.tsv > merged.tsv
```

# Print lines where all values from column n onward are identical
```bash
# Column 9 in this example
awk -F'\t' -v n=9 '{
    for (i=n+1; i<=NF; i++)
        if ($i != $n) next
    print
}' input.tsv
```

# Remove lines where all values from column n onward are identical
```bash
# Column 9 in this example
awk -F'\t' -v n=9 '{
    for (i=n+1; i<=NF; i++)
        if ($i != $n) {
            print
            next
        }
}' input.tsv
```

# Check positions in gff file
## A specific position
```bash
# One-line version
awk -F'\t' -v chr="chr1" -v pos=1234567 '$3=="gene" && $1==chr {if($4<=pos && $5>=pos){print "WITHIN GENE:",$9; print "Gene start:",$4; print "Gene end:",$5; print "Strand:",$7; overlap=1} if(pos<$4) dist=$4-pos; else if(pos>$5) dist=pos-$5; else dist=0; if(!found || dist<min_dist){min_dist=dist; closest=$9; start=$4; end=$5; strand=$7; found=1}} END {if(!overlap && found){print "NOT WITHIN A GENE"; print "Closest gene:",closest; print "Gene start:",start; print "Gene end:",end; print "Strand:",strand; print "Distance:",min_dist,"bp"}}' annotation.gff3
```

```bash
# Equivalent
awk -F'\t' -v chr="chr1" -v pos=1234567 '

$3 == "gene" && $1 == chr {

    if ($4 <= pos && $5 >= pos) {
        print "WITHIN GENE:", $9
        print "Gene start:", $4
        print "Gene end:", $5
        print "Strand:", $7
        overlap=1
    }

    if (pos < $4)
        dist = $4 - pos
    else if (pos > $5)
        dist = pos - $5
    else
        dist = 0

    if (!found || dist < min_dist) {
        min_dist = dist
        closest = $9
        start = $4
        end = $5
        strand = $7
        found = 1
    }
}

END {

    if (!overlap && found) {
        print "NOT WITHIN A GENE"
        print "Closest gene:", closest
        print "Gene start:", start
        print "Gene end:", end
        print "Strand:", strand
        print "Distance:", min_dist, "bp"
    }
}

' annotation.gff3
```

## A genomic interval
```bash
# One-line version
awk -F'\t' -v chr="chr1" -v start_pos=1230000 -v end_pos=1240000 '$3=="gene" && $1==chr {if(start_pos<=$5 && end_pos>=$4){print "OVERLAPPING GENE:",$9,"Start:",$4,"End:",$5,"Strand:",$7; overlap=1} if(end_pos<$4) dist=$4-end_pos; else if(start_pos>$5) dist=start_pos-$5; else dist=0; if(!found || dist<min_dist){min_dist=dist; closest=$9; gene_start=$4; gene_end=$5; strand=$7; found=1}} END {if(overlap) print "INTERVAL OVERLAPS ONE OR MORE GENES"; else if(found){print "NO GENE OVERLAP"; print "CLOSEST GENE:",closest; print "Start:",gene_start; print "End:",gene_end; print "Strand:",strand; print "Distance:",min_dist,"bp"} else print "No genes found on",chr}' annotation.gff3
```

```bash
# Equivalent, but maybe too long to directly paste on shell
awk -F'\t' -v chr="chr1" -v start_pos=1230000 -v end_pos=1240000 '

$3 == "gene" && $1 == chr {

    # Check whether the interval overlaps the gene
    if (start_pos <= $5 && end_pos >= $4) {

        print "OVERLAPPING GENE:", $9
        print "Gene start:", $4
        print "Gene end:", $5
        print "Strand:", $7
        print "----------------------"

        overlap = 1
    }

    # Calculate distance between interval and gene
    if (end_pos < $4)
        dist = $4 - end_pos

    else if (start_pos > $5)
        dist = start_pos - $5

    else
        dist = 0

    # Identify closest gene
    if (!found || dist < min_dist) {

        min_dist = dist
        closest = $9
        gene_start = $4
        gene_end = $5
        strand = $7
        found = 1
    }
}

END {

    if (overlap) {
        print "INTERVAL OVERLAPS ONE OR MORE GENES"
    }

    else if (found) {

        print "NO GENE OVERLAP"
        print "CLOSEST GENE:", closest
        print "Gene start:", gene_start
        print "Gene end:", gene_end
        print "Strand:", strand
        print "Distance:", min_dist, "bp"
    }

    else {
        print "No genes found on", chr
    }
}

' annotation.gff3
```

# SeqKit
```bash
# Filter out contigs < 500bp
seqkit seq -m 500 input.fasta > output.fasta
```

```bash
# Get summary statistics
seqkit stats input.fasta
```

# Get the total bases covered by BED file
```bash
# Merge overlapping intervals
bedtools sort -i regions.bed | bedtools merge -i - > regions_merged.bed
# Calculate the total number of bases
awk '{sum += $3-$2} END {print sum}' rgions_merged.bed
```

# Get the total bases from fasta file
```bash
# Index fasta file
samtools faidx file.fasta # output file.fasta.fai
# Calculate the total number of bases
awk '{sum += $2} END {print sum}' file.fasta.fai
```

# Get the percentage of the genome covered by BED intervals
```bash
BED=regions.bed
GENOME=genome.fasta.fai

COVERED=$(bedtools sort -i "$BED" | bedtools merge -i - |
awk '{sum += $3-$2} END {print sum}')

TOTAL=$(awk '{sum += $2} END {print sum}' "$GENOME")

awk -v c="$COVERED" -v t="$TOTAL" \
'BEGIN {
    printf "Covered bases: %d\n", c
    printf "Total genome size: %d\n", t
    printf "Genome coverage: %.4f%%\n", (c/t)*100
}'
```

# Jupyter notebook
## Convert notebook to python script
```bash
jupyter nbconvert --to python notebook.ipynb
# output: notebook.py
```

# Python virtual environment
## Create a virtual environment
```bash
# Load python
module load python/3.11.5
# Create the environment, e.g. named ENV
virtualenv --no-download ENV
# Activate the environment
source ENV/bin/activate
# Upgrade pip
pip install --no-index --upgrade pip
# Install cluster-provided packages with --no-index option
pip install numpy --no-index
# Exit the environment
deactivate
```

## Check available wheels
```bash
# Exact name
avail_wheels numpy
# Name containing "num"
avail_wheels "*num*"
# List all available versions
avail_wheels numpy --all-version
# Specify package with/without python version
avail_wheels 'numpy<2' --python 3.11
```

## Replicate environment
### On the original machine
```bash
# Activate the environment
source ENV/bin/activate
# Export installed packages 
pip freeze > requirements.txt
```

### On the new machine
```bash
# Create the environment
virtualenv --no-download ENV
# Activate the environment
source ENV/bin/activate
# Install the same packages
pip install -r requirements.txt
```
