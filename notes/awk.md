# awk basic

```bash
awk [options] 'criteria {action}' <path/to/file>
```

## If-Else
```bash
awk '{ if (condition) {action} else {action} }' <path/to/file>
```

## BEGIN and END blocks
```bash
awk 'BEGIN {} {action} END {}' input file
```
* `BEGIN {}` executes commands before processing any input
* `END {}` executes commands after all input processed
  

## Print selected columns from input file
* By default, `awk` treats any whitespace (spaces or tabs) as the field separator (FS)
```bash
# 1st, 3rd and 5th columns
awk '{print $1,$3,$5}' input.txt
```
* Use `-F` flag  to specify the input field separator
```bash
# csv file
awk -F',' '{print $1,$3,$5}' input.csv
```
* Use `-v` flag and the built-in variable `OFS` to specify the output field separator
```bash
awk -v OFS="\t" '{print $1,$3,$5}' input.txt
```
> **Notes:** Use double quotes `""` to escape sequences like `\t` (tab), `\n` (new line), etc

### Example: Convert a CSV to a TSV by selecting and reordering columns
* Input: `data.csv`
```
gene_id,sample_id,expression_value,status
GENE_1,SAMPLE_A,45.6,OK
GENE_2,SAMPLE_B,88.8,FAIL
```
* Goal: Extract columns 2, 1, and 3 in that order, converting from CSV (comma-separated) to TSV (tab-separated)
* `awk` solution: 
```bash
awk -F',' -v OFS="\t" '{print $2, $1, $3}' data.csv
```
* Output:
```
sample_id   gene_id expression_value
SAMPLE_A	GENE_1	45.6
SAMPLE_B	GENE_2	88.8
```

## Filter by column value
### String
```bash
# Print lines where the 2nd column value is "folA"
awk -F"\t" '$2 == "folA"' genes.tsv
```
```bash
# case-insensitive
awk -F"\t" 'tolower($2) == "fola"' genes.tsv
```
```bash
# Print lines where the 2nd column value is not "folA"
awk -F"\t" '$2 != "folA"' genes.tsv
```
```bash
# Print lines where the 3rd column value starts with "spr"
awk '$3 ~ /^spr/' genes.tsv
# or
awk -v str="spr" '$3 ~ "^"str {print}' genes.tsv
```
```bash
# Print lines where the 3rd column value does not ends with "_gene"
awk '$3 !~ /_gene$/' genes.tsv
# or
awk -v str="_gene" '$3 !~ str"$"' genes.tsv
```

### Numeric value
```bash
# Print lines where the 3rd column value > 50
awk -F"\t" '$3 > 50' genes.tsv
```
```bash
# Print lines where the 3rd column value > the 5th column value
awk '$3 > $5' genes.tsv
```

### Combine multiple conditions
```bash
# Print lines where the 3rd column > 30 AND the 5th column < 80
awk -F"\t" '$3 > 30 && $5 < 80' genes.tsv
```
```bash
# Print lines where the 3rd column > 30 OR the 2nd column is "folA"
awk -F"\t" '$3 > 30 || $2 == "folA"' genes.tsv
```
```bash
# Skip header (#) AND print lines where the 3rd column < 50
awk -F"\t" '!/^#/ && $3 < 50' genes.tsv
```

### Regular expression
```bash
# Print lines where the 5th column matches the regular expression
# This regular expression means "start with a lowercase letter a–f"
awk -F"\t" '$5  ~ /^[a-f]/' file.txt
```
```bash
# Print lines where the 5th column does not match the regular expression
awk -F"\t" '$5  !~ /^[a-f]/' file.txt
```
```bash
# Filter out lines where the 5th column contains foo but does not contain bar
awk -F"\t" '!($5 ~ /foo/ && $5 !~ /bar/)' file.txt
# or
awk -F"\t" '$5 !~ /foo/ || $5 ~ /bar/' file.txt
```

## Duplicate handling 
```bash
# Removes exact duplicate lines (based on all columns)
awk '!seen[$0]++' file.txt
```
```bash
# Print duplicate lines (based on all columns)
awk 'seen[$0]++' file.txt
```
```bash
# Print unique value of the 1st column
awk '!arr[$1]++ {print $1}' file.txt
```
```bash
# Keep first line per unique value in the 2nd column
awk '!arr[$2]++' file.txt
```
```bash
# Keep last occurence per unique value in the 2nd column
tac file.txt | awk '!arr[$2]++' | tac
```
```bash
# Keep first line per unique combination of columns 1 and 2
awk '!seen[$1 FS $2]++' file.txt
```

## Remove lines where all values from column n onward are identical
```bash
# Column 9 in this example
awk -F'\t' '{
    same=1
    for (i=10; i<=NF; i++) {
        if ($i != $9) {
            same=0
            break
        }
    }
    if (!same) print
}' input.tsv > output.tsv
```

## Compute sum & mean
* By default `awk` converts non-numeric strings to 0
```bash
# Print sum of the 1st column 
awk '{sum+=$1} END {print sum}' file.txt
```
```bash
# Print mean of the 2nd column
awk '{x+=$2} END {print x/NR}' file.txt # no header
# or
awk 'NR>1 {x+=$2; n++} END {if(n>0) print x/n}' file.txt # skip the first line
```

## Merge files with the same header
### Basic
```bash
awk 'FNR==1 && NR!=1{next;}{print}' *.csv
```
or
```bash
awk 'NR==1 || FNR > 1' *.txt
```
### Check headers matching first
```bash
awk 'FNR==1{if(!hdr){hdr=$0; print; next} if($0!=hdr){print "Headers differ!" > "/dev/stderr"; exit}} FNR>1' *.tsv > merged.tsv
```

## Add a string to a specific column
```bash
awk -F',' 'BEGIN { OFS="," } { $2 = $2 "_suffix"; print }' input.txt
```
### Modify file in place
```bash
awk -F',' 'BEGIN { OFS="," } { $2 = $2 "_suffix"; print }' input.txt > tmp && mv tmp input.txt
```
### Skip the header
```bash
awk -F',' 'BEGIN { OFS="," } NR == 1 { print; next } { $2 = $2 "_suffix"; print }' input.txt
```
or
```bash
awk -F',' 'BEGIN { OFS="," } NR > 1 { $2 = $2 "_suffix" } { print }' input.txt
```

## Calculate the length of each sequence in a fasta file
```bash
awk 'BEGIN {OFS="\t"} 
     /^>/ {if (seqlen) print seqid, seqlen; seqid = substr($1, 2); seqlen = 0; next} 
     {seqlen += length($0)} 
     END {if (seqlen) print seqid, seqlen}' file.fasta
```
or
```bash
awk '$0 ~ ">" {if(NR>1) print c; c=0; printf substr($0,2,100) "\t"} $0 !~ ">" {c+=length($0)} END {print c}' file.fasta
```

### Example
#### Input `file.fasta`
```bash
>seq1
ATGCATGC
>seq2
GATTACATTGG
>seq3
A
```
#### Output
```bash
seq1 8
seq2 11
seq3 1
```

## Split a multi fasta file into individual fasta files 
```bash
awk '/^>/{s=substr($1,2) ".fasta"} {print > s}' multi.fasta
```
### Example
#### Input `multi.fasta`
```bash
>seq1 description 1
ATGC
>seq2 description 2
GATTACA
>seq3 description 3
TTGGAA
```
#### Output
* `seq1.fasta`
```bash
>seq1 description 1
ATGC
```
* `seq2.fasta`
```bash
>seq2 description 2
GATTACA
```
* `seq3.fasta`
```bash
>seq3 description 3
TTGGAA
```

## Filter FASTA sequences by length
```bash
awk '
/^>/ { if(seq) {
            if(length(seq) >= 1000) print header "\n" seq;
       }
       header=$0; seq=""; next
}
{ seq = seq $0 }
END {
    if(length(seq) >= 1000) print header "\n" seq;
}' input.fasta > output.fasta
```
or 
```bash
awk -v cutoff=1000 '
/^>/ {
    if (seq) {
        if (length(seq) >= cutoff) print header "\n" seq;
    }
    header = $0; seq = "";
    next
}
{
    seq = seq $0
}
END {
    if (length(seq) >= cutoff) print header "\n" seq;
}' input.fasta > output.fasta
```

## Convert wrapped-sequence format FASTA into single-line format
```bash
awk '/^>/ {if (seq) print seq; print; seq=""; next} {seq = seq $0} END {print seq}' input.fasta > output.fasta
```

## Replace missing values with NA
```bash
awk '{
    for (i=1; i<=NF; i++) {
        if ($i == "." || $i == "") $i="NA"
    }
    print
}' table.txt
```