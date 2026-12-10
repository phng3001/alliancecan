#!/bin/bash
# P=NP
#SBATCH --account=def-mouellet
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=__SAMPLE___delly_cnv_genotyping

######### Preprocessing #########

# Check if the correct number of arguments is provided
if [ "$#" -ne 5 ]; then
    echo "Usage on terminal: bash $0 <container> <ref_fasta_path> <exclude_bed/tsv_path> <cnv_sites_bcf> <mapping_dir_path>"
    echo "Usage on cluster: sbatch $0 <container> <ref_fasta_path> <exclude_bed/tsv_path> <cnv_sites_bcf> <mapping_dir_path>"
    exit 1
fi

# Load modules
module purge
module load StdEnv/2023 apptainer/1.3.5 
# module load StdEnv/2023 gcc/12.3 bcftools/1.22

# Export variables
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
# export TMPDIR=${SLURM_TMPDIR:-$HOME/scratch/} 
# I don't know why but the above line causes error while running on compute nodes
# e.g. "--tmpdir '/localscratch/phng3001.40951974.0' is not a directory"
export TMPDIR=$HOME/scratch/

# Asign arguments to variables
container="$1"
reference_path="$2"
exclude_map_path="$3"
cnv_sites="$4"
mapping_dir_path="$5"

# Declare variables
sample_id=__SAMPLE__
bam_path=$(realpath $mapping_dir_path/__SAMPLE__/__SAMPLE___sorted_dedup_reads.bam)



######### CNV genotyping #########

apptainer run \
-W $TMPDIR \
$container delly cnv \
-v $cnv_sites \
--genome $reference_path \
--exclude $exclude_map_path \
--outfile ${sample_id}.delly.cnv.geno.bcf \
$bam_path 

# bcftools view ${sample_id}.delly.cnv.geno.bcf > ${sample_id}.delly.cnv.geno.vcf



# Save stdout
if [[ -n "$SLURM_JOB_ID" && "$SLURM_JOB_ID" -ne 0 ]]; then
    sacct -j $SLURM_JOB_ID --format=JobID%16,Submit,Start,Elapsed,NCPUS,ExitCode,NodeList%8
    #sacct -j $SLURM_JOB_ID --format=JobID%16,Submit,Start,Elapsed,NCPUS,ExitCode,NodeList%8,MaxRSS    
    if [[ -f "slurm-${SLURM_JOB_ID}.out" ]]; then
        mv slurm-${SLURM_JOB_ID}.out __SAMPLE___delly_cnv_genotyping-${SLURM_JOB_ID}.out
    fi
fi
