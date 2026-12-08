#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=2:00:00
#SBATCH --mem=4G
#SBATCH --ntasks=1
#SBATCH --account=amc-general
#SBATCH --job-name=merge_final_contigs_neoformans
#SBATCH --output=/scratch/alpine/fhasan1@xsede.org/data/merge_final_contigs_neoformans_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

echo "Job ID: ${SLURM_JOB_ID}"
echo "Starting merge: $(date)"

python3 ./merge_final_contigs.py /scratch/alpine/fhasan1@xsede.org/neoformans_out/ C_neoformans_combined_contigs.fna

echo "Merge completed: $(date)"