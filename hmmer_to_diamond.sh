#!/bin/sh
#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=16:00:00
#SBATCH --mem=128G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --account=amc-general
#SBATCH --job-name=DIAMOND_C_neo
#SBATCH --output=/scratch/alpine/fhasan1@xsede.org/data/DIAMOND_C_neo_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

set -euo pipefail

module load diamond

# ==========================================
# USER-DEFINED VARIABLES
# ==========================================

HMMER_INPUT="/scratch/alpine/fhasan1@xsede.org/C_neoformans_all_hmm.tsv"
FASTA_INPUT="/scratch/alpine/fhasan1@xsede.org/C_neoformans_triple_noMatch.fasta"
OUTPUT="/scratch/alpine/fhasan1@xsede.org/C_neoformans_diamond_results.tsv"

# ==========================================
# RUN PIPELINE
# ==========================================

echo "Starting HMMER to DIAMOND pipeline"
echo "Start time: $(date)"

python3 -u ./hmmer_to_diamond.py \
    "$HMMER_INPUT" \
    "$FASTA_INPUT" \
    "$OUTPUT" \
    --threads "$SLURM_CPUS_PER_TASK" \
    --evalue 1e-5 \
    --outfmt 6

echo "Pipeline completed successfully"
echo "End time: $(date)"