#!/bin/sh
#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --ntasks=1
#SBATCH --account=amc-general
#SBATCH --job-name=triple_bloom_test
#SBATCH --output=/scratch/alpine/fhasan1@xsede.org/data/triple_bloom_test_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

module load biobloom 

set -euo pipefail

# Input FASTA
FASTA="/scratch/alpine/fhasan1@xsede.org/neoformans_out/C_neoformans_combined_contigs.fna"

# Bloom filters
BF1="/projects/fhasan1@xsede.org/bloom_references/neoformans.bf"
BF2="/projects/fhasan1@xsede.org/bloom_references/hg_input.bf"
BF3="/projects/fhasan1@xsede.org/bloom_references/mm39_input.bf"

# Output
OUTPUT="/scratch/alpine/fhasan1@xsede.org/C_neoformans_triple_noMatch.fasta"

echo "Starting Bloom filter analysis: $(date)"

python ./triple_bloom.py \
    "$FASTA" \
    "$BF1" \
    "$BF2" \
    "$BF3" \
    -t "$SLURM_NTASKS" \
    -o "$OUTPUT"

echo "Finished: $(date)"
echo "Output: $OUTPUT"