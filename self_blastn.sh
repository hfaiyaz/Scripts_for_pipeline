#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --account=amc-general
#SBATCH --job-name=self_blastn_C_neo_non_circ
#SBATCH --output=./data/self_blastn_C_neo_non_circ_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

set -eu

QUERY="/scratch/alpine/fhasan1@xsede.org/C_neoformans_non_circular_contigs.fna"

OUT="C_neoformans_non_circular_contigs_self_blastn.tsv"
OUT_2="C_neoformans_non_circular_contigs_self_blastn_filtered.tsv"

echo "Starting BLASTN..."

~/software/ncbi-blast-2.17.0+/bin/blastn \
    -query "$QUERY" \
    -subject "$QUERY" \
    -out "$OUT" \
    -outfmt '6 qseqid sseqid pident length qlen qcovs mismatch gapopen qstart qend sstart send evalue bitscore' \
    -evalue 1e-5 \
    -num_threads "$SLURM_CPUS_PER_TASK"

echo "BLAST finished."

echo "Removing self BLAST hits..."

awk '$1 != $2' "$OUT" > "$OUT_2"

echo "Filtering complete!"
echo "Original rows: $(wc -l < "$OUT")"
echo "Filtered rows: $(wc -l < "$OUT_2")"
echo "Removed rows: $(($(wc -l < "$OUT") - $(wc -l < "$OUT_2")))"

echo "Moving filtered BLAST output..."
mv "$OUT_2" /scratch/alpine/$USER/

echo "Removing unfiltered BLAST output..."
rm "$OUT"
echo "Job completed successfully!"