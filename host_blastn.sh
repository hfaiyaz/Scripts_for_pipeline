#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --account=amc-general
#SBATCH --job-name=nt_blastn_C_albicans_negative_CircularContigs
#SBATCH --output=./data/nt_blastn_C_albicans_negative_CircularContigs_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

set -eu

QUERY="/scratch/alpine/fhasan1@xsede.org/C_albicans_negative_CircularContigs.fa"
SUBJECT ="/pl/active/Viralogue/blastdb/nt/nt"

OUT="C_albicans_negative_CircularContigs_blastn_results_unique.tsv"
NEGATIVE="C_albicans_negative_CircularContigs_contigs_nt.fna"

echo "Starting BLASTN..."

~/software/ncbi-blast-2.17.0+/bin/blastn \
    -query "$QUERY" \
    -subject "$SUBJECT" \
    -out "$OUT" \
    -outfmt '6 qseqid sseqid pident length qlen qcovs mismatch gapopen qstart qend sstart send evalue bitscore' \
    -evalue 1e-5 \
    -num_threads "$SLURM_CPUS_PER_TASK"

echo "BLAST finished."
echo "Results written to: $OUT"

echo "Extracting contigs without BLAST hits..."

awk -F '\t' '
FILENAME == ARGV[1] {
    hits[$1] = 1
    next
}

/^>/ {
    split(substr($0, 2), header, /[[:space:]]+/)
    id = header[1]
    keep = !(id in hits)
}

keep {
    print
}
' "$OUT" "$QUERY" > "$NEGATIVE"

echo "Extraction finished."
echo "Negative contigs written to: $NEGATIVE"

echo "-----------------------------------"
echo "BLASTN SUMMARY"
echo "-----------------------------------"

echo "Total contigs:"
awk '/^>/ {n++} END {print n+0}' "$QUERY"

echo "Unaligned contigs:"
awk '/^>/ {n++} END {print n+0}' "$NEGATIVE"

echo "Contigs with BLAST hits:"
cut -f1 "$OUT" | sort -u | wc -l

echo "-----------------------------------"
echo "Job completed successfully."
