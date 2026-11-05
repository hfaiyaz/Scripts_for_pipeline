#!/bin/sh
#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=16:00:00
#SBATCH --mem=128G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --account=amc-general
#SBATCH --job-name=DIAMOND_C_auris_RNA
#SBATCH --output=/scratch/alpine/fhasan1@xsede.org/data/DIAMOND_C_auris_RNA_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END


module load diamond

INPUT="/pl/active/Viralogue/c_auris_hmmer_contig_diamond.fna" 
DATABASE="/pl/active/Viralogue/viral_proteins.dmnd"
OUTPUT="c_auris_RNA_diamond_results.csv"

EVALUE="1e-5"
SENSITIVITY="--sensitive"
OUTFMT=6

THREADS="${SLURM_CPUS_PER_TASK}"

diamond blastx \
    --query "$INPUT" \
    --db "$DATABASE" \
    --out "$OUTPUT" \
    --outfmt "$OUTFMT" qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore \
    --threads "$THREADS" \
    --evalue "$EVALUE" \
    "$SENSITIVITY"