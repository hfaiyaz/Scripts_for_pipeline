#!/usr/bin/env python3

import sys
import subprocess
import shutil
import tempfile
from pathlib import Path

# Command-line arguments
input_dir = Path(sys.argv[1]).expanduser().resolve()
blast_db = sys.argv[2]
threads = int(sys.argv[3])
blastn_path = str(Path("~/software/ncbi-blast-2.17.0+/bin/blastn").expanduser())

# Check inputs
if not input_dir.is_dir():
    sys.exit(f"Input directory not found: {input_dir}")

if shutil.which("blastn") is None:
    sys.exit("BLASTN is not available. Load BLAST+ first.")

# Final output in the SAME input directory
output_file = input_dir / "C_auris_DNA_negative_contigs.fa"

# Avoid overwriting previous results
if output_file.exists():
    sys.exit(f"Output already exists: {output_file}")

# Find all .fa files
fa_files = sorted(input_dir.glob("*.fa"))

if not fa_files:
    sys.exit("No .fa files found")


# Read FASTA records
def read_fasta(path):
    header = None
    sequence = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, sequence

                header = line[1:]
                sequence = []
            else:
                if header is None:
                    raise ValueError(f"Invalid FASTA: {path}")
                sequence.append(line)

        if header is not None:
            yield header, sequence


print(f"Found {len(fa_files)} FASTA files", flush=True)

# Temporary working files are removed automatically
with tempfile.TemporaryDirectory(
    prefix=".blast_tmp_",
    dir=input_dir
) as temp:

    temp = Path(temp)

    combined_fasta = temp / "all_contigs.fa"
    blast_results = temp / "blast_hits.tsv"
    temp_output = temp / "C_auris_DNA_unaligned_contigs.fna"

    # Combine all input contigs with unique IDs
    total = 0

    with open(combined_fasta, "w") as combined:

        for fa in fa_files:
            print(f"Reading: {fa.name}", flush=True)

            for header, sequence in read_fasta(fa):

                if not sequence:
                    sys.exit(f"Empty sequence in {fa.name}")

                total += 1
                contig_id = f"q{total:012d}"

                combined.write(f">{contig_id}\n")
                combined.write("\n".join(sequence) + "\n")

    if total == 0:
        sys.exit("No contigs found")

    # Run BLASTN
    cmd = [
        blastn_path,
        "-query", str(combined_fasta),
        "-db", blast_db,
        "-num_threads", str(threads),
        "-evalue", "1e-5",
        "-outfmt", "6 qseqid",
        "-out", str(blast_results)
    ]

    print("Running BLASTN...", flush=True)

    subprocess.run(cmd, check=True)

    # Collect contig IDs with BLAST hits
    aligned_ids = set()

    with open(blast_results) as results:
        for line in results:
            if line.strip():
                aligned_ids.add(line.strip())

    # Extract all contigs without BLAST hits
    counter = 0
    unaligned = 0

    with open(temp_output, "w") as output:

        for fa in fa_files:

            for header, sequence in read_fasta(fa):

                counter += 1
                contig_id = f"q{counter:012d}"

                if contig_id not in aligned_ids:

                    unaligned += 1

                    # Include original filename and contig ID
                    output.write(
                        f">{contig_id}|{fa.name}|{header}\n"
                    )
                    output.write("\n".join(sequence) + "\n")

    if counter != total:
        sys.exit("Input files changed during processing")

    # Move the final combined file into input directory
    temp_output.replace(output_file)


print("\nBLASTN completed")
print(f"Input FASTA files: {len(fa_files)}")
print(f"Total contigs: {total}")
print(f"Contigs with hits: {total - unaligned}")
print(f"Contigs without hits: {unaligned}")
print(f"Output: {output_file}")
