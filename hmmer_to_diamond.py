#!/usr/bin/env python3

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

# ==========================================
# HARDCODED DIAMOND DATABASE
# ==========================================

DATABASE = "/pl/active/Viralogue/viral_proteins.dmnd"

# ==========================================
# DIAMOND OUTPUT COLUMNS
# Same as original BLASTX SLURM command
# ==========================================

DIAMOND_COLUMNS = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore"
]

# ==========================================
# COMMAND-LINE ARGUMENTS
# ==========================================

parser = argparse.ArgumentParser(
    description=(
        "Extract HMMER-matched nucleotide contigs "
        "and run DIAMOND BLASTX"
    )
)

# Required positional arguments

parser.add_argument(
    "hmm",
    help="HMMER output file (hmm.txt)"
)

parser.add_argument(
    "fasta",
    help="Original nucleotide FASTA file (.fna)"
)

parser.add_argument(
    "output",
    help="Final DIAMOND alignment output filename"
)

# Optional alignment parameters

parser.add_argument(
    "--threads",
    type=int,
    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")),
    help="Number of DIAMOND CPU threads"
)

parser.add_argument(
    "--evalue",
    default="1e-5",
    help="DIAMOND E-value threshold"
)

parser.add_argument(
    "--outfmt",
    type=int,
    choices=[6, 10],
    default=6,
    help="Output format: 6 = TSV, 10 = CSV"
)

args = parser.parse_args()

# ==========================================
# SET UP FILE PATHS
# ==========================================

hmm_file = Path(args.hmm).resolve()
fasta_file = Path(args.fasta).resolve()
output_file = Path(args.output).resolve()
database = Path(DATABASE).resolve()

# ==========================================
# VALIDATE INPUT FILES AND PARAMETERS
# ==========================================

for file in [hmm_file, fasta_file, database]:

    if not file.is_file():
        sys.exit(
            "ERROR: File not found: {}".format(file)
        )

if shutil.which("diamond") is None:
    sys.exit(
        "ERROR: DIAMOND not found. "
        "Load the diamond module first."
    )

if args.threads < 1:
    sys.exit("ERROR: --threads must be at least 1")

if not output_file.parent.is_dir():
    sys.exit(
        "ERROR: Output directory does not exist: {}".format(
            output_file.parent
        )
    )

if output_file in [hmm_file, fasta_file, database]:
    sys.exit(
        "ERROR: Output cannot overwrite an input file "
        "or the DIAMOND database."
    )

# ==========================================
# PIPELINE INFORMATION
# ==========================================

print("=" * 50, flush=True)
print("HMMER TO DIAMOND BLASTX PIPELINE", flush=True)
print("=" * 50, flush=True)

print("HMMER input: {}".format(hmm_file), flush=True)
print("FASTA input: {}".format(fasta_file), flush=True)
print("Database: {}".format(database), flush=True)
print("DIAMOND output: {}".format(output_file), flush=True)

# ==========================================
# STEP 1: EXTRACT UNIQUE HMMER QUERY IDS
# ==========================================

print("\nSTEP 1: Reading HMMER query IDs...", flush=True)

unique_queries = set()

with open(hmm_file) as f:

    for line in f:

        line = line.strip()

        # Skip comments and blank lines
        if not line or line.startswith("#"):
            continue

        fields = line.split()

        # Query name is column 3 (1-based)
        if len(fields) >= 4:
            unique_queries.add(fields[3])

if not unique_queries:
    sys.exit(
        "ERROR: No HMMER query IDs found."
    )

print(
    "Unique HMMER query IDs: {}".format(
        len(unique_queries)
    ),
    flush=True
)

# ==========================================
# STEP 2: NORMALIZE CONTIG IDS
# ==========================================

print("\nSTEP 2: Normalizing contig IDs...", flush=True)

unique_contigs = set()

for query in unique_queries:

    parts = query.split("_")

    if len(parts) < 3:
        sys.exit(
            "ERROR: Invalid HMMER query ID: {}".format(
                query
            )
        )

    # Keep only the first three components:
    # DRR1004221_k59_615_149 -> DRR1004221_k59_615

    contig_id = "_".join(parts[:3])
    unique_contigs.add(contig_id)

print(
    "Unique parent contigs: {}".format(
        len(unique_contigs)
    ),
    flush=True
)

# ==========================================
# STEP 3: EXTRACT MATCHING CONTIG SEQUENCES
# ==========================================

print("\nSTEP 3: Extracting matching sequences...", flush=True)

# Temporary directory is automatically deleted
# upon exiting this block.

with tempfile.TemporaryDirectory(
    prefix="hmmer_diamond_"
) as temp_dir:

    temp_fasta = Path(temp_dir) / "matched_sequences.fna"

    matched_ids = set()
    matched_records = 0
    keep = False

    with open(fasta_file) as fin, \
         open(temp_fasta, "w") as fout:

        for line in fin:

            if line.startswith(">"):

                header_id = line[1:].split()[0]

                keep = header_id in unique_contigs

                if keep:
                    matched_ids.add(header_id)
                    matched_records += 1

            # Write complete FASTA records
            if keep:
                fout.write(line)

    unmatched = unique_contigs - matched_ids

    print(
        "Matched FASTA records: {}".format(
            matched_records
        ),
        flush=True
    )

    print(
        "Distinct matched contig IDs: {}".format(
            len(matched_ids)
        ),
        flush=True
    )

    print(
        "Unmatched contig IDs: {}".format(
            len(unmatched)
        ),
        flush=True
    )

    if matched_records > len(matched_ids):
        print(
            "WARNING: Duplicate FASTA IDs detected.",
            flush=True
        )

    if unmatched:
        print(
            "WARNING: Some contigs were not found "
            "in the original FASTA.",
            flush=True
        )

    if matched_records == 0:
        sys.exit(
            "ERROR: No matching contigs found. "
            "DIAMOND will not run."
        )

    # ======================================
    # STEP 4: RUN DIAMOND BLASTX
    # ======================================

    print("\nSTEP 4: Running DIAMOND BLASTX...", flush=True)

    # Same BLASTX settings as original SLURM script

    EVALUE = args.evalue
    SENSITIVITY = "--sensitive"
    OUTFMT = args.outfmt
    THREADS = args.threads

    command = [
        "diamond", "blastx",
        "--query", str(temp_fasta),
        "--db", str(database),
        "--out", str(output_file),
        "--outfmt", str(OUTFMT)
    ] + DIAMOND_COLUMNS + [
        "--threads", str(THREADS),
        "--evalue", str(EVALUE),
        SENSITIVITY
    ]

    print("Threads: {}".format(THREADS), flush=True)
    print("E-value: {}".format(EVALUE), flush=True)
    print("Sensitivity: {}".format(SENSITIVITY), flush=True)
    print("Output format: {}".format(OUTFMT), flush=True)

    print("\nDIAMOND command:", flush=True)
    print(" ".join(command), flush=True)

    try:
        subprocess.run(command, check=True)

    except subprocess.CalledProcessError as e:
        sys.exit(
            "ERROR: DIAMOND failed with exit code {}".format(
                e.returncode
            )
        )

# Temporary FASTA automatically deleted here.

# ==========================================
# STEP 5: VALIDATE DIAMOND RESULTS
# ==========================================

print("\nSTEP 5: Checking DIAMOND results...", flush=True)

alignment_count = 0
aligned_contigs = set()

separator = "\t" if args.outfmt == 6 else ","

with open(output_file) as f:

    for line in f:

        if not line.strip():
            continue

        alignment_count += 1

        aligned_contigs.add(
            line.split(separator, 1)[0]
        )

# ==========================================
# FINAL SUMMARY
# ==========================================

print("\n" + "=" * 50, flush=True)
print("PIPELINE COMPLETE", flush=True)
print("=" * 50, flush=True)

print(
    "Unique HMMER query IDs: {}".format(
        len(unique_queries)
    )
)

print(
    "Unique parent contigs: {}".format(
        len(unique_contigs)
    )
)

print(
    "Extracted FASTA records: {}".format(
        matched_records
    )
)

print(
    "Distinct matched contig IDs: {}".format(
        len(matched_ids)
    )
)

print(
    "Unmatched contig IDs: {}".format(
        len(unmatched)
    )
)

print(
    "DIAMOND alignment rows: {}".format(
        alignment_count
    )
)

print(
    "Contigs with DIAMOND hits: {}".format(
        len(aligned_contigs)
    )
)

print("\nFinal output: {}".format(output_file))
print("=" * 50, flush=True)