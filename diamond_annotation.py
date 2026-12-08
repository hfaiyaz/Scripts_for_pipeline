#!/usr/bin/env python3

import csv
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

# ==========================================
# USER-DEFINED VARIABLES
# ==========================================

INPUT = "/scratch/alpine/fhasan1@xsede.org/C_neoformans_diamond_results.tsv"
OUTPUT = "/scratch/alpine/fhasan1@xsede.org/C_neoformans_diamond_annotated_results.tsv"

CHECKPOINT = "/scratch/alpine/fhasan1@xsede.org/C_neoformans_ncbi_checkpoint.tsv"
MISSING = "/scratch/alpine/fhasan1@xsede.org/C_neoformans_unmatched_proteins.txt"
FAILED_BATCHES = "/scratch/alpine/fhasan1@xsede.org/C_neoformans_ncbi_failed_batches.txt"

EMAIL = "faiyaz.hasan@cuanschutz.edu"

BATCH_SIZE = 10
MAX_RETRIES = 5
REQUEST_DELAY = 0.5
TIMEOUT = 120

# ==========================================
# DIAMOND COLUMN HEADERS
# ==========================================

HEADERS = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore"
]

# ==========================================
# LOAD PREVIOUS CHECKPOINT
# ==========================================

annotations = {}

if os.path.exists(CHECKPOINT):

    print("Previous checkpoint found.", flush=True)

    with open(CHECKPOINT, newline="") as f:
        reader = csv.reader(f, delimiter="\t")

        for row in reader:
            if len(row) == 3:
                annotations[row[0]] = (
                    row[1],
                    row[2]
                )

    print(
        "Loaded {} saved annotations.".format(
            len(annotations)
        ),
        flush=True
    )

else:
    print("No checkpoint found. Starting fresh.", flush=True)

# ==========================================
# READ DIAMOND RESULTS
# ==========================================

print("\nReading DIAMOND results...", flush=True)

with open(INPUT, newline="") as f:

    reader = csv.reader(f, delimiter="\t")
    rows = [row for row in reader if row]

    for row in rows:

        if len(row) != len(HEADERS):
            raise ValueError(
                "Expected 12 columns, found {}: {}".format(
                    len(row), row
                )
            )

accessions = sorted(set(row[1] for row in rows))

print(
    "Total DIAMOND alignments: {}".format(len(rows)),
    flush=True
)

print(
    "Unique protein accessions: {}".format(len(accessions)),
    flush=True
)

# ==========================================
# IDENTIFY REMAINING ACCESSIONS
# ==========================================

remaining = [
    accession
    for accession in accessions
    if accession not in annotations
]

print(
    "Previously annotated proteins: {}".format(
        len(accessions) - len(remaining)
    ),
    flush=True
)

print(
    "Proteins remaining: {}".format(len(remaining)),
    flush=True
)

# ==========================================
# FUNCTION TO SAVE CHECKPOINT
# ==========================================

def save_checkpoint():

    temp_file = CHECKPOINT + ".tmp"

    with open(temp_file, "w", newline="") as f:

        writer = csv.writer(f, delimiter="\t")

        for accession in sorted(annotations):

            name, organism = annotations[accession]

            writer.writerow([
                accession,
                name,
                organism
            ])

    os.replace(temp_file, CHECKPOINT)

# ==========================================
# FUNCTION TO SAVE FAILED BATCH
# ==========================================

def save_failed_batch(batch, batch_number, reason):

    # Append so earlier failed batches are preserved.
    with open(FAILED_BATCHES, "a") as f:

        f.write(
            "# Batch {} failed: {}\n".format(
                batch_number,
                str(reason).replace("\n", " ")
            )
        )

        for accession in batch:
            f.write(accession + "\n")

# ==========================================
# NCBI API SETTINGS
# ==========================================

url = (
    "https://eutils.ncbi.nlm.nih.gov/"
    "entrez/eutils/efetch.fcgi"
)

total_batches = (
    len(remaining) + BATCH_SIZE - 1
) // BATCH_SIZE

failed_batch_count = 0
failed_accessions = set()

# ==========================================
# QUERY NCBI IN BATCHES
# ==========================================

for i in range(0, len(remaining), BATCH_SIZE):

    batch = remaining[i:i + BATCH_SIZE]
    batch_number = (i // BATCH_SIZE) + 1

    print(
        "\nProcessing batch {}/{}".format(
            batch_number, total_batches
        ),
        flush=True
    )

    params = urllib.parse.urlencode({
        "db": "protein",
        "id": ",".join(batch),
        "rettype": "gp",
        "retmode": "xml",
        "email": EMAIL,
        "tool": "diamond_protein_annotator"
    }).encode("utf-8")

    success = False
    last_error = None

    # ======================================
    # RETRY FAILED REQUESTS
    # ======================================

    for attempt in range(MAX_RETRIES):

        try:

            request = urllib.request.Request(
                url,
                data=params,
                headers={
                    "User-Agent": "DiamondProteinAnnotator/1.0"
                }
            )

            with urllib.request.urlopen(
                request,
                timeout=TIMEOUT
            ) as response:

                data = response.read()

            root = ET.fromstring(data)

            success = True
            break

        except Exception as e:

            last_error = e

            print(
                "Attempt {}/{} failed: {}".format(
                    attempt + 1,
                    MAX_RETRIES,
                    e
                ),
                flush=True
            )

            if attempt < MAX_RETRIES - 1:

                wait_time = 2 ** attempt + 1

                print(
                    "Retrying in {} seconds...".format(
                        wait_time
                    ),
                    flush=True
                )

                time.sleep(wait_time)

    # ======================================
    # IF BATCH FAILED: SAVE AND CONTINUE
    # ======================================

    if not success:

        failed_batch_count += 1
        failed_accessions.update(batch)

        save_failed_batch(
            batch,
            batch_number,
            last_error
        )

        print(
            "WARNING: Batch {} failed after {} attempts.".format(
                batch_number,
                MAX_RETRIES
            ),
            flush=True
        )

        print(
            "Saved failed batch to: {}".format(
                FAILED_BATCHES
            ),
            flush=True
        )

        print(
            "Skipping batch {} and continuing...".format(
                batch_number
            ),
            flush=True
        )

        time.sleep(REQUEST_DELAY)

        continue

    # ======================================
    # EXTRACT NCBI ANNOTATIONS
    # ======================================

    found_in_batch = set()

    for record in root.findall(".//GBSeq"):

        accession = record.findtext(
            "GBSeq_accession-version",
            default=""
        )

        name = record.findtext(
            "GBSeq_definition",
            default=""
        )

        organism = record.findtext(
            "GBSeq_organism",
            default=""
        )

        if accession and accession in batch:

            annotations[accession] = (
                name,
                organism
            )

            found_in_batch.add(accession)

    # ======================================
    # SAVE SUCCESSFUL ANNOTATIONS
    # ======================================

    save_checkpoint()

    not_found = set(batch) - found_in_batch

    print(
        "Proteins retrieved in batch: {}".format(
            len(found_in_batch)
        ),
        flush=True
    )

    if not_found:

        print(
            "Accessions not returned by NCBI: {}".format(
                len(not_found)
            ),
            flush=True
        )

    print(
        "Total annotations saved: {}".format(
            len(annotations)
        ),
        flush=True
    )

    time.sleep(REQUEST_DELAY)

# ==========================================
# WRITE ANNOTATED TSV
# ==========================================

print("\nWriting annotated TSV...", flush=True)

with open(OUTPUT, "w", newline="") as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow(
        HEADERS + [
            "protein_name",
            "organism",
            "ncbi_url"
        ]
    )

    for row in rows:

        accession = row[1]

        name, organism = annotations.get(
            accession,
            ("NOT_FOUND", "NOT_FOUND")
        )

        ncbi_url = (
            "https://www.ncbi.nlm.nih.gov/protein/"
            + accession
        )

        writer.writerow(
            row + [
                name,
                organism,
                ncbi_url
            ]
        )

# ==========================================
# SAVE UNMATCHED ACCESSIONS
# ==========================================

unmatched = [
    accession
    for accession in accessions
    if accession not in annotations
]

with open(MISSING, "w") as f:

    for accession in unmatched:
        f.write(accession + "\n")

# ==========================================
# FINAL SUMMARY
# ==========================================

print("\n====================================")
print("NCBI ANNOTATION FINISHED")
print("====================================")

print("Total DIAMOND alignments: {}".format(
    len(rows)
))

print("Unique protein accessions: {}".format(
    len(accessions)
))

print("Proteins successfully annotated: {}".format(
    len(accessions) - len(unmatched)
))

print("Failed batches this run: {}".format(
    failed_batch_count
))

print("Accessions in failed batches: {}".format(
    len(failed_accessions)
))

print("Unmatched proteins: {}".format(
    len(unmatched)
))

print("\nAnnotated output: {}".format(OUTPUT))
print("Checkpoint: {}".format(CHECKPOINT))
print("Failed batches: {}".format(FAILED_BATCHES))
print("Unmatched IDs: {}".format(MISSING))

if unmatched:
    print(
        "\nWARNING: Some protein annotations are unresolved."
    )
    print(
        "Rerun this script to retry unresolved accessions."
    )
else:
    print("\nAll protein accessions annotated!")

print("====================================")