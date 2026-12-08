#!/usr/bin/env python3
import sys

def get_contig_id(header):
    # Use the first whitespace-delimited field as the contig ID
    return header[1:].split()[0]


def fasta_difference(fasta1, fasta2, output):
    # Collect contig IDs from the second FASTA
    exclude_ids = set()

    with open(fasta2, "r") as f:
        for line in f:
            if line.startswith(">"):
                exclude_ids.add(get_contig_id(line))

    # Write contigs from the first FASTA that are not in the second
    keep = False
    total = 0
    retained = 0

    with open(fasta1, "r") as fin, open(output, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                total += 1
                contig_id = get_contig_id(line)
                keep = contig_id not in exclude_ids

                if keep:
                    retained += 1

            if keep:
                fout.write(line)

    print("Total contigs in first FASTA:", total)
    print("Contigs retained:", retained)
    print("Contigs excluded:", total - retained)
    print("Output:", output)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(
            "Usage: python fasta_difference.py "
            "<fasta1> <fasta2> <output.fasta>"
        )

    fasta_difference(sys.argv[1], sys.argv[2], sys.argv[3])