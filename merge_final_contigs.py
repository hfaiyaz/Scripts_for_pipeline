
#!/usr/bin/env python3
"""Combine accession/final.contigs.fa files, prefixing each FASTA ID with its accession.

Empty FASTA files and files containing no FASTA headers are skipped.
Compatible with Python 3.7.
"""

import argparse
import os
import tempfile
from pathlib import Path
from typing import Tuple


def merge_final_contigs(input_dir: Path, output_file: Path) -> Tuple[int, int, int]:
    input_dir = input_dir.expanduser().resolve()
    output_file = output_file.expanduser().resolve()

    if not input_dir.is_dir():
        raise ValueError(f"Input directory does not exist: {input_dir}")

    contig_files = sorted(
        (subdir / "final.contigs.fa" for subdir in input_dir.iterdir()
         if subdir.is_dir() and (subdir / "final.contigs.fa").is_file()),
        key=lambda p: p.parent.name,
    )

    if not contig_files:
        raise ValueError(
            f"No accession subdirectories with final.contigs.fa found in {input_dir}"
        )

    output_file.parent.mkdir(parents=True, exist_ok=True)

    temporary_file = None
    total_contigs = 0
    merged_samples = 0
    skipped_samples = 0
    skipped_accessions = []

    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            dir=str(output_file.parent),
            prefix=f".{output_file.name}.",
            suffix=".tmp",
            delete=False,
        ) as merged:

            temporary_file = Path(merged.name)

            for fasta in contig_files:
                accession = fasta.parent.name
                count = 0
                ends_with_newline = True

                # Skip completely empty FASTA files.
                if fasta.stat().st_size == 0:
                    print(
                        f"WARNING: Skipping empty FASTA: {accession}",
                        flush=True
                    )
                    skipped_samples += 1
                    skipped_accessions.append(accession)
                    continue

                with fasta.open("r", encoding="utf-8", newline="") as source:
                    for line in source:

                        if line.startswith(">"):
                            # Prefix accession to contig header.
                            merged.write(f">{accession}_{line[1:]}")
                            count += 1

                        else:
                            if count == 0:
                                if line.strip():
                                    raise ValueError(
                                        f"Sequence data before first FASTA header: {fasta}"
                                    )
                                # Ignore blank lines before first header.
                                continue

                            merged.write(line)

                        ends_with_newline = line.endswith("\n")

                # Skip files containing no FASTA headers.
                if count == 0:
                    print(
                        f"WARNING: Skipping FASTA without headers: {accession}",
                        flush=True
                    )
                    skipped_samples += 1
                    skipped_accessions.append(accession)
                    continue

                if not ends_with_newline:
                    merged.write("\n")

                total_contigs += count
                merged_samples += 1

                print(
                    f"{accession}: {count} contigs",
                    flush=True
                )

        # Do not replace existing output if no valid FASTA files exist.
        if merged_samples == 0:
            raise ValueError(
                "No valid FASTA files were found. "
                "All files were empty or contained no FASTA headers."
            )

        # Atomically replace the output only after successful completion.
        os.replace(str(temporary_file), str(output_file))
        temporary_file = None

    except Exception:
        # Python 3.7-compatible temporary file cleanup.
        if temporary_file is not None:
            try:
                temporary_file.unlink()
            except FileNotFoundError:
                pass
        raise

    print("\n========== MERGE SUMMARY ==========")
    print(f"Total FASTA files found: {len(contig_files)}")
    print(f"Accessions merged: {merged_samples}")
    print(f"Accessions skipped: {skipped_samples}")
    print(f"Total contigs merged: {total_contigs}")

    if skipped_accessions:
        print("\nSkipped accessions:")
        for accession in skipped_accessions:
            print(f"  {accession}")

    print("===================================")

    return merged_samples, skipped_samples, total_contigs


def main():
    parser = argparse.ArgumentParser(
        description="Merge MEGAHIT contigs with accession prefixes, skipping empty FASTA files"
    )

    parser.add_argument(
        "input_dir",
        type=Path,
        help="Main directory containing accession subdirectories"
    )

    parser.add_argument(
        "output_name",
        help="Name of combined FASTA file"
    )

    args = parser.parse_args()

    if (
        not args.output_name
        or args.output_name in (".", "..")
        or Path(args.output_name).name != args.output_name
    ):
        parser.error("output_name must be a filename, not a path")

    output_file = args.input_dir.expanduser().resolve() / args.output_name

    try:
        samples, skipped, contigs = merge_final_contigs(
            args.input_dir,
            output_file
        )

    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR: {error}\n")

    print(f"\nCombined {contigs} contigs from {samples} accessions")
    print(f"Skipped {skipped} accessions")
    print(f"Output file: {output_file}")


if __name__ == "__main__":
    main()