
#!/usr/bin/env python3

import argparse
import subprocess
import tempfile
import shutil
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Filter FASTA against 3 Bloom filters and keep noMatch reads."
    )

    parser.add_argument("fasta", help="Input FASTA file")
    parser.add_argument("filter1", help="First Bloom filter")
    parser.add_argument("filter2", help="Second Bloom filter")
    parser.add_argument("filter3", help="Third Bloom filter")

    parser.add_argument(
        "-o", "--output",
        default="noMatch.fasta",
        help="Output FASTA file (default: noMatch.fasta)"
    )

    parser.add_argument(
        "-t", "--threads",
        type=int,
        default=1,
        help="Number of threads (default: 1)"
    )

    args = parser.parse_args()

    fasta = Path(args.fasta).resolve()
    filters = [
        Path(args.filter1).resolve(),
        Path(args.filter2).resolve(),
        Path(args.filter3).resolve()
    ]
    output = Path(args.output).resolve()

    # Verify input files
    for file in [fasta] + filters:
        if not file.is_file():
            parser.error(f"File not found: {file}")

    if args.threads < 1:
        parser.error("Threads must be at least 1")

    if output in [fasta] + filters:
        parser.error("Output cannot overwrite an input file")

    # Create temporary directory
    with tempfile.TemporaryDirectory() as tmpdir:
        prefix = Path(tmpdir) / "result"

        # Run BioBloomCategorizer
        command = [
            "biobloomcategorizer",
            "--fa",
            "-p", str(prefix),
            "-f", " ".join(str(f) for f in filters),
            "-t", str(args.threads),
            str(fasta)
        ]

        print("Running BioBloomCategorizer...")

        subprocess.run(command, check=True)

        # Find noMatch FASTA output
        matches = [
            f for f in Path(tmpdir).iterdir()
            if f.is_file()
            and "nomatch" in f.name.lower()
            and f.suffix.lower() in (".fa", ".fasta")
        ]

        if len(matches) != 1:
            raise RuntimeError(
                "Expected one noMatch FASTA output, "
                f"found {len(matches)}"
            )

        # Copy only noMatch file
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(matches[0], output)

    print(f"Done! Output saved to: {output}")


if __name__ == "__main__":
    main()
