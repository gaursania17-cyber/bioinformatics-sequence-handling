
#!/usr/bin/env python3

"""
DNA Sequence Analysis
Reads FASTA files and reports sequence length,
GC content, and nucleotide composition.
"""

import sys
from collections import Counter


def read_fasta(filename):
    sequences = []
    header = None
    sequence_parts = []

    with open(filename, "r") as file:
        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    sequences.append(
                        (header, "".join(sequence_parts).upper())
                    )

                header = line[1:]
                sequence_parts = []
            else:
                if header is None:
                    raise ValueError(
                        "Invalid FASTA: sequence before header."
                    )
                sequence_parts.append("".join(line.split()))

    if header is not None:
        sequences.append(
            (header, "".join(sequence_parts).upper())
        )

    if not sequences:
        raise ValueError("No sequences found in FASTA file.")

    return sequences


def analyze_sequence(sequence):
    counts = Counter(sequence)
    length = len(sequence)

    gc_count = counts["G"] + counts["C"]
    gc_content = (gc_count / length * 100) if length else 0

    bases = "ATGC"
    composition = {
        base: counts[base] for base in bases
    }

    other = length - sum(composition.values())

    return length, gc_content, composition, other


def main():
    if len(sys.argv) != 2:
        print("Usage: python sequence_analysis.py input.fasta")
        return

    filename = sys.argv[1]

    try:
        sequences = read_fasta(filename)

        print("DNA SEQUENCE ANALYSIS")
        print("=" * 50)

        for header, sequence in sequences:
            length, gc, composition, other = (
                analyze_sequence(sequence)
            )

            print("\nSequence:", header)
            print("Length:", length)
            print("GC Content: {:.2f}%".format(gc))
            print("Nucleotide Composition:")

            for base, count in composition.items():
                percentage = (
                    count / length * 100 if length else 0
                )
                print(
                    "{}: {} ({:.2f}%)".format(
                        base, count, percentage
                    )
                )

            print("Other characters:", other)

    except (OSError, ValueError) as error:
        print("Error:", error)


if __name__ == "__main__":
    main()
