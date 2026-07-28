#!/usr/bin/env python3

import csv
import sys
from pathlib import Path


WORK = Path(
    "/data/home/lihuifang/projects/Oryza_dsf/"
    "09.ortholog/SC_overlap_compare"
)

GENOME_DIR = WORK / "genome_SC"
TRANSCRIPTOME_DIR = WORK / "transcriptome_SC"
MAP_FILE = WORK / "species_prefix_map.tsv"
OUT_DIR = WORK / "multispecies_rbh/input"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def read_fasta(path):
    header = None
    sequence = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence)

                header = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line)

        if header is not None:
            yield header, "".join(sequence)


def extract_species(input_dir, prefix, output_fasta, expected_count):
    fasta_files = sorted(input_dir.glob("*.fa"))

    extracted = 0
    problems = []

    with output_fasta.open("w") as output:
        for fasta_file in fasta_files:
            orthogroup = fasta_file.stem

            matches = [
                (header, sequence)
                for header, sequence in read_fasta(fasta_file)
                if header.startswith(prefix)
            ]

            if len(matches) != 1:
                problems.append(
                    f"{fasta_file.name}\t{prefix}\t"
                    f"match_count={len(matches)}"
                )
                continue

            original_id, sequence = matches[0]

            # Remove stop symbols from predicted protein sequences.
            sequence = sequence.replace("*", "")

            if not sequence:
                problems.append(
                    f"{fasta_file.name}\t{prefix}\tempty_sequence"
                )
                continue

            new_id = f"{orthogroup}|{original_id}"

            output.write(f">{new_id}\n")
            for start in range(0, len(sequence), 60):
                output.write(sequence[start:start + 60] + "\n")

            extracted += 1

    if extracted != expected_count or problems:
        problem_file = output_fasta.with_suffix(
            output_fasta.suffix + ".problems.txt"
        )

        with problem_file.open("w") as output:
            for problem in problems:
                output.write(problem + "\n")

        raise RuntimeError(
            f"{output_fasta.name}: extracted {extracted}; "
            f"expected {expected_count}; problems={len(problems)}"
        )

    return extracted


def main():
    summary_rows = []

    with MAP_FILE.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            code = row["code"]
            genome_prefix = row["genome_prefix"]
            transcriptome_prefix = row["transcriptome_prefix"]
            species = row["species"]

            genome_output = OUT_DIR / f"{code}.genome.fa"
            transcriptome_output = OUT_DIR / f"{code}.transcriptome.fa"

            print(f"Processing {code}: {species}")

            genome_count = extract_species(
                GENOME_DIR,
                genome_prefix,
                genome_output,
                expected_count=3973,
            )

            transcriptome_count = extract_species(
                TRANSCRIPTOME_DIR,
                transcriptome_prefix,
                transcriptome_output,
                expected_count=846,
            )

            summary_rows.append(
                (
                    code,
                    species,
                    genome_prefix,
                    transcriptome_prefix,
                    genome_count,
                    transcriptome_count,
                )
            )

    summary_file = WORK / "multispecies_rbh/extraction_summary.tsv"

    with summary_file.open("w") as output:
        output.write(
            "code\tspecies\tgenome_prefix\ttranscriptome_prefix\t"
            "genome_proteins\ttranscriptome_proteins\n"
        )

        for row in summary_rows:
            output.write("\t".join(map(str, row)) + "\n")

    print("\nAll species extracted successfully.")
    print(summary_file)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
