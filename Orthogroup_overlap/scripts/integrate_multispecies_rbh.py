#!/usr/bin/env python3

import csv
import sys
from collections import defaultdict
from pathlib import Path


WORK = Path(
    "/data/home/lihuifang/projects/Oryza_dsf/"
    "09.ortholog/SC_overlap_compare"
)

MAP_FILE = WORK / "species_prefix_map.tsv"
RESULT_DIR = WORK / "multispecies_rbh/results"
OUT_DIR = WORK / "multispecies_rbh/integrated"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Strict RBH thresholds
MIN_IDENTITY = 80.0
MIN_BOTH_COVERAGE = 70.0
MAX_EVALUE = 1e-10

# Partial-match thresholds
MIN_PARTIAL_IDENTITY = 80.0
MIN_SHORTER_COVERAGE = 80.0
MIN_ALIGNMENT_LENGTH = 50
MAX_PARTIAL_LENGTH_RATIO = 3.0


def og_from_sequence_id(sequence_id):
    """Headers are formatted as Orthogroup|Original_sequence_ID."""
    return sequence_id.split("|", 1)[0]


def fasta_orthogroups(directory):
    return sorted(path.stem for path in directory.glob("*.fa"))


def coverage(alignment_length, sequence_length):
    if sequence_length <= 0:
        return 0.0
    return min(100.0, 100.0 * alignment_length / sequence_length)


def load_best_hits(path):
    """
    Read DIAMOND tabular output and retain the best hit for each query.

    A best hit is considered unique only when exactly one subject has the
    highest bit score.
    """
    grouped = defaultdict(list)

    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")

            if len(fields) != 12:
                raise ValueError(
                    f"{path}: line {line_number} has "
                    f"{len(fields)} columns; expected 12"
                )

            record = {
                "qseqid": fields[0],
                "sseqid": fields[1],
                "pident": float(fields[2]),
                "length": int(fields[3]),
                "qlen": int(fields[4]),
                "slen": int(fields[5]),
                "qstart": int(fields[6]),
                "qend": int(fields[7]),
                "sstart": int(fields[8]),
                "send": int(fields[9]),
                "evalue": float(fields[10]),
                "bitscore": float(fields[11]),
            }

            grouped[record["qseqid"]].append(record)

    best_hits = {}

    for query, records in grouped.items():
        records.sort(
            key=lambda record: (
                -record["bitscore"],
                record["evalue"],
                -record["pident"],
                -record["length"],
                record["sseqid"],
            )
        )

        top = records[0].copy()
        top_bitscore = top["bitscore"]

        tied_subjects = {
            record["sseqid"]
            for record in records
            if abs(record["bitscore"] - top_bitscore) < 1e-6
        }

        top["equal_best_hit_count"] = len(tied_subjects)
        top["unique_best_hit"] = len(tied_subjects) == 1

        best_hits[query] = top

    return best_hits


def classify_rbh(forward, reverse):
    """
    Classify a mutual best hit using the more conservative value from
    the two search directions.
    """
    transcriptome_cov_forward = coverage(
        forward["length"], forward["qlen"]
    )
    genome_cov_forward = coverage(
        forward["length"], forward["slen"]
    )

    genome_cov_reverse = coverage(
        reverse["length"], reverse["qlen"]
    )
    transcriptome_cov_reverse = coverage(
        reverse["length"], reverse["slen"]
    )

    transcriptome_cov = min(
        transcriptome_cov_forward,
        transcriptome_cov_reverse,
    )
    genome_cov = min(
        genome_cov_forward,
        genome_cov_reverse,
    )

    pident = min(forward["pident"], reverse["pident"])
    evalue = max(forward["evalue"], reverse["evalue"])
    alignment_length = min(forward["length"], reverse["length"])

    transcriptome_length = forward["qlen"]
    genome_length = forward["slen"]

    shorter_length = min(transcriptome_length, genome_length)
    longer_length = max(transcriptome_length, genome_length)

    shorter_cov = coverage(alignment_length, shorter_length)

    if shorter_length > 0:
        length_ratio = longer_length / shorter_length
    else:
        length_ratio = float("inf")

    unique_rbh = (
        forward["unique_best_hit"]
        and reverse["unique_best_hit"]
    )

    if (
        unique_rbh
        and pident >= MIN_IDENTITY
        and transcriptome_cov >= MIN_BOTH_COVERAGE
        and genome_cov >= MIN_BOTH_COVERAGE
        and evalue <= MAX_EVALUE
    ):
        status = "strict_full_length"

    elif (
        unique_rbh
        and pident >= MIN_PARTIAL_IDENTITY
        and shorter_cov >= MIN_SHORTER_COVERAGE
        and alignment_length >= MIN_ALIGNMENT_LENGTH
        and evalue <= MAX_EVALUE
        and length_ratio <= MAX_PARTIAL_LENGTH_RATIO
    ):
        status = "partial_but_supported"

    elif (
        unique_rbh
        and pident >= MIN_PARTIAL_IDENTITY
        and shorter_cov >= MIN_SHORTER_COVERAGE
        and alignment_length >= MIN_ALIGNMENT_LENGTH
        and evalue <= MAX_EVALUE
        and length_ratio > MAX_PARTIAL_LENGTH_RATIO
    ):
        status = "partial_extreme_length"

    else:
        status = "low_confidence"

    return {
        "status": status,
        "unique_rbh": unique_rbh,
        "pident": pident,
        "alignment_length": alignment_length,
        "transcriptome_length": transcriptome_length,
        "genome_length": genome_length,
        "transcriptome_coverage": transcriptome_cov,
        "genome_coverage": genome_cov,
        "shorter_sequence_coverage": shorter_cov,
        "length_ratio": length_ratio,
        "evalue": evalue,
        "bitscore": min(
            forward["bitscore"],
            reverse["bitscore"],
        ),
        "forward_equal_best_hits":
            forward["equal_best_hit_count"],
        "reverse_equal_best_hits":
            reverse["equal_best_hit_count"],
    }


def read_species_map():
    with MAP_FILE.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)

    required = {
        "code",
        "genome_prefix",
        "transcriptome_prefix",
        "species",
    }

    if not rows:
        raise RuntimeError("species_prefix_map.tsv is empty")

    if not required.issubset(reader.fieldnames or []):
        raise RuntimeError(
            "species_prefix_map.tsv has incorrect columns: "
            f"{reader.fieldnames}"
        )

    return rows


def format_species(species_set):
    if not species_set:
        return "."
    return ",".join(sorted(species_set))


def main():
    species_rows = read_species_map()
    species_codes = [row["code"] for row in species_rows]

    all_transcriptome_ogs = fasta_orthogroups(
        WORK / "transcriptome_SC"
    )
    all_genome_ogs = fasta_orthogroups(
        WORK / "genome_SC"
    )

    if len(all_transcriptome_ogs) != 846:
        raise RuntimeError(
            f"Expected 846 transcriptome orthogroups, "
            f"found {len(all_transcriptome_ogs)}"
        )

    if len(all_genome_ogs) != 3973:
        raise RuntimeError(
            f"Expected 3973 genome orthogroups, "
            f"found {len(all_genome_ogs)}"
        )

    per_species_records = []
    per_species_summary = []

    # transcriptome_og -> species -> result record
    matrix_records = defaultdict(dict)

    # (transcriptome_og, genome_og) -> status -> species set
    pair_support = defaultdict(lambda: defaultdict(set))

    for species_row in species_rows:
        code = species_row["code"]
        species = species_row["species"]

        forward_file = (
            RESULT_DIR
            / f"{code}.transcriptome_vs_genome.tsv"
        )
        reverse_file = (
            RESULT_DIR
            / f"{code}.genome_vs_transcriptome.tsv"
        )

        for path in (forward_file, reverse_file):
            if not path.is_file():
                raise FileNotFoundError(f"Missing file: {path}")

        forward_best = load_best_hits(forward_file)
        reverse_best = load_best_hits(reverse_file)

        counts = defaultdict(int)

        for transcriptome_id, forward in forward_best.items():
            genome_id = forward["sseqid"]
            reverse = reverse_best.get(genome_id)

            if reverse is None:
                continue

            # Reciprocal best hit requirement
            if reverse["sseqid"] != transcriptome_id:
                continue

            transcriptome_og = og_from_sequence_id(
                transcriptome_id
            )
            genome_og = og_from_sequence_id(genome_id)

            classification = classify_rbh(forward, reverse)
            status = classification["status"]

            record = {
                "species_code": code,
                "species": species,
                "transcriptome_og": transcriptome_og,
                "genome_og": genome_og,
                "transcriptome_id": transcriptome_id,
                "genome_id": genome_id,
                **classification,
            }

            per_species_records.append(record)
            matrix_records[transcriptome_og][code] = record
            pair_support[(transcriptome_og, genome_og)][
                status
            ].add(code)

            counts["all_rbh"] += 1
            counts[status] += 1

        per_species_summary.append(
            {
                "species_code": code,
                "species": species,
                "forward_queries_with_hits": len(forward_best),
                "reverse_queries_with_hits": len(reverse_best),
                "all_rbh": counts["all_rbh"],
                "strict_full_length":
                    counts["strict_full_length"],
                "partial_but_supported":
                    counts["partial_but_supported"],
                "partial_extreme_length":
                    counts["partial_extreme_length"],
                "low_confidence":
                    counts["low_confidence"],
            }
        )

        print(
            f"{code}: RBH={counts['all_rbh']}, "
            f"strict={counts['strict_full_length']}, "
            f"partial={counts['partial_but_supported']}, "
            f"extreme={counts['partial_extreme_length']}, "
            f"low={counts['low_confidence']}"
        )

    # Write all species-level RBHs
    species_rbh_columns = [
        "species_code",
        "species",
        "transcriptome_og",
        "genome_og",
        "transcriptome_id",
        "genome_id",
        "status",
        "unique_rbh",
        "pident",
        "alignment_length",
        "transcriptome_length",
        "genome_length",
        "transcriptome_coverage",
        "genome_coverage",
        "shorter_sequence_coverage",
        "length_ratio",
        "evalue",
        "bitscore",
        "forward_equal_best_hits",
        "reverse_equal_best_hits",
    ]

    per_species_file = OUT_DIR / "all_species_rbh.tsv"

    with per_species_file.open("w") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=species_rbh_columns,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()

        for record in sorted(
            per_species_records,
            key=lambda x: (
                x["species_code"],
                x["transcriptome_og"],
                x["genome_og"],
            ),
        ):
            writer.writerow(record)

    # Write per-species summary
    summary_columns = [
        "species_code",
        "species",
        "forward_queries_with_hits",
        "reverse_queries_with_hits",
        "all_rbh",
        "strict_full_length",
        "partial_but_supported",
        "partial_extreme_length",
        "low_confidence",
    ]

    species_summary_file = (
        OUT_DIR / "per_species_rbh_summary.tsv"
    )

    with species_summary_file.open("w") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=summary_columns,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(per_species_summary)

    # Write orthogroup-pair support
    pair_file = OUT_DIR / "orthogroup_pair_support.tsv"

    with pair_file.open("w") as out:
        header = [
            "transcriptome_og",
            "genome_og",
            "strict_species_count",
            "strict_species",
            "partial_species_count",
            "partial_species",
            "extreme_length_species_count",
            "extreme_length_species",
            "low_confidence_species_count",
            "low_confidence_species",
        ]
        out.write("\t".join(header) + "\n")

        for pair in sorted(pair_support):
            transcriptome_og, genome_og = pair
            status_sets = pair_support[pair]

            strict_set = status_sets["strict_full_length"]
            partial_set = status_sets["partial_but_supported"]
            extreme_set = status_sets["partial_extreme_length"]
            low_set = status_sets["low_confidence"]

            values = [
                transcriptome_og,
                genome_og,
                str(len(strict_set)),
                format_species(strict_set),
                str(len(partial_set)),
                format_species(partial_set),
                str(len(extreme_set)),
                format_species(extreme_set),
                str(len(low_set)),
                format_species(low_set),
            ]
            out.write("\t".join(values) + "\n")

    # Build consensus for every transcriptome orthogroup
    consensus_rows = []

    for transcriptome_og in all_transcriptome_ogs:
        strict_candidates = defaultdict(set)
        partial_candidates = defaultdict(set)
        all_rbh_species = set()

        for code, record in matrix_records.get(
            transcriptome_og, {}
        ).items():
            all_rbh_species.add(code)

            if record["status"] == "strict_full_length":
                strict_candidates[record["genome_og"]].add(code)

            elif record["status"] == "partial_but_supported":
                partial_candidates[record["genome_og"]].add(code)

        sorted_strict = sorted(
            strict_candidates.items(),
            key=lambda item: (
                -len(item[1]),
                item[0],
            ),
        )

        if not sorted_strict:
            consensus_genome_og = "."
            top_strict_count = 0
            strict_mapping_count = 0
            consensus_status = "no_strict_support"

        else:
            consensus_genome_og = sorted_strict[0][0]
            top_strict_count = len(sorted_strict[0][1])
            strict_mapping_count = len(sorted_strict)

            if strict_mapping_count == 1:
                if top_strict_count >= 2:
                    consensus_status = (
                        "consistent_multispecies"
                    )
                else:
                    consensus_status = (
                        "consistent_single_species"
                    )
            else:
                second_count = len(sorted_strict[1][1])

                if top_strict_count > second_count:
                    consensus_status = (
                        "conflicting_but_dominant"
                    )
                else:
                    consensus_status = "conflicting_tie"

        strict_mapping_details = []

        for genome_og, species_set in sorted_strict:
            strict_mapping_details.append(
                f"{genome_og}:"
                f"{len(species_set)}:"
                f"{format_species(species_set)}"
            )

        consensus_partial_species = partial_candidates.get(
            consensus_genome_og, set()
        )

        consensus_rows.append(
            {
                "transcriptome_og": transcriptome_og,
                "consensus_genome_og": consensus_genome_og,
                "consensus_status": consensus_status,
                "strict_species_count": top_strict_count,
                "strict_mapping_count": strict_mapping_count,
                "strict_mapping_details":
                    ";".join(strict_mapping_details)
                    if strict_mapping_details else ".",
                "partial_species_count":
                    len(consensus_partial_species),
                "partial_species":
                    format_species(consensus_partial_species),
                "all_rbh_species_count":
                    len(all_rbh_species),
                "all_rbh_species":
                    format_species(all_rbh_species),
            }
        )

    # Determine whether consensus mappings are one-to-one
    provisional_by_genome = defaultdict(list)

    for row in consensus_rows:
        if (
            row["consensus_status"]
            == "consistent_multispecies"
        ):
            provisional_by_genome[
                row["consensus_genome_og"]
            ].append(row["transcriptome_og"])

    for row in consensus_rows:
        genome_og = row["consensus_genome_og"]

        if (
            row["consensus_status"]
            == "consistent_multispecies"
        ):
            mapped_transcriptome_ogs = (
                provisional_by_genome[genome_og]
            )

            row["one_to_one_mapping"] = (
                "yes"
                if len(mapped_transcriptome_ogs) == 1
                else "no"
            )

            row["other_transcriptome_ogs_for_same_genome_og"] = (
                "."
                if len(mapped_transcriptome_ogs) == 1
                else ",".join(
                    sorted(
                        og
                        for og in mapped_transcriptome_ogs
                        if og != row["transcriptome_og"]
                    )
                )
            )
        else:
            row["one_to_one_mapping"] = "."
            row[
                "other_transcriptome_ogs_for_same_genome_og"
            ] = "."

    consensus_columns = [
        "transcriptome_og",
        "consensus_genome_og",
        "consensus_status",
        "strict_species_count",
        "strict_mapping_count",
        "strict_mapping_details",
        "partial_species_count",
        "partial_species",
        "all_rbh_species_count",
        "all_rbh_species",
        "one_to_one_mapping",
        "other_transcriptome_ogs_for_same_genome_og",
    ]

    consensus_file = (
        OUT_DIR / "transcriptome_og_consensus.tsv"
    )

    with consensus_file.open("w") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=consensus_columns,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(consensus_rows)

    # Write species-by-orthogroup matrix
    matrix_file = (
        OUT_DIR / "transcriptome_og_species_matrix.tsv"
    )

    with matrix_file.open("w") as out:
        out.write(
            "\t".join(
                ["transcriptome_og"] + species_codes
            )
            + "\n"
        )

        for transcriptome_og in all_transcriptome_ogs:
            values = [transcriptome_og]

            for code in species_codes:
                record = matrix_records.get(
                    transcriptome_og, {}
                ).get(code)

                if record is None:
                    values.append(".")
                else:
                    values.append(
                        f"{record['genome_og']}:"
                        f"{record['status']}"
                    )

            out.write("\t".join(values) + "\n")

    # Final summary
    total = len(consensus_rows)

    n_any_strict = sum(
        row["strict_species_count"] >= 1
        for row in consensus_rows
    )

    n_consistent_one = sum(
        row["consensus_status"]
        in {
            "consistent_single_species",
            "consistent_multispecies",
        }
        for row in consensus_rows
    )

    n_consistent_two = sum(
        row["consensus_status"]
        == "consistent_multispecies"
        and row["strict_species_count"] >= 2
        for row in consensus_rows
    )

    n_consistent_three = sum(
        row["consensus_status"]
        == "consistent_multispecies"
        and row["strict_species_count"] >= 3
        for row in consensus_rows
    )

    n_consistent_five = sum(
        row["consensus_status"]
        == "consistent_multispecies"
        and row["strict_species_count"] >= 5
        for row in consensus_rows
    )

    n_one_to_one_two = sum(
        row["consensus_status"]
        == "consistent_multispecies"
        and row["strict_species_count"] >= 2
        and row["one_to_one_mapping"] == "yes"
        for row in consensus_rows
    )

    n_one_to_one_three = sum(
        row["consensus_status"]
        == "consistent_multispecies"
        and row["strict_species_count"] >= 3
        and row["one_to_one_mapping"] == "yes"
        for row in consensus_rows
    )

    n_conflicting = sum(
        row["consensus_status"].startswith("conflicting")
        for row in consensus_rows
    )

    n_no_strict = sum(
        row["consensus_status"] == "no_strict_support"
        for row in consensus_rows
    )

    final_unique_genome_ogs = {
        row["consensus_genome_og"]
        for row in consensus_rows
        if (
            row["consensus_status"]
            == "consistent_multispecies"
            and row["strict_species_count"] >= 2
            and row["one_to_one_mapping"] == "yes"
        )
    }

    final_summary_file = (
        OUT_DIR / "multispecies_overlap_summary.txt"
    )

    with final_summary_file.open("w") as out:
        out.write(
            "Strict thresholds\n"
            f"Minimum amino-acid identity\t{MIN_IDENTITY}\n"
            f"Minimum transcriptome coverage\t"
            f"{MIN_BOTH_COVERAGE}\n"
            f"Minimum genome coverage\t"
            f"{MIN_BOTH_COVERAGE}\n"
            f"Maximum E-value\t{MAX_EVALUE}\n"
            "Both search directions must have a unique "
            "best hit\tYes\n\n"
        )

        out.write(
            f"Transcriptome orthogroups\t{total}\n"
            f"Genome orthogroups\t{len(all_genome_ogs)}\n"
            f"Transcriptome OGs with any strict RBH\t"
            f"{n_any_strict}\n"
            f"Consistent strict mapping supported by "
            f"at least 1 species\t{n_consistent_one}\n"
            f"Consistent strict mapping supported by "
            f"at least 2 species\t{n_consistent_two}\n"
            f"Consistent strict mapping supported by "
            f"at least 3 species\t{n_consistent_three}\n"
            f"Consistent strict mapping supported by "
            f"at least 5 species\t{n_consistent_five}\n"
            f"One-to-one consistent mapping supported by "
            f"at least 2 species\t{n_one_to_one_two}\n"
            f"One-to-one consistent mapping supported by "
            f"at least 3 species\t{n_one_to_one_three}\n"
            f"Transcriptome OGs with conflicting strict "
            f"mappings\t{n_conflicting}\n"
            f"Transcriptome OGs without strict support\t"
            f"{n_no_strict}\n"
            f"Unique genome OGs represented in conservative "
            f"one-to-one mappings\t"
            f"{len(final_unique_genome_ogs)}\n"
            f"Conservative overlap among transcriptome OGs "
            f"(%, >=2 species, one-to-one)\t"
            f"{100.0 * n_one_to_one_two / total:.2f}\n"
            f"Conservative overlap among genome OGs "
            f"(%, >=2 species, one-to-one)\t"
            f"{100.0 * len(final_unique_genome_ogs) / len(all_genome_ogs):.2f}\n"
        )

    print("\nIntegration completed.")
    print(f"Per-species RBHs: {per_species_file}")
    print(f"Per-species summary: {species_summary_file}")
    print(f"Pair support: {pair_file}")
    print(f"Consensus table: {consensus_file}")
    print(f"Species matrix: {matrix_file}")
    print(f"Final summary: {final_summary_file}")
    print("\n" + final_summary_file.read_text())


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
