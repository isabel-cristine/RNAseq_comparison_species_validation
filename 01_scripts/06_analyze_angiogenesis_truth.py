#!/usr/bin/env python3

"""
Evaluate species discrimination for angiogenesis-related genes
using the TRUE simulated origin of each read.

This analysis does not use BAM alignments to decide which gene
a read belongs to. Gene membership is obtained directly from
read_truth.tsv.gz.

Inputs
------
04_reads/read_truth.tsv.gz
07_results/read_classification.tsv

Output
------
07_results/angiogenesis_truth_summary_bilateral.tsv

Previous results are not modified.
"""

import csv
import gzip
from collections import defaultdict


# ============================================================
# FILES
# ============================================================

TRUTH_FILE = "04_reads/read_truth.tsv.gz"

CLASSIFICATION_FILE = (
    "07_results/read_classification.tsv"
)

OUTPUT_FILE = (
    "07_results/"
    "angiogenesis_truth_summary_bilateral.tsv"
)


# ============================================================
# ANGIOGENESIS GENES
# ============================================================

ANGIOGENESIS_GENES = {
    "VEGFA",
    "FLT1",
    "KDR",
    "FLT4",
    "ANGPT1",
    "ANGPT2",
    "TEK",
    "DLL4",
    "NOTCH1",
    "NOTCH4",
    "HIF1A",
    "EPAS1",
    "PGF",
    "NRP1",
    "NRP2",
    "FGF2",
    "FGFR1",
    "FGFR2",
    "PDGFB",
    "PDGFRB",
    "TGFBR1",
    "TGFBR2",
    "ENG",
    "ACVRL1",
}


# ============================================================
# LOAD RELEVANT READS FROM GROUND TRUTH
# ============================================================

def load_angiogenesis_truth(filename):
    """
    Scan read_truth.tsv.gz and retain only reads whose TRUE gene
    belongs to the angiogenesis gene list.

    Gene symbols are normalized to uppercase so mouse and macaque
    nomenclature are treated equivalently:

        Vegfa -> VEGFA
        VEGFA -> VEGFA

    Returns
    -------
    relevant_reads : dict

        read_id -> {
            gene_symbol,
            truth_species
        }
    """

    relevant_reads = {}

    processed = 0

    with gzip.open(filename, "rt") as infile:

        reader = csv.DictReader(
            infile,
            delimiter="\t"
        )

        for row in reader:

            processed += 1

            gene_symbol = row["gene_symbol"]

            if not gene_symbol:
                continue

            normalized_gene = gene_symbol.upper()

            if normalized_gene not in ANGIOGENESIS_GENES:
                continue

            relevant_reads[row["read_id"]] = {
                "gene_symbol": normalized_gene,
                "truth_species": row["species"]
            }

            if processed % 1000000 == 0:
                print(
                    f"Ground-truth reads scanned: "
                    f"{processed:,}"
                )

    print(
        f"Total ground-truth reads scanned: "
        f"{processed:,}"
    )

    print(
        f"Angiogenesis reads identified: "
        f"{len(relevant_reads):,}"
    )

    return relevant_reads


# ============================================================
# INITIALIZE COUNTERS
# ============================================================

def initialize_counts():
    """
    Initialize gene-level bilateral counters.
    """

    counts = defaultdict(
        lambda: {
            "mouse": {
                "total": 0,
                "correct": 0,
                "ambiguous": 0,
                "incorrect": 0,
                "unmapped": 0
            },
            "macaque": {
                "total": 0,
                "correct": 0,
                "ambiguous": 0,
                "incorrect": 0,
                "unmapped": 0
            }
        }
    )

    return counts


# ============================================================
# READ CLASSIFICATIONS IN STREAMING MODE
# ============================================================

def analyze_classifications(
    filename,
    relevant_reads,
    counts
):
    """
    Scan read_classification.tsv sequentially.

    Only reads previously identified from the ground truth as
    belonging to angiogenesis genes are analyzed.

    No full 15.7-million-read dictionary is loaded into memory.
    """

    processed = 0
    matched = 0

    with open(filename, "r") as infile:

        reader = csv.DictReader(
            infile,
            delimiter="\t"
        )

        for row in reader:

            processed += 1

            read_id = row["read_id"]

            truth = relevant_reads.get(
                read_id
            )

            if truth is None:
                continue

            gene = truth[
                "gene_symbol"
            ]

            truth_species = truth[
                "truth_species"
            ]

            classification = row[
                "classification"
            ]

            # Safety check:
            # species in read_classification.tsv should agree
            # with read_truth.tsv.gz.
            classification_truth_species = row[
                "truth_species"
            ]

            if (
                classification_truth_species
                != truth_species
            ):
                raise ValueError(
                    f"Species mismatch for read "
                    f"{read_id}: "
                    f"truth={truth_species}, "
                    f"classification="
                    f"{classification_truth_species}"
                )

            if truth_species not in (
                "mouse",
                "macaque"
            ):
                continue

            if classification not in (
                "correct",
                "ambiguous",
                "incorrect",
                "unmapped"
            ):
                continue

            counts[
                gene
            ][
                truth_species
            ][
                "total"
            ] += 1

            counts[
                gene
            ][
                truth_species
            ][
                classification
            ] += 1

            matched += 1

            if processed % 1000000 == 0:
                print(
                    f"Classification reads scanned: "
                    f"{processed:,}"
                )

    print(
        f"Total classification reads scanned: "
        f"{processed:,}"
    )

    print(
        f"Angiogenesis reads matched: "
        f"{matched:,}"
    )

    return matched


# ============================================================
# WRITE OUTPUT
# ============================================================

def write_results(
    counts,
    filename
):
    """
    Write one row per gene and true species.
    """

    with open(
        filename,
        "w",
        newline=""
    ) as outfile:

        writer = csv.writer(
            outfile,
            delimiter="\t"
        )

        writer.writerow([
            "gene_symbol",
            "truth_species",
            "total_reads",
            "correct",
            "ambiguous",
            "incorrect",
            "unmapped",
            "correct_percent",
            "ambiguous_percent",
            "incorrect_percent",
            "unmapped_percent"
        ])

        for gene in sorted(
            ANGIOGENESIS_GENES
        ):

            for species in (
                "mouse",
                "macaque"
            ):

                data = counts[
                    gene
                ][
                    species
                ]

                total = data[
                    "total"
                ]

                if total > 0:

                    correct_percent = (
                        100.0
                        * data["correct"]
                        / total
                    )

                    ambiguous_percent = (
                        100.0
                        * data["ambiguous"]
                        / total
                    )

                    incorrect_percent = (
                        100.0
                        * data["incorrect"]
                        / total
                    )

                    unmapped_percent = (
                        100.0
                        * data["unmapped"]
                        / total
                    )

                else:

                    correct_percent = 0.0
                    ambiguous_percent = 0.0
                    incorrect_percent = 0.0
                    unmapped_percent = 0.0

                writer.writerow([
                    gene,
                    species,
                    total,
                    data["correct"],
                    data["ambiguous"],
                    data["incorrect"],
                    data["unmapped"],
                    f"{correct_percent:.4f}",
                    f"{ambiguous_percent:.4f}",
                    f"{incorrect_percent:.4f}",
                    f"{unmapped_percent:.4f}"
                ])


# ============================================================
# MAIN
# ============================================================

def main():

    print(
        "Starting ground-truth angiogenesis analysis..."
    )

    print(
        "Loading angiogenesis reads "
        "from read_truth.tsv.gz..."
    )

    relevant_reads = (
        load_angiogenesis_truth(
            TRUTH_FILE
        )
    )

    if not relevant_reads:

        print(
            "No angiogenesis-related reads "
            "were found."
        )
        return

    counts = initialize_counts()

    print()

    print(
        "Scanning read classifications..."
    )

    matched = analyze_classifications(
        CLASSIFICATION_FILE,
        relevant_reads,
        counts
    )

    print()

    if matched != len(
        relevant_reads
    ):

        print(
            "WARNING: number of matched reads "
            "differs from ground truth."
        )

        print(
            f"Ground truth: "
            f"{len(relevant_reads):,}"
        )

        print(
            f"Matched: "
            f"{matched:,}"
        )

    else:

        print(
            "All angiogenesis ground-truth reads "
            "were found in the classification file."
        )

    print(
        "Writing bilateral gene summary..."
    )

    write_results(
        counts,
        OUTPUT_FILE
    )

    print()

    print(
        "Analysis complete."
    )

    print(
        f"Output: {OUTPUT_FILE}"
    )

    print(
        "Previous result files were not modified."
    )


if __name__ == "__main__":
    main()
