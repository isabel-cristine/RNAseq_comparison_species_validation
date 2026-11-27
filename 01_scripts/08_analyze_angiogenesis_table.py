#!/usr/bin/env python3

"""
Create an analytical table for angiogenesis-related genes.

Input
-----
07_results/angiogenesis_comparative_table.csv

Output
------
07_results/angiogenesis_analytical_table.csv

The original comparative table is not modified.
"""

import csv


INPUT_FILE = "07_results/angiogenesis_comparative_table.csv"
OUTPUT_FILE = "07_results/angiogenesis_analytical_table.csv"


def discrimination_category(correct_percent):
    """
    Classify species discrimination according to the percentage
    of correctly classified reads.
    """

    if correct_percent >= 90:
        return "high"

    elif correct_percent >= 70:
        return "moderate"

    else:
        return "low"


def ambiguity_category(ambiguous_percent):
    """
    Classify the observed level of ambiguous reads.
    """

    if ambiguous_percent < 10:
        return "low"

    elif ambiguous_percent < 30:
        return "moderate"

    elif ambiguous_percent < 50:
        return "high"

    else:
        return "very_high"


def interpretation(correct_percent, ambiguous_percent):
    """
    Generate a short objective interpretation based only
    on the observed classification results.
    """

    discrimination = discrimination_category(correct_percent)
    ambiguity = ambiguity_category(ambiguous_percent)

    return (
        f"{discrimination} discrimination; "
        f"{ambiguity} observed ambiguity"
    )


def main():

    rows = []

    with open(INPUT_FILE, "r", newline="") as infile:

        reader = csv.DictReader(infile)

        for row in reader:

            total_reads = int(row["macaque_total_reads"])
            correct_percent = float(row["macaque_correct_percent"])
            ambiguous_percent = float(row["macaque_ambiguous_percent"])

            # Genes without reads should not be interpreted
            if total_reads == 0:
                discrimination = "not_applicable"
                ambiguity = "not_applicable"
                interpretation_text = "no reads available for analysis"

            else:
                discrimination = discrimination_category(
                    correct_percent
                )

                ambiguity = ambiguity_category(
                    ambiguous_percent
                )

                interpretation_text = interpretation(
                    correct_percent,
                    ambiguous_percent
                )

            row["discrimination_category"] = discrimination
            row["ambiguity_category"] = ambiguity
            row["interpretation"] = interpretation_text

            rows.append(row)

    if not rows:
        raise RuntimeError("No data found in input file.")

    original_columns = list(rows[0].keys())

    # The three analytical columns were already added to the dictionary.
    # DictWriter will preserve the resulting order.

    with open(OUTPUT_FILE, "w", newline="") as outfile:

        writer = csv.DictWriter(
            outfile,
            fieldnames=original_columns
        )

        writer.writeheader()
        writer.writerows(rows)

    print(f"Genes analyzed: {len(rows)}")
    print(f"Analytical table created: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
