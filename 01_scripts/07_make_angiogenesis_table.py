#!/usr/bin/env python3

import csv

INPUT_FILE = "07_results/angiogenesis_gene_summary.tsv"
OUTPUT_FILE = "07_results/angiogenesis_comparative_table.csv"


def main():

    data = {}

    with open(INPUT_FILE, "r") as infile:

        reader = csv.DictReader(infile, delimiter="\t")

        for row in reader:

            gene = row["gene_symbol"]
            species = row["truth_species"]

            if gene not in data:
                data[gene] = {}

            data[gene][species] = row

    fieldnames = [
        "gene_symbol",
        "mouse_total_reads",
        "mouse_correct",
        "mouse_correct_percent",
        "mouse_ambiguous",
        "mouse_ambiguous_percent",
        "mouse_incorrect",
        "mouse_unmapped",
        "macaque_total_reads",
        "macaque_correct",
        "macaque_correct_percent",
        "macaque_ambiguous",
        "macaque_ambiguous_percent",
        "macaque_incorrect",
        "macaque_unmapped"
    ]

    with open(OUTPUT_FILE, "w", newline="") as outfile:

        writer = csv.DictWriter(
            outfile,
            fieldnames=fieldnames
        )

        writer.writeheader()

        for gene in sorted(data):

            mouse = data[gene].get("mouse")
            macaque = data[gene].get("macaque")

            row = {
                "gene_symbol": gene,

                "mouse_total_reads": mouse["total_reads"] if mouse else 0,
                "mouse_correct": mouse["correct"] if mouse else 0,
                "mouse_correct_percent": mouse["correct_percent"] if mouse else 0,
                "mouse_ambiguous": mouse["ambiguous"] if mouse else 0,
                "mouse_ambiguous_percent": mouse["ambiguous_percent"] if mouse else 0,
                "mouse_incorrect": mouse["incorrect"] if mouse else 0,
                "mouse_unmapped": mouse["unmapped"] if mouse else 0,

                "macaque_total_reads": macaque["total_reads"] if macaque else 0,
                "macaque_correct": macaque["correct"] if macaque else 0,
                "macaque_correct_percent": macaque["correct_percent"] if macaque else 0,
                "macaque_ambiguous": macaque["ambiguous"] if macaque else 0,
                "macaque_ambiguous_percent": macaque["ambiguous_percent"] if macaque else 0,
                "macaque_incorrect": macaque["incorrect"] if macaque else 0,
                "macaque_unmapped": macaque["unmapped"] if macaque else 0
            }

            writer.writerow(row)

    print(f"Table created: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
