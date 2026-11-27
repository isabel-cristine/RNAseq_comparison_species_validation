#!/usr/bin/env python3

"""
Analyze species-discrimination ambiguity at the TRUE transcript/isoform level
for angiogenesis-related genes.

Each read is assigned to the transcript from which it was originally simulated
according to read_truth.tsv.gz. Its species-discrimination classification is
then obtained from read_classification.tsv.

Inputs
------
04_reads/read_truth.tsv.gz
07_results/read_classification.tsv

Outputs
-------
07_results/angiogenesis_isoform_truth_summary.tsv
07_results/angiogenesis_isoform_gene_summary.tsv

Previous results are not modified.
"""

import csv
import gzip
from collections import defaultdict


TRUTH_FILE = "04_reads/read_truth.tsv.gz"
CLASSIFICATION_FILE = "07_results/read_classification.tsv"
ISOFORM_OUTPUT = "07_results/angiogenesis_isoform_truth_summary.tsv"
GENE_SUMMARY_OUTPUT = "07_results/angiogenesis_isoform_gene_summary.tsv"

ANGIOGENESIS_GENES = {
    "VEGFA", "FLT1", "KDR", "FLT4", "ANGPT1", "ANGPT2", "TEK", "DLL4",
    "NOTCH1", "NOTCH4", "HIF1A", "EPAS1", "PGF", "NRP1", "NRP2", "FGF2",
    "FGFR1", "FGFR2", "PDGFB", "PDGFRB", "TGFBR1", "TGFBR2", "ENG", "ACVRL1",
}


def load_angiogenesis_truth(filename):
    """Retain only reads whose TRUE gene is in ANGIOGENESIS_GENES."""
    relevant_reads = {}
    processed = 0

    print("Scanning ground-truth file...")

    with gzip.open(filename, "rt") as infile:
        reader = csv.DictReader(infile, delimiter="\t")

        for row in reader:
            processed += 1

            gene_symbol = row["gene_symbol"]
            if not gene_symbol:
                continue

            gene = gene_symbol.upper()
            if gene not in ANGIOGENESIS_GENES:
                continue

            relevant_reads[row["read_id"]] = {
                "gene_symbol": gene,
                "species": row["species"],
                "transcript_id": row["transcript_id"],
            }

            if processed % 1_000_000 == 0:
                print(f"Ground-truth reads scanned: {processed:,}")

    print(f"Total ground-truth reads scanned: {processed:,}")
    print(f"Angiogenesis reads retained: {len(relevant_reads):,}")

    return relevant_reads


def initialize_isoform_counts():
    """Create counters for each true transcript/isoform."""
    return defaultdict(
        lambda: {
            "total": 0,
            "correct": 0,
            "ambiguous": 0,
            "incorrect": 0,
            "unmapped": 0,
        }
    )


def analyze_classifications(filename, relevant_reads):
    """Assign each relevant read's classification to its TRUE transcript."""
    counts = initialize_isoform_counts()
    processed = 0
    matched = 0

    print()
    print("Scanning read classifications...")

    with open(filename, "r") as infile:
        reader = csv.DictReader(infile, delimiter="\t")

        for row in reader:
            processed += 1
            read_id = row["read_id"]

            truth = relevant_reads.get(read_id)
            if truth is None:
                continue

            classification = row["classification"]
            if classification not in {
                "correct", "ambiguous", "incorrect", "unmapped"
            }:
                continue

            classification_species = row["truth_species"]
            if classification_species != truth["species"]:
                raise ValueError(
                    f"Species mismatch for read {read_id}: "
                    f"truth={truth['species']}, "
                    f"classification={classification_species}"
                )

            key = (
                truth["gene_symbol"],
                truth["species"],
                truth["transcript_id"],
            )

            counts[key]["total"] += 1
            counts[key][classification] += 1
            matched += 1

            if processed % 1_000_000 == 0:
                print(f"Classification reads scanned: {processed:,}")

    print(f"Total classification reads scanned: {processed:,}")
    print(f"Relevant reads matched: {matched:,}")

    return counts, matched


def write_isoform_results(counts, filename):
    """Write one row per true transcript/isoform."""
    rows = []

    for (gene, species, transcript_id), data in counts.items():
        total = data["total"]
        if total == 0:
            continue

        row = {
            "gene_symbol": gene,
            "truth_species": species,
            "transcript_id": transcript_id,
            "total_reads": total,
            "correct": data["correct"],
            "ambiguous": data["ambiguous"],
            "incorrect": data["incorrect"],
            "unmapped": data["unmapped"],
            "correct_percent": 100.0 * data["correct"] / total,
            "ambiguous_percent": 100.0 * data["ambiguous"] / total,
            "incorrect_percent": 100.0 * data["incorrect"] / total,
            "unmapped_percent": 100.0 * data["unmapped"] / total,
        }
        rows.append(row)

    rows.sort(
        key=lambda x: (
            x["gene_symbol"],
            x["truth_species"],
            -x["ambiguous_percent"],
            -x["total_reads"],
            x["transcript_id"],
        )
    )

    with open(filename, "w", newline="") as outfile:
        writer = csv.writer(outfile, delimiter="\t")

        writer.writerow([
            "gene_symbol",
            "truth_species",
            "transcript_id",
            "total_reads",
            "correct",
            "ambiguous",
            "incorrect",
            "unmapped",
            "correct_percent",
            "ambiguous_percent",
            "incorrect_percent",
            "unmapped_percent",
        ])

        for row in rows:
            writer.writerow([
                row["gene_symbol"],
                row["truth_species"],
                row["transcript_id"],
                row["total_reads"],
                row["correct"],
                row["ambiguous"],
                row["incorrect"],
                row["unmapped"],
                f"{row['correct_percent']:.4f}",
                f"{row['ambiguous_percent']:.4f}",
                f"{row['incorrect_percent']:.4f}",
                f"{row['unmapped_percent']:.4f}",
            ])

    return rows


def summarize_isoforms(rows):
    """
    Summarize the distribution of ambiguity among isoforms for each
    gene/species combination without imposing an arbitrary threshold.
    """
    grouped = defaultdict(list)

    for row in rows:
        key = (row["gene_symbol"], row["truth_species"])
        grouped[key].append(row)

    summaries = []

    for (gene, species), isoforms in grouped.items():
        total_reads = sum(x["total_reads"] for x in isoforms)
        total_ambiguous = sum(x["ambiguous"] for x in isoforms)

        overall_ambiguous_percent = (
            100.0 * total_ambiguous / total_reads
            if total_reads > 0
            else 0.0
        )

        ambiguity_values = [x["ambiguous_percent"] for x in isoforms]
        min_ambiguity = min(ambiguity_values)
        max_ambiguity = max(ambiguity_values)
        ambiguity_range = max_ambiguity - min_ambiguity

        highest_rate_isoform = max(
            isoforms,
            key=lambda x: (x["ambiguous_percent"], x["ambiguous"]),
        )

        highest_count_isoform = max(
            isoforms,
            key=lambda x: x["ambiguous"],
        )

        top_ambiguous_read_share = (
            100.0 * highest_count_isoform["ambiguous"] / total_ambiguous
            if total_ambiguous > 0
            else 0.0
        )

        summaries.append({
            "gene_symbol": gene,
            "truth_species": species,
            "n_isoforms": len(isoforms),
            "total_reads": total_reads,
            "total_ambiguous": total_ambiguous,
            "overall_ambiguous_percent": overall_ambiguous_percent,
            "min_isoform_ambiguous_percent": min_ambiguity,
            "max_isoform_ambiguous_percent": max_ambiguity,
            "isoform_ambiguity_range": ambiguity_range,
            "highest_rate_transcript": highest_rate_isoform["transcript_id"],
            "highest_rate_percent": highest_rate_isoform["ambiguous_percent"],
            "highest_count_transcript": highest_count_isoform["transcript_id"],
            "highest_count_ambiguous_reads": highest_count_isoform["ambiguous"],
            "top_isoform_ambiguous_read_share": top_ambiguous_read_share,
        })

    summaries.sort(
        key=lambda x: (
            x["gene_symbol"],
            x["truth_species"],
        )
    )

    return summaries


def write_gene_summary(summaries, filename):
    """Write the gene/species-level summary of isoform ambiguity."""
    with open(filename, "w", newline="") as outfile:
        writer = csv.writer(outfile, delimiter="\t")

        writer.writerow([
            "gene_symbol",
            "truth_species",
            "n_isoforms",
            "total_reads",
            "total_ambiguous",
            "overall_ambiguous_percent",
            "min_isoform_ambiguous_percent",
            "max_isoform_ambiguous_percent",
            "isoform_ambiguity_range",
            "highest_rate_transcript",
            "highest_rate_percent",
            "highest_count_transcript",
            "highest_count_ambiguous_reads",
            "top_isoform_ambiguous_read_share",
        ])

        for row in summaries:
            writer.writerow([
                row["gene_symbol"],
                row["truth_species"],
                row["n_isoforms"],
                row["total_reads"],
                row["total_ambiguous"],
                f"{row['overall_ambiguous_percent']:.4f}",
                f"{row['min_isoform_ambiguous_percent']:.4f}",
                f"{row['max_isoform_ambiguous_percent']:.4f}",
                f"{row['isoform_ambiguity_range']:.4f}",
                row["highest_rate_transcript"],
                f"{row['highest_rate_percent']:.4f}",
                row["highest_count_transcript"],
                row["highest_count_ambiguous_reads"],
                f"{row['top_isoform_ambiguous_read_share']:.4f}",
            ])


def main():
    print("Starting angiogenesis isoform ground-truth analysis...")

    relevant_reads = load_angiogenesis_truth(TRUTH_FILE)

    if not relevant_reads:
        print("No angiogenesis-related reads found.")
        return

    counts, matched = analyze_classifications(
        CLASSIFICATION_FILE,
        relevant_reads,
    )

    print()

    if matched != len(relevant_reads):
        print("WARNING: not all ground-truth reads were matched.")
        print(f"Ground truth: {len(relevant_reads):,}")
        print(f"Matched: {matched:,}")
    else:
        print("All angiogenesis ground-truth reads were matched.")

    print()
    print("Writing isoform-level table...")

    rows = write_isoform_results(
        counts,
        ISOFORM_OUTPUT,
    )

    print(f"True isoforms represented: {len(rows):,}")
    print("Generating gene-level isoform summary...")

    summaries = summarize_isoforms(rows)

    write_gene_summary(
        summaries,
        GENE_SUMMARY_OUTPUT,
    )

    print()
    print("Analysis complete.")
    print(f"Isoform table: {ISOFORM_OUTPUT}")
    print(f"Gene summary: {GENE_SUMMARY_OUTPUT}")
    print("Previous results were not modified.")


if __name__ == "__main__":
    main()
