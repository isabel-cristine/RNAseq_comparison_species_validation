#!/usr/bin/env python3

"""
Compare simulated reads with Bowtie2 alignments.

Inputs
------
04_reads/read_truth.tsv.gz
03_database/rna_species_validation.db
05_alignment/alignment/aligned.bam

Output
------
07_results/read_classification.tsv
"""

import csv
import gzip
import sqlite3

import pysam


TRUTH_FILE = "04_reads/read_truth.tsv.gz"
DATABASE = "03_database/rna_species_validation.db"
BAM_FILE = "05_alignment/alignment/aligned.bam"
OUTPUT_FILE = "07_results/read_classification.tsv"


def load_truth(filename):
    """
    Load the true species of every simulated read.
    """

    truth = {}

    with gzip.open(filename, "rt") as infile:

        reader = csv.DictReader(infile, delimiter="\t")

        for row in reader:

            truth[row["read_id"]] = row["species"]

    return truth


def load_transcript_species(database):
    """
    Load transcript -> species dictionary.
    """

    conn = sqlite3.connect(database)

    cursor = conn.cursor()

    cursor.execute(
        """
        SELECT transcript_id, species
        FROM transcripts
        """
    )

    transcript_species = {}

    for transcript_id, species in cursor.fetchall():

        transcript_species[transcript_id] = species

    conn.close()

    return transcript_species


def classify_read(truth_species, mouse_hits, macaque_hits):
    """
    Classify a read based on its alignments.
    """

    total_hits = mouse_hits + macaque_hits

    if total_hits == 0:
        return "unmapped"

    if mouse_hits > 0 and macaque_hits > 0:
        return "ambiguous"

    if truth_species == "mouse":

        if mouse_hits > 0:
            return "correct"
        else:
            return "incorrect"

    if truth_species == "macaque":

        if macaque_hits > 0:
            return "correct"
        else:
            return "incorrect"

    return "unknown"


def process_bam(truth, transcript_species):
    """
    Process the BAM file and classify every simulated read.
    """

    processed_reads = set()

    bam = pysam.AlignmentFile(BAM_FILE, "rb")

    outfile = open(OUTPUT_FILE, "w", newline="")

    writer = csv.writer(outfile, delimiter="\t")

    writer.writerow([
        "read_id",
        "truth_species",
        "mouse_hits",
        "macaque_hits",
        "total_hits",
        "classification"
    ])

    current_read = None

    mouse_hits = 0
    macaque_hits = 0

    processed_alignments = 0
    missing_transcripts = 0

    for aln in bam:

        if aln.is_unmapped:
            continue

        read_id = aln.query_name

        if current_read is None:
            current_read = read_id

        if read_id != current_read:

            truth_species = truth.get(current_read)

            if truth_species is not None:

                classification = classify_read(
                    truth_species,
                    mouse_hits,
                    macaque_hits
                )

                writer.writerow([
                    current_read,
                    truth_species,
                    mouse_hits,
                    macaque_hits,
                    mouse_hits + macaque_hits,
                    classification
                ])

                processed_reads.add(current_read)

            current_read = read_id

            mouse_hits = 0
            macaque_hits = 0

        # Remove Ensembl transcript version
        # Example:
        # ENSMMUT00000000001.4 -> ENSMMUT00000000001

        transcript = aln.reference_name.rsplit(".", 1)[0]

        species = transcript_species.get(transcript)

        if species is None:
            missing_transcripts += 1
            continue

        if species == "mouse":
            mouse_hits += 1

        elif species == "macaque":
            macaque_hits += 1

        processed_alignments += 1

        if processed_alignments % 1000000 == 0:
            print(f"{processed_alignments:,} alignments processed...")

    # Save last read

    if current_read is not None:

        truth_species = truth.get(current_read)

        if truth_species is not None:

            classification = classify_read(
                truth_species,
                mouse_hits,
                macaque_hits
            )

            writer.writerow([
                current_read,
                truth_species,
                mouse_hits,
                macaque_hits,
                mouse_hits + macaque_hits,
                classification
            ])

            processed_reads.add(current_read)

    print("Writing unmapped reads...")

    for read_id, truth_species in truth.items():

        if read_id not in processed_reads:

            writer.writerow([
                read_id,
                truth_species,
                0,
                0,
                0,
                "unmapped"
            ])

    print(f"Missing transcripts: {missing_transcripts}")

    outfile.close()
    bam.close()


def main():

    print("Loading truth table...")
    truth = load_truth(TRUTH_FILE)

    print("Loading transcript species...")
    transcript_species = load_transcript_species(DATABASE)

    print("Processing BAM...")
    process_bam(truth, transcript_species)

    print("Done.")


if __name__ == "__main__":
    main()
