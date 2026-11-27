#!/usr/bin/env python3

import sqlite3
import gzip

DATABASE = "../03_database/rna_species_validation.db"

FASTQ_OUT = "../04_reads/mixed_reads.fastq.gz"
TRUTH_OUT = "../04_reads/read_truth.tsv.gz"


def main():

    conn = sqlite3.connect(DATABASE)
    cur = conn.cursor()

    query = """
    SELECT
        read_id,
        species,
        transcript_id,
        gene_id,
        gene_symbol,
        sequence
    FROM simulated_reads
    ORDER BY species, transcript_id, start_pos;
    """

    quality = "I" * 150

    n_reads = 0

    with gzip.open(FASTQ_OUT, "wt") as fastq, \
         gzip.open(TRUTH_OUT, "wt") as truth:

        truth.write(
            "read_id\tspecies\ttranscript_id\tgene_id\tgene_symbol\n"
        )

        for row in cur.execute(query):

            read_id, species, transcript_id, gene_id, gene_symbol, sequence = row

            fastq.write(
                f"@{read_id}\n"
                f"{sequence}\n"
                "+\n"
                f"{quality}\n"
            )

            truth.write(
                f"{read_id}\t"
                f"{species}\t"
                f"{transcript_id}\t"
                f"{gene_id}\t"
                f"{gene_symbol}\n"
            )

            n_reads += 1

            if n_reads % 1000000 == 0:
                print(f"{n_reads:,} reads exported")

    conn.close()

    print("\nFinished!\n")
    print(f"Reads exported: {n_reads:,}")


if __name__ == "__main__":
    main()
