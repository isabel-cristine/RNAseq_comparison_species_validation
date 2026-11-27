#!/usr/bin/env python3

import sqlite3

# ==========================
# Configurações
# ==========================

READ_LENGTH = 150
STEP = 50

# ==========================


def create_table(conn):

    cur = conn.cursor()

    cur.execute("DROP TABLE IF EXISTS simulated_reads")

    cur.execute("""
    CREATE TABLE simulated_reads (

        read_id INTEGER PRIMARY KEY AUTOINCREMENT,

        transcript_id TEXT,
        gene_id TEXT,
        gene_symbol TEXT,

        species TEXT,

        start_pos INTEGER,

        read_length INTEGER,

        sequence TEXT

    )
    """)

    conn.commit()


def simulate_reads(conn):

    select_cur = conn.cursor()
    insert_cur = conn.cursor()

    transcripts = select_cur.execute("""

    SELECT
        transcript_id,
        gene_id,
        gene_symbol,
        species,
        sequence

    FROM ortholog_transcripts

    WHERE is_long_enough = 1

    """)

    total_reads = 0
    total_transcripts = 0

    for transcript in transcripts:

        transcript_id, gene_id, gene_symbol, species, sequence = transcript

        seq_len = len(sequence)

        n_reads = 0

        for start in range(0, seq_len - READ_LENGTH + 1, STEP):

            read = sequence[start:start + READ_LENGTH]

            insert_cur.execute("""

            INSERT INTO simulated_reads (

                transcript_id,
                gene_id,
                gene_symbol,
                species,
                start_pos,
                read_length,
                sequence

            )

            VALUES (?,?,?,?,?,?,?)

            """, (

                transcript_id,
                gene_id,
                gene_symbol,
                species,
                start + 1,          # pos começa em 1
                READ_LENGTH,
                read

            ))

            n_reads += 1

        total_reads += n_reads
        total_transcripts += 1

        if total_transcripts % 1000 == 0:

            conn.commit()

            print(
                f"{total_transcripts:,} transcripts processed "
                f"({total_reads:,} reads generated)"
            )

    conn.commit()

    print("\nFinished!\n")

    print(f"Transcripts processed : {total_transcripts:,}")
    print(f"Reads generated       : {total_reads:,}")


def summarize(conn):

    cur = conn.cursor()

    print("\nSummary\n")

    for row in cur.execute("""

    SELECT
        species,
        COUNT(*)

    FROM simulated_reads

    GROUP BY species

    """):

        print(f"{row[0]:8s} {row[1]:,}")


def main():

    database = "../04_database/rna_species_validation.db"

    conn = sqlite3.connect(database)

    create_table(conn)

    simulate_reads(conn)

    summarize(conn)

    conn.close()


if __name__ == "__main__":
    main()
