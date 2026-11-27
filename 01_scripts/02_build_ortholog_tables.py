#!/usr/bin/env python3

import sqlite3
import csv
import sys


#############################################################

def create_tables(conn):

    cur = conn.cursor()

    cur.execute("DROP TABLE IF EXISTS ortholog_genes")

    cur.execute("""
    CREATE TABLE ortholog_genes (

        macaque_gene TEXT,
        mouse_gene TEXT,

        identity_target REAL,
        identity_query REAL,

        confidence INTEGER,

        PRIMARY KEY(macaque_gene, mouse_gene)

    )
    """)

    cur.execute("DROP TABLE IF EXISTS ortholog_transcripts")

    cur.execute("""
    CREATE TABLE ortholog_transcripts (

        transcript_id TEXT PRIMARY KEY,

        gene_id TEXT,

        gene_symbol TEXT,

        species TEXT,

        length INTEGER,

        is_long_enough INTEGER,

        sequence TEXT

    )
    """)

    conn.commit()


#############################################################

def import_biomart(file, conn):

    cur = conn.cursor()

    genes = set()

    with open(file) as f:

        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            if row["Mouse homology type"] != "ortholog_one2one":
                continue

            if row["Mouse orthology confidence [0 low, 1 high]"] != "1":
                continue

            macaque_gene = row["Gene stable ID"]
            mouse_gene = row["Mouse gene stable ID"]

            identity_target = float(
                row["%id. target Mouse gene identical to query gene"]
            )

            identity_query = float(
                row["%id. query gene identical to target Mouse gene"]
            )

            genes.add(macaque_gene)
            genes.add(mouse_gene)

            cur.execute("""

            INSERT OR IGNORE INTO ortholog_genes

            VALUES (?,?,?,?,?)

            """, (

                macaque_gene,
                mouse_gene,
                identity_target,
                identity_query,
                1

            ))

    conn.commit()

    return genes


#############################################################

def populate_transcripts(conn, genes):

    cur = conn.cursor()

    inserted = 0

    for gene in genes:

        rows = cur.execute("""

        SELECT
            transcript_id,
            gene_id,
            gene_symbol,
            species,
            length,
            sequence

        FROM transcripts

        WHERE gene_id = ?

        """, (gene,)).fetchall()

        for r in rows:

            cur.execute("""

            INSERT OR IGNORE INTO ortholog_transcripts

            VALUES (?,?,?,?,?,?,?)

            """, (

                r[0],
                r[1],
                r[2],
                r[3],
                r[4],
                1 if r[4] >= 150 else 0,
                r[5]

            ))

            inserted += 1

    conn.commit()

    print(f"{inserted:,} transcript records inserted.")


#############################################################

def summarize(conn):

    cur = conn.cursor()

    print("\nSummary\n")

    n = cur.execute("""
        SELECT COUNT(*)
        FROM ortholog_genes
    """).fetchone()[0]

    print(f"Ortholog genes: {n:,}")

    n = cur.execute("""
        SELECT COUNT(*)
        FROM ortholog_transcripts
    """).fetchone()[0]

    print(f"Ortholog transcripts: {n:,}")

    print()

    for row in cur.execute("""

        SELECT
            species,
            COUNT(*)

        FROM ortholog_transcripts

        GROUP BY species

    """):

        print(row[0], row[1])


#############################################################

if len(sys.argv) != 3:

    sys.exit("""

Usage:

python3 03_build_ortholog_tables.py \
species_validation.db \
orthologs_high_confidence.tsv

""")


database = sys.argv[1]
biomart = sys.argv[2]

conn = sqlite3.connect(database)

create_tables(conn)

genes = import_biomart(biomart, conn)

populate_transcripts(conn, genes)

summarize(conn)

conn.close()
