#!/usr/bin/env python3

"""
01_build_database.py

Lê os transcriptomas FASTA de Macaca mulatta e Mus musculus,
extrai informações dos transcritos e constrói um banco SQLite.

Tabela criada:

transcripts
-----------
transcript_id
gene_id
gene_symbol
species
length
sequence

Uso:

python3 01_build_database.py \
    ../02_reference/macaque/Macaca_mulatta.Mmul_10.cdna.all.fa \
    ../02_reference/mouse/Mus_musculus.GRCm39.cdna.all.fa \
    ../03_database/transcriptome.db
"""

import sqlite3
import re
import sys
from pathlib import Path


###############################
# Funções auxiliares
###############################

def create_database(db_file):
    """
    Cria o banco SQLite e a tabela principal.
    """

    conn = sqlite3.connect(db_file)
    cur = conn.cursor()

    cur.execute("""
    DROP TABLE IF EXISTS transcripts
    """)

    cur.execute("""
    CREATE TABLE transcripts (

        transcript_id TEXT PRIMARY KEY,

        gene_id TEXT,

        gene_symbol TEXT,

        species TEXT,

        length INTEGER,

        sequence TEXT

    )
    """)

    conn.commit()

    return conn


def parse_fasta(fasta_file, species, conn):
    """
    Lê um FASTA e insere seus transcritos no banco.
    """

    cursor = conn.cursor()

    transcript_id = None
    gene_id = None
    gene_symbol = None
    sequence = []

    inserted = 0

    with open(fasta_file) as fasta:

        for line in fasta:

            line = line.strip()

            if line.startswith(">"):

                # salva registro anterior

                if transcript_id is not None:

                    seq = "".join(sequence)

                    cursor.execute("""

                    INSERT INTO transcripts
                    VALUES (?,?,?,?,?,?)

                    """, (

                        transcript_id,
                        gene_id,
                        gene_symbol,
                        species,
                        len(seq),
                        seq

                    ))

                    inserted += 1

                ##################################

                header = line[1:]

                transcript_id = header.split()[0].split(".")[0]

                gene_match = re.search(r'gene:([A-Za-z0-9_.]+)', header)

                if gene_match:
                    gene_id = gene_match.group(1).split(".")[0]
                else:
                    gene_id = None

                symbol_match = re.search(r'gene_symbol:([^\s]+)', header)

                if symbol_match:
                    gene_symbol = symbol_match.group(1)
                else:
                    gene_symbol = None

                sequence = []

            else:

                sequence.append(line)

        ############################
        # último transcrito
        ############################

        if transcript_id is not None:

            seq = "".join(sequence)

            cursor.execute("""

            INSERT INTO transcripts
            VALUES (?,?,?,?,?,?)

            """, (

                transcript_id,
                gene_id,
                gene_symbol,
                species,
                len(seq),
                seq

            ))

            inserted += 1

    conn.commit()

    print(f"{species}: {inserted:,} transcripts imported.")


def create_indexes(conn):
    """
    Cria índices para acelerar consultas.
    """

    cursor = conn.cursor()

    cursor.execute("""
    CREATE INDEX idx_gene
    ON transcripts(gene_id)
    """)

    cursor.execute("""
    CREATE INDEX idx_species
    ON transcripts(species)
    """)

    cursor.execute("""
    CREATE INDEX idx_symbol
    ON transcripts(gene_symbol)
    """)

    conn.commit()


def summarize_database(conn):

    cursor = conn.cursor()

    print("\nSummary\n")

    cursor.execute("""
    SELECT species,
           COUNT(*)
    FROM transcripts
    GROUP BY species
    """)

    for row in cursor.fetchall():

        print(f"{row[0]:10s} {row[1]:>10,d}")

    cursor.execute("""
    SELECT COUNT(*)
    FROM transcripts
    """)

    total = cursor.fetchone()[0]

    print(f"\nTotal transcripts: {total:,}")


###########################################
# Programa principal
###########################################

if len(sys.argv) != 4:

    sys.exit("""

Usage:

python3 01_build_database.py \
macaque.fa \
mouse.fa \
transcriptome.db

""")

macaque_fasta = Path(sys.argv[1])

mouse_fasta = Path(sys.argv[2])

database = Path(sys.argv[3])

print("\nCreating database...")

conn = create_database(database)

print("Importing macaque transcriptome...")

parse_fasta(macaque_fasta, "macaque", conn)

print("Importing mouse transcriptome...")

parse_fasta(mouse_fasta, "mouse", conn)

print("Creating indexes...")

create_indexes(conn)

summarize_database(conn)

conn.close()

print("\nDone.\n")
