#!/usr/bin/env python3

import re
import csv
import sys

fasta = sys.argv[1]
outfile = sys.argv[2]

records = []

with open(fasta) as f:

    transcript = None
    gene = None
    seq = []

    for line in f:

        line = line.strip()

        if line.startswith(">"):

            if transcript is not None:

                records.append([
                    transcript,
                    gene,
                    len("".join(seq))
                ])

            header = line[1:]

            transcript = header.split()[0].split(".")[0]

            m = re.search(r'gene:([A-Za-z0-9_.]+)', header)

            if m:
                gene = m.group(1).split(".")[0]
            else:
                gene = "NA"

            seq = []

        else:

            seq.append(line)

    if transcript is not None:

        records.append([
            transcript,
            gene,
            len("".join(seq))
        ])

with open(outfile, "w", newline="") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "Transcript_ID",
        "Gene_ID",
        "Length"
    ])

    writer.writerows(records)

print(f"{len(records)} transcripts indexed.")
