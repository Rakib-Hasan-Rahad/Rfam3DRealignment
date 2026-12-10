"""Step d1b: NCBI taxon of the GenBank-type seed rows that matched a PDB chain, from Rfam 15.1's rfamseq table.

RNAcentral seed rows carry their taxon in the row name (URS..._<taxid>/...); every other matched seed row is looked up
in rfamseq.txt.gz (Rfam 15.1 database_files, about 1 GB; not included here) by accession.version (column ncbi_id).
Usage: python d1b_row_taxa.py <path to rfamseq.txt.gz>
Inputs: outputs/d1/matches.tsv. Output: outputs/d1/row_taxa.tsv (accession, ncbi_id, rfamseq_acc)
"""
import gzip
import os
import re
import sys

import common as C


def main():
    want = set()
    for m in C.read_tsv(os.path.join(C.OUT, "d1", "matches.tsv")):
        for rid in m["rows_same_sequence"].split(";"):
            if not re.match(r"^URS[0-9A-F]+_\d+/", rid):
                want.add(rid.split("/")[0])
    rows, found = [], set()
    with gzip.open(sys.argv[1], "rt", errors="replace") as f:
        for line in f:
            x = line.split("\t", 4)
            for k in (x[0], f"{x[1]}.{int(x[2])}"):
                if k in want and k not in found:
                    rows.append(dict(accession=k, ncbi_id=x[3], rfamseq_acc=x[0]))
                    found.add(k)
    C.write_tsv(os.path.join(C.OUT, "d1", "row_taxa.tsv"), sorted(rows, key=lambda r: r["accession"]),
                ["accession", "ncbi_id", "rfamseq_acc"])
    print(f"accessions wanted {len(want)}, found {len(found)}, missing {sorted(want - found)[:20]}")


if __name__ == "__main__":
    main()
