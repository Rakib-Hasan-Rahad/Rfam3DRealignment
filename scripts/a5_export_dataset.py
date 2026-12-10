"""Step a5: export the dataset described in the manuscript (Section 2.1) to a stand-alone folder (dataset/).

Contents: the RNA 3D structures (PDB format, as aligned by STAR3D), their MC-Annotate annotations, the Rfam sequence
mapping of every structure, all candidate pairs with the two pair filters, and the STAR3D alignment of every final pair.
Usage: python scripts/a5_export_dataset.py OUT_DIR   (the repository's copy is dataset/)
"""
import csv
import gzip
import hashlib
import json
import os
import shutil
import sys

import common as C

OUT = sys.argv[1]
O = C.OUT


def rd(p):
    return list(csv.DictReader(open(os.path.join(O, p)), delimiter="\t"))


def wr(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])


def family_names():
    """Rfam family names (#=GF DE) from the Rfam 15.1 seed file."""
    names, ac = {}, None
    with gzip.open(C.SEED, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("#=GF AC"):
                ac = line.split()[2]
            elif line.startswith("#=GF DE") and ac:
                names[ac] = line[10:].strip()
    return names


def main():
    final = rd("d5/final_pairs.tsv")
    cand = rd("d5/pairs_filtered.tsv")
    final_ids = {r["pair_id"] for r in final}
    sids = sorted({r["a"] for r in final} | {r["b"] for r in final})
    sel = {r["structure_id"]: r for r in rd("d2/structures_selected.tsv")}
    staged = {r["structure_id"]: r for r in rd("d3/staged.tsv")}
    fam = family_names()
    for d in ("structures", "annotations", "star3d_alignments"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)

    rows = []
    for s in sids:
        a, st = sel[s], staged[s]
        src = os.path.join(O, "d3", "PDB", f"{s.lower()}.pdb")
        shutil.copyfile(src, os.path.join(OUT, "structures", f"{s}.pdb"))
        shutil.copyfile(os.path.join(O, "d3", "mca", f"{s.lower()}.mca"), os.path.join(OUT, "annotations", f"{s}.mca"))
        L, n = int(a["region_length"]), int(a["residues_with_coordinates"])
        rows.append(dict(structure_id=s, family=a["family"], family_name=fam.get(a["family"], ""), pdb_id=a["pdb_id"].upper(),
                         chain=a["chain"], chain_region=f"{a['start']}-{a['end']}", rfam_seed_sequence=a["row_id"],
                         length=L, residues_with_coordinates=n, residues_without_coordinates=L - n,
                         species=a["species_name"], method=a["method"], resolution=a["resolution"],
                         release_date=a["release_date"], sequence=a["sequence"],
                         structure_file=f"structures/{s}.pdb", annotation_file=f"annotations/{s}.mca",
                         sha256=hashlib.sha256(open(src, "rb").read()).hexdigest()))
    wr(os.path.join(OUT, "structures.tsv"), rows, list(rows[0]))

    prs = []
    for r in cand:
        fin = r["pair_id"] in final_ids
        if fin:
            shutil.copyfile(os.path.join(O, "d5", "aln", f"{r['pair_id']}.aln"),
                            os.path.join(OUT, "star3d_alignments", f"{r['pair_id']}.aln"))
        prs.append(dict(pair_id=r["pair_id"], family=r["family"], structure_a=r["a"], structure_b=r["b"],
                        pdb_chain_a=r["a_pdb_chain"], pdb_chain_b=r["b_pdb_chain"], species_a=r["a_species"],
                        species_b=r["b_species"], residues_with_coordinates_a=r["n_a"],
                        residues_with_coordinates_b=r["n_b"], star3d_alignment=r["star3d_alignment"],
                        aligned_residue_pairs=r["aligned_pairs"], coverage=r["coverage"],
                        longest_unaligned_run=r["G_max"], filter_coverage=r["F1"], filter_gap=r["F2"],
                        in_final_dataset="yes" if fin else "no",
                        star3d_alignment_file=f"star3d_alignments/{r['pair_id']}.aln" if fin else ""))
    wr(os.path.join(OUT, "pairs.tsv"), prs, list(prs[0]))
    json.dump({"pairs_final": len(final), "pairs_candidate": len(cand), "structures": len(sids),
               "pdb_entries": len({r["pdb_id"] for r in rows}),
               "pdb_chains": len({(r["pdb_id"], r["chain"]) for r in rows}),
               "families": len({r["family"] for r in rows})},
              open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print("exported", len(sids), "structures,", len(final), "final pairs of", len(cand))


if __name__ == "__main__":
    main()
