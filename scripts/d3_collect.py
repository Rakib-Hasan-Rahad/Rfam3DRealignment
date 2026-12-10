"""Step d3b: collect the results of scripts/external/d3_stage_annotate.sh into outputs/d3.

Usage: python d3_collect.py <run folder>   (the folder holding stage/PDB, stage/meta and mca/)
Outputs (outputs/d3/): PDB/<sid>.pdb, mca/<sid>.mca, staged.tsv (one row per structure), residues.tsv (one row per
residue with coordinates: seed position, label_seq_id, author number, residue name, number of atoms)
"""
import glob
import os
import shutil
import sys

import common as C


def main():
    run = sys.argv[1]
    d = C.outdir("d3")
    for sub in ("PDB", "mca"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    staged, residues = [], []
    for st in sorted(glob.glob(os.path.join(run, "stage", "meta", "*.status.tsv"))):
        sid = os.path.basename(st).split(".")[0]
        staged += C.read_tsv(st)
        residues += C.read_tsv(os.path.join(run, "stage", "meta", f"{sid}.residues.tsv"))
        shutil.copy(os.path.join(run, "stage", "PDB", f"{sid}.pdb"), os.path.join(d, "PDB", f"{sid}.pdb"))
        shutil.copy(os.path.join(run, "mca", f"{sid}.mca"), os.path.join(d, "mca", f"{sid}.mca"))
    C.write_tsv(os.path.join(d, "staged.tsv"), staged)
    C.write_tsv(os.path.join(d, "residues.tsv"), residues)
    print(f"structures {len(staged)}, ok {sum(s['status'] == 'ok' for s in staged)}, residues {len(residues)}")


if __name__ == "__main__":
    main()
