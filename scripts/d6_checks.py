"""Step d6: final checks and dataset tables.

Checks
  (1) every staged structure holds exactly the atoms of RCSB's own model (ModelServer, first model, first alternate
      location), with the same coordinates; this also shows that every residue left without coordinates is a residue
      RCSB itself reports as unobserved;
  (2) every staged residue is A, C, G or U and equals the letter of the seed sequence at that position;
  (3) every kept chain region (BLAST trim) spells exactly its seed sequence;
  (4) every final pair has two structures of the same family, from different species.
Tables (outputs/d6/): checks_rcsb_atoms.tsv, step_counts.tsv, family_composition.tsv, summary.json
RCSB ModelServer files are cached in inputs/rcsb_modelserver/ (fetched 8 Dec 2026).
"""
import collections
import concurrent.futures as cf
import gzip
import json
import os
import subprocess

import common as C

MS = os.path.join(C.INP, "rcsb_modelserver")


def fetch(pdb, ch):
    fn = os.path.join(MS, f"{pdb}_{ch}.cif")
    if not os.path.exists(fn) or os.path.getsize(fn) < 100:
        for q in ("&model_nums=1", ""):  # some entries return nothing with model_nums=1
            url = f"https://models.rcsb.org/v1/{pdb}/atoms?auth_asym_id={ch}{q}&encoding=cif"
            subprocess.run(["curl", "-s", "-f", "-m", "300", "-o", fn, url], check=True)
            if os.path.getsize(fn) > 100 and "_atom_site." in open(fn).read():
                break
    return fn


def parse_cif(fn, a, b):
    L = open(fn).read().splitlines()
    idx = [k for k, l in enumerate(L) if l.startswith("_atom_site.")]
    cols = {L[k].split(".", 1)[1].strip(): j for j, k in enumerate(idx)}
    out, model = {}, None
    for l in L[idx[-1] + 1:]:
        if l.startswith(("#", "loop_", "_")):
            break
        r = l.split()
        if model is None:
            model = r[cols["pdbx_PDB_model_num"]]
        if r[cols["pdbx_PDB_model_num"]] != model:
            continue
        s = r[cols["label_seq_id"]]
        if s in (".", "?") or not a <= int(s) <= b:
            continue
        key = (int(s) - a + 1, r[cols["label_atom_id"]].strip('"'))
        if key not in out:
            out[key] = (r[cols["label_comp_id"]], tuple(float(r[cols[k]]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")))
    return out


def parse_pdb(fn):
    out = {}
    for l in open(fn):
        if l.startswith(("ATOM", "HETATM")):
            out[(int(l[22:26]), l[12:16].strip())] = (l[17:20].strip(), (float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out


def compare(j):
    sid, pdb, ch, a, b = j["structure_id"], j["pdb_id"], j["chain"], int(j["start"]), int(j["end"])
    ref = parse_cif(fetch(pdb, ch), a, b)
    st = parse_pdb(os.path.join(C.OUT, "d3", "PDB", f"{sid.lower()}.pdb"))
    common = set(ref) & set(st)
    dmax = max((max(abs(x - y) for x, y in zip(ref[k][1], st[k][1])) for k in common), default=0.0)
    return dict(structure_id=sid, pdb_id=pdb, chain=ch, rcsb_atoms=len(ref), staged_atoms=len(st),
                atoms_only_rcsb=len(set(ref) - set(st)), atoms_only_staged=len(set(st) - set(ref)),
                rcsb_residues=len({k[0] for k in ref}), staged_residues=len({k[0] for k in st}),
                max_coordinate_difference=f"{dmax:.4f}", residue_name_differences=sum(ref[k][0] != st[k][0] for k in common))


def family_names():
    names, cur = {}, {}
    with gzip.open(os.path.join(C.INP, "rfam", "Rfam.seed.gz"), "rt", errors="replace") as f:
        for line in f:
            if line.startswith(("#=GF ID", "#=GF AC")):
                cur[line[5:7]] = line.split(None, 2)[2].strip()
            elif line.startswith("//"):
                names[cur.get("AC")] = cur.get("ID", "")
                cur = {}
    return names


def main():
    d = C.outdir("d6")
    os.makedirs(MS, exist_ok=True)
    staged = C.read_tsv(os.path.join(C.OUT, "d3", "staged.tsv"))
    with cf.ThreadPoolExecutor(6) as ex:
        cmp_rows = list(ex.map(compare, staged))
    C.write_tsv(f"{d}/checks_rcsb_atoms.tsv", cmp_rows)

    sel = {r["structure_id"]: r for r in C.read_tsv(os.path.join(C.OUT, "d2", "structures_selected.tsv"))}
    bad_letters = 0
    for r in C.read_tsv(os.path.join(C.OUT, "d3", "residues.tsv")):
        seq = sel[r["structure_id"]]["sequence"]
        bad_letters += r["resname"] not in C.STD or r["resname"] != seq[int(r["seed_pos"]) - 1]

    seeds = {}
    with gzip.open(os.path.join(C.D0, "seed_rows.tsv.gz"), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            x = dict(zip(hdr, line.rstrip("\n").split("\t")))
            seeds[x["row_id"]] = x
    seqcol = "ungapped"
    bad_trim = sum(seeds[m["row_id"]][seqcol].replace("-", "").replace(".", "").upper().replace("T", "U") != m["sequence"]
                   for m in C.read_tsv(os.path.join(C.OUT, "d1", "matches.tsv")))

    final = C.read_tsv(os.path.join(C.OUT, "d5", "final_pairs.tsv"))
    bad_pairs = sum(sel[p["a"]]["family"] != p["family"] or sel[p["b"]]["family"] != p["family"]
                    or sel[p["a"]]["species_taxon"] == sel[p["b"]]["species_taxon"] for p in final)

    # family composition of the final dataset
    names = family_names()
    fam = collections.defaultdict(lambda: dict(structures=set(), pairs=0))
    for p in final:
        fam[p["family"]]["pairs"] += 1
        fam[p["family"]]["structures"] |= {p["a"], p["b"]}
    comp = []
    for f, v in sorted(fam.items(), key=lambda kv: (-kv[1]["pairs"], kv[0])):
        L = [int(sel[s]["residues_with_coordinates"]) for s in v["structures"]]
        comp.append(dict(family=f, name=names.get(f, ""), structures=len(v["structures"]),
                         species=len({sel[s]["species_taxon"] for s in v["structures"]}), pairs=v["pairs"],
                         length_min=min(L), length_max=max(L)))
    C.write_tsv(f"{d}/family_composition.tsv", comp)

    s1 = json.load(open(os.path.join(C.OUT, "d1", "summary.json")))
    s2 = json.load(open(os.path.join(C.OUT, "d2", "summary.json")))
    s5 = json.load(open(os.path.join(C.OUT, "d5", "summary.json")))
    steps = [
        ("RNA chains in the Rfam 3D mapping (in the PDB, RNA)", s1["rna_chain_entries"], ""),
        ("seed sequences removed: ambiguous letters", s1["seed_rows_removed_iupac"], ""),
        ("chains removed: N or X in the PDB sequence", s1["chain_entries_removed_N_or_X"], ""),
        ("chain regions matching a seed sequence at 100% identity", s1["matches"], s1["families_with_matches"]),
        ("regions removed: modified nucleotide", s2["status"]["excluded: modified nucleotide"], ""),
        ("regions removed: no residue has coordinates", s2["status"]["excluded: no residue has coordinates"], ""),
        ("regions kept", s2["status"]["ok"], s2["ok_families"]),
        ("seed sequences with a 3D structure (one structure each)", s2["sequences"], s2["sequence_families"]),
        ("  of these with a species", s2["with_species"], ""),
        ("pairs of different species, same family", s2["pairs"], s2["pair_families"]),
        ("  structures in these pairs", s2["structures_in_pairs"], ""),
        ("pairs aligned by STAR3D", s5["with_alignment"], ""),
        ("pairs removed by F1 or F2", s5["filter_fail"] + s5["pairs"] - s5["with_alignment"], ""),
        ("final pairs", s5["final_pairs"], s5["final_families"]),
        ("  structures in the final pairs", s5["final_structures"], ""),
    ]
    C.write_tsv(f"{d}/step_counts.tsv", [dict(step=a, count=b, families=c) for a, b, c in steps])

    ok = all(int(r["atoms_only_rcsb"]) == 0 and int(r["atoms_only_staged"]) == 0 and int(r["residue_name_differences"]) == 0
             for r in cmp_rows)
    summ = dict(structures_checked_against_rcsb=len(cmp_rows), atoms_rcsb=sum(r["rcsb_atoms"] for r in cmp_rows),
                atoms_staged=sum(r["staged_atoms"] for r in cmp_rows), identical_atom_sets=ok,
                max_coordinate_difference=max(float(r["max_coordinate_difference"]) for r in cmp_rows),
                residues_not_ACGU_or_not_seed_letter=bad_letters, regions_not_equal_to_seed=bad_trim,
                final_pairs_wrong_family_or_same_species=bad_pairs, final_pairs=len(final), families=len(comp))
    C.write_json(f"{d}/summary.json", summ)
    print(summ)
    for r in comp:
        print(r)


if __name__ == "__main__":
    main()
