"""Shared paths and helpers for Rfam3DRealignment (dataset steps d0-d6, analysis steps a1-a5; see README.md)."""
import csv
import gzip
import io
import json
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INP = os.path.join(ROOT, "inputs")
OUT = os.path.join(ROOT, "outputs")
D0 = os.path.join(OUT, "d0")                         # Rfam 15.1 seed rows, Rfam PDB map + RCSB metadata (d0, 5 Dec 2026)
SEED = os.path.join(INP, "rfam", "Rfam.seed.gz")
RFAM_PDB = os.path.join(INP, "rfam", "Rfam.pdb.gz")
SEQRES = os.path.join(INP, "pdb", "pdb_seqres.txt.gz")
TAXDIR = os.path.join(INP, "taxonomy", "dump")
BLAST = os.path.join(ROOT, "tools", "blast", "bin")
ALN = os.path.join(OUT, "d5", "aln")                 # STAR3D alignments (.aln) and superposed coordinates (.aln.pdb)

STD = set("ACGU")
PDB_AMBIGUOUS = set("NX")
GAP = 0                                              # position 0 = gap in a matching
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}


def outdir(name):
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    return d


def read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    rows = list(rows)
    fields = fields or (list(rows[0]) if rows else [])
    with open(path, "wb") as raw:
        gz = path.endswith(".gz")             # fixed gzip header (no time stamp): reruns give identical bytes
        out = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) if gz else raw
        with io.TextIOWrapper(out, newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    return len(rows)


def read_json(path):
    with open(path) as f:
        return json.load(f)


def write_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=str)


# ---------------------------------------------------------------- atoms and spatial distances
BACKBONE = {"P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"}
PURINE, PYRIMIDINE = {"A", "G"}, {"C", "U"}
# Alternative spatial distance (config "distance" = "ring_centre"): centre of C1' and the rigid base-ring atoms.
RING = {"A": ("N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9"),
        "G": ("N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9"),
        "C": ("N1", "C2", "N3", "C4", "C5", "C6"),
        "U": ("N1", "C2", "N3", "C4", "C5", "C6")}


def centre_atoms(resname):
    return ("C1'",) + RING.get(resname, ())


def read_pdb_atoms(path):
    """{residue number: (residue name, {atom name: xyz})} from the ATOM/HETATM lines of a one-chain PDB file."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            res = out.setdefault(int(line[22:26]), (line[17:20].strip(), {}))
            res[1].setdefault(line[12:16].strip(), tuple(float(line[c:c + 8]) for c in (30, 38, 46)))
    return out


def read_atoms(pid):
    """All atoms from STAR3D's -p output: {"A"|"B": {residue number: (residue name, {atom name: xyz})}}."""
    path = os.path.join(ALN, f"{pid}.aln.pdb")
    out = {"A": {}, "B": {}}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("ATOM"):
            res = out[line[21]].setdefault(int(line[22:26]), (line[17:20].strip(), {}))
            res[1][line[12:16].strip()] = tuple(float(line[c:c + 8]) for c in (30, 38, 46))
    return out


def complete(res):
    """True if the residue has C1' and every rigid base-ring atom of its base."""
    name, xyz = res
    return name in RING and all(a in xyz for a in centre_atoms(name))


def ring_centre(res):
    """Mean position of C1' and the rigid base-ring atoms; None if any of them is missing."""
    if not complete(res):
        return None
    pts = [res[1][a] for a in centre_atoms(res[0])]
    return tuple(sum(p[k] for p in pts) / len(pts) for k in range(3))


def centre_dist(ra, rb):
    ca, cb = ring_centre(ra), ring_centre(rb)
    return None if ca is None or cb is None else math.dist(ca, cb)


# Alternative spatial distance (config "distance" = "beads"): five beads per nucleotide as in RNAJP (Li and Chen 2023):
# P, C4' and three base atoms (A, G: N9, C2, C6; C, U: N1, C2, C4). Beads correspond by position, so a purine and a
# pyrimidine are compared as N9-N1, C2-C2, C6-C4. Distance = mean over the beads present in both residues.
BEAD_BASE = {"A": ("N9", "C2", "C6"), "G": ("N9", "C2", "C6"), "C": ("N1", "C2", "C4"), "U": ("N1", "C2", "C4")}


def bead_names(resname):
    return ("P", "C4'") + BEAD_BASE.get(resname, (None, None, None))


def n_beads(res):
    return sum(a in res[1] for a in bead_names(res[0]) if a)


def common_beads(ra, rb):
    """(atom of a, atom of b) for every bead present in both residues."""
    return [(x, y) for x, y in zip(bead_names(ra[0]), bead_names(rb[0])) if x and y and x in ra[1] and y in rb[1]]


def bead_dist(ra, rb):
    pairs = common_beads(ra, rb)
    if not pairs:
        return None
    return sum(math.dist(ra[1][x], rb[1][y]) for x, y in pairs) / len(pairs)


def bead_centroid(res):
    pts = [res[1][a] for a in bead_names(res[0]) if a and a in res[1]]
    return tuple(sum(p[k] for p in pts) / len(pts) for k in range(3)) if pts else None


def without_coords(r, distance):
    """True if a residue row of a1/residues.tsv counts as a residue without coordinates for this distance."""
    return (r["has_coords"] != "yes" or (distance == "ring_centre" and r["complete"] != "yes")
            or (distance == "beads" and r.get("n_beads", "0") == "0"))


def spatial_dist(distance, ra, rb):
    if distance == "c1":
        return math.dist(ra[1]["C1'"], rb[1]["C1'"]) if "C1'" in ra[1] and "C1'" in rb[1] else None
    return {"beads": bead_dist, "ring_centre": centre_dist, "mean_atoms": mean_atom_dist}[distance](ra, rb)


# Default spatial distance (config "distance" = "mean_atoms", manuscript Section 2.2): mean Euclidean distance over all
# corresponding atom pairs of the two residues in the STAR3D superposition. Only the standard heavy atoms below are used
# (no hydrogens, no terminal OP3). Corresponding atoms have the same name: all sugar-phosphate atoms; base atoms only
# if both bases are purines or both are pyrimidines (for A-G, C-U the atoms present in both bases, e.g. the ring).
BASE_ATOMS = {"A": {"N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"},
              "G": {"N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4"},
              "C": {"N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"},
              "U": {"N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"}}


def heavy_atoms(resname):
    return BACKBONE | BASE_ATOMS.get(resname, set())


def corresponding_atoms(ra, rb):
    """Names of the corresponding heavy atoms present in both residues (see above)."""
    (na, xa), (nb, xb) = ra, rb
    same_class = (na in PURINE and nb in PURINE) or (na in PYRIMIDINE and nb in PYRIMIDINE)
    shared = set(xa) & set(xb) & heavy_atoms(na) & heavy_atoms(nb)
    return sorted(a for a in shared if a in BACKBONE or same_class)


def heavy_centroid(res):
    """Mean position of the residue's standard heavy atoms (used only to place the residue in the Fig 5 3D panel)."""
    pts = [xyz for a, xyz in res[1].items() if a in heavy_atoms(res[0])]
    return tuple(sum(p[k] for p in pts) / len(pts) for k in range(3)) if pts else None


def mean_atom_dist(ra, rb):
    names = corresponding_atoms(ra, rb)
    if not names:
        return None
    return sum(math.dist(ra[1][a], rb[1][a]) for a in names) / len(names)


def read_c1(pid):
    """C1' coordinates from STAR3D's -p output: model 1 = structure a (chain A), model 2 = structure b (chain B)."""
    path = os.path.join(ALN, f"{pid}.aln.pdb")
    xyz = {"A": {}, "B": {}}
    if not os.path.exists(path):
        return xyz
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "C1'":
            xyz[line[21]][int(line[22:26])] = tuple(float(line[c:c + 8]) for c in (30, 38, 46))
    return xyz
