"""Step d4: guided MC-Annotate file for STAR3D = original MC-Annotate output + appended Rfam canonical pairs.

For each staged structure: every base pair of its family's SS_cons -> positions in the structure's seed row; a pair is
added only if both residues have coordinates (are in the staged file; STAR3D ignores pairs with a residue it does not
have), this structure's bases form A-U, G-C or G-U, MC-Annotate lists no pair between the two residues, and neither
residue already has a cis Watson-Crick/Watson-Crick partner. MC-Annotate's own lines are never changed.
Inputs: outputs/d3/ (staged PDB files, residues, MC-Annotate output). Outputs (outputs/d4/): guided_mca/, added_pairs.tsv,
manifest.tsv
"""
import collections
import hashlib
import math
import os
import re

import common as C

PAIRS = {"<": ">", "(": ")", "[": "]", "{": "}"}
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
SAENGER = {"GC": "XIX", "CG": "XIX", "AU": "XX", "UA": "XX", "GU": "XXVIII", "UG": "XXVIII"}


def ss_pairs(ss):
    """WUSS string -> list of (col_i, col_j), 0-based, i < j."""
    stacks, out = collections.defaultdict(list), []
    close = {v: k for k, v in PAIRS.items()}
    for i, ch in enumerate(ss):
        if ch in PAIRS:
            stacks[ch].append(i)
        elif ch in close:
            out.append((stacks[close[ch]].pop(), i))
        elif ch.isalpha() and ch.isupper():
            stacks[ch].append(i)
        elif ch.isalpha() and ch.islower():
            out.append((stacks[ch.upper()].pop(), i))
    assert not any(stacks.values()), "unbalanced SS_cons"
    return out


def mca_pairs(text):
    """original .mca -> (set of unordered residue pairs, set of residues with a cis W/W partner)."""
    body = text.split("Base-pairs", 1)[1].split("\n", 1)[1] if "Base-pairs" in text else ""
    anyp, wwc = set(), set()
    for line in body.splitlines():
        if " : " not in line:
            continue
        left, info = line.strip().split(" : ", 1)
        m = re.match(r"^[A-Za-z](-?\d+)-[A-Za-z](-?\d+)$", left)
        if not m:
            continue
        a, b = int(m.group(1)), int(m.group(2))
        anyp.add(frozenset((a, b)))
        tok = info.split()
        if "cis" in info and len(tok) > 1 and "/" in tok[1]:
            e1, e2 = tok[1].split("/")[:2]
            if e1[:1] == "W" and e2[:1] == "W":
                wwc.update((a, b))
    return anyp, wwc


def c1(path):
    out = {}
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "C1'":
            out[int(line[22:26])] = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
    return out


def main():
    d = C.outdir("d4")
    os.makedirs(f"{d}/guided_mca", exist_ok=True)
    ss = {r["family"]: r["ss_cons"] for r in C.read_tsv(os.path.join(C.D0, "ss_cons.tsv"))}
    gapped = {(r["family"], r["row_id"]): r["gapped"] for r in C.read_tsv(os.path.join(C.D0, "seed_rows.tsv.gz"))}
    res = collections.defaultdict(dict)
    for r in C.read_tsv(os.path.join(C.OUT, "d3", "residues.tsv")):
        res[r["structure_id"]][int(r["seed_pos"])] = r["resname"]
    added_rows, manifest = [], []
    for s in C.read_tsv(os.path.join(C.OUT, "d2", "to_stage.tsv")):
        sid, fam = s["structure_id"], s["family"]
        g = gapped[(fam, s["row_id"])]
        assert len(g) == len(ss[fam]), (sid, "row and SS_cons differ in length")
        colpos, seedbase, pos = {}, {}, 0
        for col, ch in enumerate(g):
            if ch.isalpha():
                pos += 1
                colpos[col] = pos
                seedbase[pos] = ch.upper()
        orig_path = os.path.join(C.OUT, "d3", "mca", f"{sid.lower()}.mca")
        orig = open(orig_path).read()
        anyp, wwc = mca_pairs(orig)
        xyz = c1(os.path.join(C.OUT, "d3", "PDB", f"{sid.lower()}.pdb"))
        lines, counts = [], collections.Counter()
        for ci, cj in ss_pairs(ss[fam]):
            if ci not in colpos or cj not in colpos:
                counts["gap in this row"] += 1
                continue
            p, q = colpos[ci], colpos[cj]
            if p not in res[sid] or q not in res[sid]:
                counts["residue without coordinates"] += 1
                continue
            # base rule: the staged residue's base (always A/C/G/U, checked in d3)
            bases = "".join(res[sid][x] if res[sid][x] in "ACGU" else seedbase[x] for x in (p, q))
            if bases not in CANON:
                counts["not A-U/G-C/G-U in this structure"] += 1
                continue
            if frozenset((p, q)) in anyp:
                counts["MC-Annotate already has a pair here"] += 1
                continue
            if p in wwc or q in wwc:
                counts["a residue already has a cis W/W partner"] += 1
                continue
            counts["added"] += 1
            lines.append(f"A{p}-A{q} : {bases[0]}-{bases[1]} Ww/Ww pairing antiparallel cis {SAENGER[bases]} \n")
            dist = math.dist(xyz[p], xyz[q]) if p in xyz and q in xyz else ""
            added_rows.append(dict(structure_id=sid, family=fam, res_i=p, res_j=q, bases=bases,
                                   c1_c1_distance=round(dist, 2) if dist != "" else ""))
        guided = orig + "".join(lines)
        assert guided.startswith(orig)
        out_path = f"{d}/guided_mca/{sid.lower()}.mca"
        with open(out_path, "w") as f:
            f.write(guided)
        manifest.append(dict(structure_id=sid, family=fam, original_sha256=hashlib.sha256(orig.encode()).hexdigest(),
                             guided_sha256=hashlib.sha256(guided.encode()).hexdigest(), added_pairs=counts["added"],
                             **{k.replace(" ", "_").replace("/", "_"): v for k, v in counts.items() if k != "added"}))
    C.write_tsv(f"{d}/added_pairs.tsv", added_rows, ["structure_id", "family", "res_i", "res_j", "bases", "c1_c1_distance"])
    keys = sorted({k for m in manifest for k in m})
    first = ["structure_id", "family", "added_pairs", "original_sha256", "guided_sha256"]
    C.write_tsv(f"{d}/manifest.tsv", manifest, first + [k for k in keys if k not in first])
    n = collections.Counter(m["added_pairs"] > 0 for m in manifest)
    dists = sorted(r["c1_c1_distance"] for r in added_rows if r["c1_c1_distance"] != "")
    print(f"structures {len(manifest)}; with added pairs {n[True]}, without {n[False]}; added pairs {len(added_rows)}")
    if dists:
        print(f"C1'-C1' distance of added pairs: median {dists[len(dists) // 2]:.1f} A; "
              f"within 9-12 A (typical Watson-Crick) {sum(9 <= x <= 12 for x in dists)} of {len(dists)}")


if __name__ == "__main__":
    main()
