"""Step a1: the matchings table, the single source for every later analysis step.

Inputs
  outputs/d0 seed rows; outputs/d2 pairs and structures; outputs/d3 staged structures, residues, MC-Annotate output;
  outputs/d5/aln guided STAR3D alignments with STAR3D's superposition (-p).
Definitions (manuscript Section 2.2): a matching is (A_i,B_j), (A_i,-) or (-,B_j); S = Rfam (seed columns),
  T = STAR3D; every residue of A and B occurs exactly once in S and once in T. A residue that is in the sequence but
  not in the model has no atoms, so STAR3D gives it a gap matching in T; it is otherwise treated like any residue.
Outputs (outputs/a1/)
  residues.tsv.gz   structure, pos, seed_letter, pdb_base, base (PDB base, else seed letter), has_coords, has_c1
                    (C1' atom present), complete (C1' and every rigid base-ring atom present), n_beads (0-5, beads of
                    the RNAJP five-bead model present: P, C4' and three base atoms)
  basepairs.tsv.gz  structure, annotator, i, k, cls (LW, oriented i->k), canonical
  matchings.tsv.gz  pair_id, a_pos, b_pos (0 = gap), in_S, in_T, kind (concordant / discordant), c1_dist (STAR3D frame),
                    atom_dist = mean distance over the corresponding heavy atoms present in both residues (default
                    spatial distance; common.corresponding_atoms), n_atoms = number of these atoms,
                    bead_dist / n_beads = five-bead alternative (common.bead_dist),
                    centre_dist = distance between the centres of C1' and the rigid base-ring atoms (alternative)
  pairs.tsv         one row per RNA pair (STAR3D alignment, F1/F2, residues not in the model, chains used as two
                    structures)
  checks.json       every consistency check with its result
Usage: python a1_matchings.py
"""
import collections
import math
import os

import common as C

ALN = C.ALN


def read_mca(path):
    out, on = {}, False
    for line in open(path):
        if line.startswith("Base-pairs"):
            on = True
            continue
        if not on or " : " not in line:
            continue
        left, info = line.strip().split(" : ", 1)
        a, b = left.split("-", 1)
        edges = next((t for t in info.split() if "/" in t), "")
        ct = "c" if " cis" in f" {info}" else ("t" if " trans" in f" {info}" else "")
        if not edges or not ct:
            continue
        e1, e2 = edges.split("/")[:2]
        if e1[:1] in "WHS" and e2[:1] in "WHS":
            i, k = int(a[1:]), int(b[1:])
            if (k, i) not in out and (i, k) not in out:
                out[(i, k)] = ct + e1[0] + e2[0]
    return out


def read_aln(pid):
    """STAR3D residue-residue matchings (a_pos, b_pos); None if STAR3D gave no alignment."""
    path = os.path.join(ALN, f"{pid}.aln")
    if not os.path.exists(path):
        return None
    m = []
    for line in open(path):
        if "<->" in line and not line.startswith("#"):
            x, y = line.strip().split("<->")
            m.append((int(x.split(":")[1]), int(y.split(":")[1])))
    return m


read_c1 = C.read_c1


def colinear(m):
    s = sorted(m)
    return all(s[t + 1][1] > s[t][1] for t in range(len(s) - 1))


def main():
    d = C.outdir("a1")
    seed = {(r["family"], r["row_id"]): r["gapped"] for r in C.read_tsv(os.path.join(C.D0, "seed_rows.tsv.gz"))}
    st = {s["structure_id"]: s for s in C.read_tsv(os.path.join(C.OUT, "d2", "to_stage.tsv"))}
    modelled = collections.defaultdict(dict)
    for r in C.read_tsv(os.path.join(C.OUT, "d3", "residues.tsv")):
        modelled[r["structure_id"]][int(r["seed_pos"])] = r["resname"]
    pairs = C.read_tsv(os.path.join(C.OUT, "d2", "pairs.tsv"))
    checks = collections.Counter()

    # residues (all positions of the seed sequence, with or without coordinates)
    has_c1 = collections.defaultdict(set)          # residues with a C1' atom in the staged file
    complete = collections.defaultdict(set)        # residues with C1' and every rigid base-ring atom
    beads = collections.defaultdict(dict)          # number of the five beads present
    for sid in st:
        for pos, res in C.read_pdb_atoms(os.path.join(C.OUT, "d3", "PDB", f"{sid.lower()}.pdb")).items():
            if "C1'" in res[1]:
                has_c1[sid].add(pos)
            if C.complete(res):
                complete[sid].add(pos)
            beads[sid][pos] = C.n_beads(res)
    letters, base, res_rows = {}, {}, []
    for sid, s in st.items():
        seq = [ch.upper() for ch in seed[(s["family"], s["row_id"])] if ch.isalpha()]
        letters[sid] = seq
        for p, ch in enumerate(seq, 1):
            pdbb = modelled[sid].get(p, "")
            b = pdbb if pdbb in ("A", "C", "G", "U") else ch      # PDB base; seed letter for a residue without coordinates
            base[(sid, p)] = b
            res_rows.append(dict(structure=sid, pos=p, seed_letter=ch, pdb_base=pdbb, base=b,
                                 has_coords="yes" if p in modelled[sid] else "no",
                                 has_c1="yes" if p in has_c1[sid] else "no",
                                 complete="yes" if p in complete[sid] else "no",
                                 n_beads=beads[sid].get(p, 0)))
        checks["staged residues outside the seed sequence"] += sum(p > len(seq) for p in modelled[sid])
    C.write_tsv(os.path.join(d, "residues.tsv.gz"), res_rows)
    checks["residues with coordinates but no C1' atom"] = sum(r["has_coords"] == "yes" and r["has_c1"] == "no"
                                                            for r in res_rows)
    checks["residues with coordinates but without C1' or a complete base ring"] = sum(
        r["has_coords"] == "yes" and r["complete"] == "no" for r in res_rows)

    # base pairs (MC-Annotate) on the staged files (numbering = seed position)
    bp_rows = []
    for sid in st:
        for an, ann in (("MC-Annotate", read_mca(os.path.join(C.OUT, "d3", "mca", f"{sid.lower()}.mca"))),):
            for (i, k), c in sorted(ann.items()):
                can = c == "cWW" and base[(sid, i)] + base[(sid, k)] in C.CANON
                bp_rows.append(dict(structure=sid, annotator=an, i=i, k=k, cls=c, canonical="yes" if can else "no"))
                checks["base pair on a residue without coordinates"] += (i not in modelled[sid]) + (k not in modelled[sid])
    C.write_tsv(os.path.join(d, "basepairs.tsv.gz"), bp_rows)

    # chains used as two structures
    chain_sids = collections.defaultdict(set)
    for sid, s in st.items():
        chain_sids[(s["pdb_id"].lower(), s["chain"])].add(sid)
    twice = {sid for v in chain_sids.values() if len(v) > 1 for sid in v}

    m_rows, p_rows = [], []
    for p in pairs:
        pid, A, B = p["pair_id"], p["a"], p["b"]
        ga, gb = seed[(p["family"], st[A]["row_id"])], seed[(p["family"], st[B]["row_id"])]
        La, Lb = len(letters[A]), len(letters[B])
        # S: seed columns
        S, i, j = set(), 0, 0
        for x, y in zip(ga, gb):
            xa, yb = x.isalpha(), y.isalpha()
            i += xa
            j += yb
            if xa and yb:
                S.add((i, j))
            elif xa:
                S.add((i, C.GAP))
            elif yb:
                S.add((C.GAP, j))
        # T: STAR3D residue-residue lines; every other residue is a gap matching
        rr = read_aln(pid)
        aligned = rr is not None
        rr = rr or []
        T = set(rr)
        T |= {(a, C.GAP) for a in set(range(1, La + 1)) - {a for a, _ in rr}}
        T |= {(C.GAP, b) for b in set(range(1, Lb + 1)) - {b for _, b in rr}}
        # checks: every residue once in S and once in T; residue-residue parts one-to-one and colinear
        for name, X in (("S", S), ("T", T)):
            ca = collections.Counter(a for a, _ in X if a)
            cb = collections.Counter(b for _, b in X if b)
            checks[f"{name}: residue of A not exactly once"] += sum(ca[a] != 1 for a in range(1, La + 1)) + (set(ca) - set(range(1, La + 1)) != set())
            checks[f"{name}: residue of B not exactly once"] += sum(cb[b] != 1 for b in range(1, Lb + 1)) + (set(cb) - set(range(1, Lb + 1)) != set())
            checks[f"{name}: crossing residue-residue matchings"] += not colinear([m for m in X if m[0] and m[1]])
        checks["T: residue-residue matching on a residue without coordinates"] += sum(
            a not in modelled[A] or b not in modelled[B] for a, b in rr)
        xyz = read_c1(pid)
        atoms = C.read_atoms(pid)
        for a, b in sorted(S | T):
            dist, adist, nat, cdist, bdist, nb = "", "", "", "", "", ""
            if a and b and a in xyz["A"] and b in xyz["B"]:
                dist = f"{math.dist(xyz['A'][a], xyz['B'][b]):.3f}"
            if a and b and a in atoms["A"] and b in atoms["B"]:
                v = C.mean_atom_dist(atoms["A"][a], atoms["B"][b])
                if v is not None:
                    adist = f"{v:.3f}"
                    nat = len(C.corresponding_atoms(atoms["A"][a], atoms["B"][b]))
                v = C.centre_dist(atoms["A"][a], atoms["B"][b])
                if v is not None:
                    cdist = f"{v:.3f}"
                v = C.bead_dist(atoms["A"][a], atoms["B"][b])
                if v is not None:
                    bdist = f"{v:.3f}"
                    nb = len(C.common_beads(atoms["A"][a], atoms["B"][b]))
            m_rows.append(dict(pair_id=pid, a_pos=a, b_pos=b, in_S=int((a, b) in S), in_T=int((a, b) in T),
                               kind="concordant" if (a, b) in S and (a, b) in T else "discordant", c1_dist=dist,
                               bead_dist=bdist, n_beads=nb, centre_dist=cdist, atom_dist=adist, n_atoms=nat))
        # pair filters F1/F2 (as in d5_filters.py): over residues with coordinates (STAR3D input)
        na, nb = len(modelled[A]), len(modelled[B])
        cov = (2 * len(rr)) / (na + nb) if aligned else 0.0
        gmax = 0
        for sid, mapped in ((A, {a for a, _ in rr}), (B, {b for _, b in rr})):
            run = 0
            for pos in sorted(modelled[sid]):
                run = 0 if pos in mapped else run + 1
                gmax = max(gmax, run)
        f1 = aligned and cov > 0.60
        f2 = aligned and gmax <= 1.2 * abs(na - nb) + 5
        p_rows.append(dict(
            pair_id=pid, family=p["family"], a=A, b=B, a_chain=p["a_pdb_chain"], b_chain=p["b_pdb_chain"],
            La=La, Lb=Lb, a_no_coords=La - na, b_no_coords=Lb - nb, star3d_alignment="yes" if aligned else "no",
            coverage=f"{cov:.4f}", G_max=gmax, F1="pass" if f1 else "fail", F2="pass" if f2 else "fail",
            both_filters="pass" if f1 and f2 else "fail",
            chain_used_twice=";".join(x for x in (A, B) if x in twice)))
    C.write_tsv(os.path.join(d, "matchings.tsv.gz"), m_rows)
    C.write_tsv(os.path.join(d, "pairs.tsv"), p_rows)

    # agreement with the dataset step d5 (same filter outcome)
    d5f = {r["pair_id"]: r["both_filters"] for r in C.read_tsv(os.path.join(C.OUT, "d5", "pairs_filtered.tsv"))}
    for p in p_rows:
        checks["filter outcome differs from d5_filters"] += p["both_filters"] != d5f[p["pair_id"]]
        checks["pairs missing -p superposition"] += p["star3d_alignment"] == "yes" and not os.path.exists(
            os.path.join(ALN, f"{p['pair_id']}.aln.pdb"))
    checks["T residue-residue matchings without a C1' distance"] = sum(
        1 for r in m_rows if r["in_T"] and r["a_pos"] and r["b_pos"] and not r["c1_dist"])
    checks["T residue-residue matchings without a centre distance"] = sum(
        1 for r in m_rows if r["in_T"] and r["a_pos"] and r["b_pos"] and not r["centre_dist"])
    checks["T residue-residue matchings without a bead distance"] = sum(
        1 for r in m_rows if r["in_T"] and r["a_pos"] and r["b_pos"] and not r["bead_dist"])
    checks["residue-residue matchings with a bead distance over fewer than 5 beads"] = sum(
        1 for r in m_rows if r["bead_dist"] and r["n_beads"] != 5)
    summary = dict(pairs=len(p_rows), pairs_with_alignment=sum(p["star3d_alignment"] == "yes" for p in p_rows),
                   pairs_passing_filters=sum(p["both_filters"] == "pass" for p in p_rows),
                   pairs_with_residues_without_coords=sum(p["a_no_coords"] + p["b_no_coords"] > 0 for p in p_rows),
                   pairs_with_chain_used_twice=sum(bool(p["chain_used_twice"]) for p in p_rows),
                   matchings=len(m_rows), checks=dict(checks))
    C.write_json(os.path.join(d, "checks.json"), summary)
    print(summary)


if __name__ == "__main__":
    main()
