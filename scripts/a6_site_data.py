"""Step a6: data files of the project website (site/data/), from the pipeline outputs. Nothing is recomputed: every value
is copied from outputs/ and dataset/, except the 3D superposition, which is re-expressed as one rigid transform per
structure (see below) so that the website can show STAR3D's superposition with the dataset's own structure files.

Inputs : dataset/ (structures.tsv, pairs.tsv, structures/*.pdb), outputs/a1 (matchings, residues, base pairs),
         outputs/a2 (rdgs.tsv, selections.tsv, refined alignments, summary.tsv), outputs/a3/evaluation.json,
         outputs/d3/residues.tsv (PDB author numbers), outputs/d5/aln/<pair>.aln.pdb (STAR3D superposition, -p)
Outputs: site/data/index.json (headline numbers, families, structures, pairs)
         site/data/pairs/<pair_id>.json (alignments, RDGs with their evidence, base pairs, superposition)
Superposition: STAR3D writes both structures of a pair in a common frame (model 1 = structure a, model 2 = b). For
         each structure the rigid transform x' = R x + t from the dataset file to that frame is fitted by least squares
         over all atoms; the script stops if any atom is off by more than 0.01 A (the files have 3 decimals).
Usage  : python scripts/a6_site_data.py
"""
import collections
import json
import os

import common as C

SITE = os.path.join(C.ROOT, "site", "data")
DS = os.path.join(C.ROOT, "dataset")


def pairs_xy(M, La, Lb):
    """Alignment columns [i, j] (0 = gap) from a set of residue-residue matchings, gaps placed as in the text files."""
    cols, i, j = [], 1, 1
    for p, q in sorted(m for m in M if m[0] and m[1]) + [(La + 1, Lb + 1)]:
        while i < p:
            cols.append([i, 0]); i += 1
        while j < q:
            cols.append([0, j]); j += 1
        if p <= La:
            cols.append([p, q])
        i, j = p + 1, q + 1
    return cols


def atoms(lines, chain=None):
    out = {}
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")) and (chain is None or ln[21] == chain):
            out[(int(ln[22:26]), ln[12:16].strip())] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
    return out


def solve4(M, v):
    """Solve the 4x4 system M x = v (Gaussian elimination with partial pivoting)."""
    a = [row[:] + [v[k]] for k, row in enumerate(M)]
    for c in range(4):
        p = max(range(c, 4), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        for r in range(4):
            if r != c:
                f = a[r][c] / a[c][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[r][4] / a[r][r] for r in range(4)]


def fit(src, dst):
    """Least-squares affine fit dst = R src + t over common atoms; returns 12 numbers (R row-major, t) and max error."""
    keys = sorted(set(src) & set(dst))
    X = [list(src[k]) + [1.0] for k in keys]
    M = [[sum(x[a] * x[b] for x in X) for b in range(4)] for a in range(4)]
    rows = []
    for c in range(3):
        rows.append(solve4(M, [sum(x[a] * dst[k][c] for x, k in zip(X, keys)) for a in range(4)]))
    R = [r[:3] for r in rows]
    t = [r[3] for r in rows]
    err = max(max(abs(sum(R[c][d] * src[k][d] for d in range(3)) + t[c] - dst[k][c]) for c in range(3)) for k in keys)
    return [round(v, 6) for row in R for v in row] + [round(v, 4) for v in t], err, len(keys)


def main():
    os.makedirs(os.path.join(SITE, "pairs"), exist_ok=True)
    st = {r["structure_id"]: r for r in C.read_tsv(os.path.join(DS, "structures.tsv"))}
    allpairs = C.read_tsv(os.path.join(DS, "pairs.tsv"))
    final = [p for p in allpairs if p["in_final_dataset"] == "yes"]
    a1p = {p["pair_id"]: p for p in C.read_tsv(os.path.join(C.OUT, "a1", "pairs.tsv"))}
    summ = {r["pair_id"]: r for r in C.read_tsv(os.path.join(C.OUT, "a2", "refined", "summary.tsv"))}
    auth = collections.defaultdict(dict)
    for r in C.read_tsv(os.path.join(C.OUT, "d3", "residues.tsv")):
        auth[r["structure_id"]][int(r["seed_pos"])] = r["auth"]
    base, nocoord = collections.defaultdict(dict), collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(C.OUT, "a1", "residues.tsv.gz")):
        base[r["structure"]][int(r["pos"])] = r["base"]
        if r["has_coords"] != "yes":
            nocoord[r["structure"]].append(int(r["pos"]))
    bps = collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(C.OUT, "a1", "basepairs.tsv.gz")):
        if r["annotator"] == "MC-Annotate":
            bps[r["structure"]].append([int(r["i"]), int(r["k"]), r["cls"], 1 if r["canonical"] == "yes" else 0])
    S, T, dist = collections.defaultdict(set), collections.defaultdict(set), {}
    for r in C.read_tsv(os.path.join(C.OUT, "a1", "matchings.tsv.gz")):
        m = (int(r["a_pos"]), int(r["b_pos"]))
        if r["in_S"] == "1":
            S[r["pair_id"]].add(m)
        if r["in_T"] == "1":
            T[r["pair_id"]].add(m)
        if r["atom_dist"]:
            dist[(r["pair_id"], m)] = float(r["atom_dist"])
    REF = collections.defaultdict(set)
    for r in C.read_tsv(os.path.join(C.OUT, "a2", "refined", "alignments.tsv.gz")):
        REF[r["pair_id"]].add((int(r["a_pos"]), int(r["b_pos"])))
    rdgs = collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(C.OUT, "a2", "rdg", "rdgs.tsv")):
        rdgs[r["pair_id"]].append(r)
    sel = collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(C.OUT, "a2", "rdg", "selections.tsv")):
        sel[r["pair_id"]].append(r)

    def mt(txt):
        return [int(x) for x in txt.split("|")] if txt else None

    def ch(txt):
        return [[int(v) for v in x.strip("()").split(",")] for x in txt.split("|")] if txt else None

    index_pairs, worst = [], 0.0
    for p in final:
        pid, a, b = p["pair_id"], p["structure_a"], p["structure_b"]
        q, s = a1p[pid], summ[pid]
        La, Lb = int(q["La"]), int(q["Lb"])
        assert La == int(st[a]["length"]) and Lb == int(st[b]["length"])
        blocks = open(os.path.join(C.ALN, f"{pid}.aln.pdb")).read().split("ENDMDL")
        tf = {}
        for key, sid, blk in (("a", a, blocks[0]), ("b", b, blocks[1])):
            src = atoms(open(os.path.join(DS, "structures", f"{sid}.pdb")))
            dst = atoms(blk.splitlines())
            tf[key], err, n = fit(src, dst)
            assert n == len(src) == len(dst) and err < 0.01, (pid, key, err, n, len(src), len(dst))
            worst = max(worst, err)
        rd = []
        for r in rdgs[pid]:
            rd.append(dict(s=r["shared"], t=r["type"], mS=mt(r["m_S"]), mT=mt(r["m_T"]),
                           dS=float(r["d_S"]) if r["d_S"] else None, dT=float(r["d_T"]) if r["d_T"] else None,
                           vS=int(r["votes_S"]), vT=int(r["votes_T"]), rule=r["rule"], out=r["outcome"],
                           w=mt(r["winner"]), inRef=r["winner_in_refined"]))
        sl = []
        for r in sel[pid]:
            parts = r["base_pair"].split(" with partner ")
            sl.append(dict(rdg=parts[0].replace("RDG ", ""), partner=parts[1] if len(parts) > 1 else "",
                           tier=r["tier"], o=ch(r["chosen"]), iso=r["chosen_isosteric"] == "yes",
                           d=float(r["distance"]) if r["distance"] else None))
        rows = {"rfam": pairs_xy(S[pid], La, Lb), "star3d": pairs_xy(T[pid], La, Lb), "refined": pairs_xy(REF[pid], La, Lb)}
        dd = {f"{i}|{j}": dist[(pid, (i, j))] for i, j in S[pid] | T[pid] | REF[pid] if (pid, (i, j)) in dist}
        doc = dict(id=pid, family=p["family"], familyName=st[a]["family_name"],
                   a=dict(id=a, pdb=st[a]["pdb_id"], chain=st[a]["chain"], species=st[a]["species"], len=La,
                          seq="".join(base[a][i] for i in range(1, La + 1)), auth=[auth[a].get(i, "") for i in range(1, La + 1)],
                          noCoord=nocoord[a], bp=bps[a]),
                   b=dict(id=b, pdb=st[b]["pdb_id"], chain=st[b]["chain"], species=st[b]["species"], len=Lb,
                          seq="".join(base[b][j] for j in range(1, Lb + 1)), auth=[auth[b].get(j, "") for j in range(1, Lb + 1)],
                          noCoord=nocoord[b], bp=bps[b]),
                   coverage=float(p["coverage"]), aln=rows, dist=dd, rdgs=rd, sel=sl, tf=tf,
                   summary={k: s[k] for k in ("rdgs", "rfam", "star3d", "unresolved", "no_coordinates", "refined_matchings",
                                              "rfam_matchings", "refined_not_in_rfam", "rfam_not_in_refined")})
        with open(os.path.join(SITE, "pairs", f"{pid}.json"), "w") as f:
            json.dump(doc, f, separators=(",", ":"))
        index_pairs.append(dict(id=pid, family=p["family"], a=a, b=b, pa=f"{st[a]['pdb_id']}_{st[a]['chain']}",
                                pb=f"{st[b]['pdb_id']}_{st[b]['chain']}", La=La, Lb=Lb, cov=float(p["coverage"]),
                                rdgs=int(s["rdgs"]), rfam=int(s["rfam"]), star3d=int(s["star3d"]),
                                unres=int(s["unresolved"]), nocoord=int(s["no_coordinates"]),
                                changed=int(s["refined_not_in_rfam"])))
    fams = collections.OrderedDict()
    for p in sorted(final, key=lambda x: x["family"]):
        f = fams.setdefault(p["family"], dict(family=p["family"], name=st[p["structure_a"]]["family_name"], pairs=0,
                                              structures=set()))
        f["pairs"] += 1
        f["structures"] |= {p["structure_a"], p["structure_b"]}
    fam_rows = sorted(({**f, "structures": len(f["structures"])} for f in fams.values()), key=lambda f: -f["pairs"])
    stats = C.read_json(os.path.join(C.OUT, "a2", "refined", "stats.json"))
    ev = C.read_json(os.path.join(C.OUT, "a3", "evaluation.json"))
    vals = C.read_json(os.path.join(C.OUT, "tables", "values.json"))
    t2 = vals["T2"][0]
    head = dict(families=len(fam_rows), structures=len(st), candidatePairs=len(allpairs), pairs=len(final),
                pdbEntries=len({r["pdb_id"] for r in st.values()}),
                matchings=dict(rfam=t2["Rfam |S|"], star3d=t2["STAR3D |T|"], shared=t2["shared |C|"],
                               rfamOnly=t2["Rfam only"], star3dOnly=t2["STAR3D only"], jaccard=t2["Jaccard"]),
                rdgs=stats["rdgs"], rdgOutcomes=stats["by_type_and_outcome"], cutoff=stats["p95"],
                bpA=ev["bp_A"], bpConserved=dict(rfam=ev["rfam_bp_conserved"], star3d=ev["star3d_bp_conserved"],
                                                  refined=ev["refined_bp_conserved"]),
                bpCanonical={k: ev[f"{k}_canonical_conserved"] for k in ("rfam", "star3d", "refined")},
                bpNoncanonical={k: ev[f"{k}_noncanonical_conserved"] for k in ("rfam", "star3d", "refined")},
                residueMatchings={k: ev[f"{k}_matchings"] for k in ("rfam", "star3d", "refined")},
                medianDistance={k: ev[f"{k}_dist_median"] for k in ("rfam", "star3d", "refined")},
                pairsMoreBp=ev["pairs_refined_conserves_more_bp_than_rfam"],
                pairsFewerBp=ev["pairs_refined_conserves_fewer_bp_than_rfam"],
                refinedMatchings=stats["refined_matchings"], pairsChanged=stats["pairs_changed"],
                refinedNotInRfam=stats["refined_not_in_rfam"])
    structs = [dict(id=k, family=v["family"], pdb=v["pdb_id"], chain=v["chain"], len=int(v["length"]),
                    species=v["species"], method=v["method"], resolution=v["resolution"]) for k, v in sorted(st.items())]
    with open(os.path.join(SITE, "index.json"), "w") as f:
        json.dump(dict(headline=head, families=fam_rows, structures=structs, pairs=index_pairs), f, separators=(",", ":"))
    print(f"wrote {len(index_pairs)} pair files; largest superposition fit error {worst:.4f} A")


if __name__ == "__main__":
    main()
