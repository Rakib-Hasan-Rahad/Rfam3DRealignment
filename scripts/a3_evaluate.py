"""Step a3: evaluate the Rfam (S), STAR3D (T) and refined alignments on the analysed pairs.

Per alignment: residue-residue matchings; base pairs conserved (a base pair of A whose two residues are matched to
two residues of B that form a base pair; MC-Annotate, any class), of which canonical in both (cWW A-U / G-C / G-U) and
isosteric (same family and orientation, IDI <= 2.0); spatial distance of every residue-residue matching in STAR3D's
final superposition (recomputed from the coordinates, so new matchings made by gap filling are included): the distance
used by the run (config "distance", default the mean over corresponding atoms; *_dist_*), the centre distance (C1' + rigid
base-ring atoms; *_centre_*) and C1'-C1' (*_c1_*).
Residues without coordinates (as in a2_resolve.py): a base pair of A is left out of every comparison when Rfam, STAR3D or the refined
alignment matches one of its residues to such a residue of B; the counts with these base pairs are kept as
*_incl_no_coord.

Usage: python a3_evaluate.py [variant folder under outputs/a2/refined, default = main run]
Output: outputs/a3/evaluation[_variant].tsv (per pair) and .json (totals)
"""
import collections
import math
import os
import statistics
import sys

import common as C
import rdg_core as K

A1DIR = os.path.join(C.OUT, "a1")


def main():
    variant = sys.argv[1] if len(sys.argv) > 1 else ""
    d_ref = os.path.join(C.OUT, "a2", "refined", variant)
    cfg = C.read_json(os.path.join(d_ref, "stats.json"))["config"]
    ref = collections.defaultdict(set)
    for r in C.read_tsv(os.path.join(d_ref, "alignments.tsv.gz")):
        ref[r["pair_id"]].add((int(r["a_pos"]), int(r["b_pos"])))
    pairs = [p for p in C.read_tsv(os.path.join(A1DIR, "pairs.tsv")) if p["pair_id"] in ref]
    base, bp, canon = collections.defaultdict(dict), collections.defaultdict(dict), collections.defaultdict(set)
    nocoord = collections.defaultdict(set)
    for r in C.read_tsv(os.path.join(A1DIR, "residues.tsv.gz")):
        base[r["structure"]][int(r["pos"])] = r["base"]
        if C.without_coords(r, cfg["distance"]):
            nocoord[r["structure"]].add(int(r["pos"]))
    for r in C.read_tsv(os.path.join(A1DIR, "basepairs.tsv.gz")):
        if r["annotator"] == "MC-Annotate":
            s, i, k = r["structure"], int(r["i"]), int(r["k"])
            bp[s].setdefault(i, {})[k] = r["cls"]
            bp[s].setdefault(k, {})[i] = K.flip(r["cls"])
            if r["canonical"] == "yes":
                canon[s].add(frozenset((i, k)))
    idi = {}
    for r in C.read_tsv(os.path.join(C.ROOT, "inputs", "isostericity", "idi_within_family.tsv")):
        idi.setdefault(r["family"], {})[(r["bp"], r["other"])] = float(r["idi"])
    ST = collections.defaultdict(lambda: {"S": set(), "T": set()})
    for r in C.read_tsv(os.path.join(A1DIR, "matchings.tsv.gz")):
        if r["pair_id"] in ref and r["a_pos"] != "0" and r["b_pos"] != "0":
            m = (int(r["a_pos"]), int(r["b_pos"]))
            if r["in_S"] == "1":
                ST[r["pair_id"]]["S"].add(m)
            if r["in_T"] == "1":
                ST[r["pair_id"]]["T"].add(m)

    rows, tot, dists, cdists = [], collections.Counter(), collections.defaultdict(list), collections.defaultdict(list)
    udists = collections.defaultdict(list)
    for p in pairs:
        pid, A, B = p["pair_id"], p["a"], p["b"]
        xyz = C.read_c1(pid)
        atoms = C.read_atoms(pid)
        row = dict(pair_id=pid, family=p["family"], bp_A=sum(len(v) for v in bp[A].values()) // 2,
                   bp_B=sum(len(v) for v in bp[B].values()) // 2)
        kept = {}
        three = (("rfam", ST[pid]["S"]), ("star3d", ST[pid]["T"]), ("refined", ref[pid]))
        skipA = {i for _, M in three for i, j in M if j in nocoord[B]}   # A residues matched to B without coordinates
        row["bp_A_excluded_no_coord"] = sum(1 for i in bp[A] for k in bp[A][i] if i < k and (i in skipA or k in skipA))
        tot["bp_A_excluded_no_coord"] += row["bp_A_excluded_no_coord"]
        for name, M in three:
            f = dict(M)
            cons = can = isos = 0
            cons_all = 0
            kept[name] = {}
            for i in bp[A]:
                for k, cls in bp[A][i].items():
                    if i >= k or i not in f or k not in f:
                        continue
                    j, l = f[i], f[k]
                    if l in bp[B].get(j, {}):
                        cons_all += 1
                    if i in skipA or k in skipA:
                        continue
                    if l in bp[B].get(j, {}):
                        cons += 1
                        c = frozenset((i, k)) in canon[A] and frozenset((j, l)) in canon[B]
                        can += c
                        kept[name][(i, k)] = c
                        isos += K.iso(cls, base[A].get(i, "") + base[A].get(k, ""), bp[B][j][l],
                                      base[B].get(j, "") + base[B].get(l, ""), idi, 2.0)
            ds = [math.dist(xyz["A"][i], xyz["B"][j]) for i, j in M if i in xyz["A"] and j in xyz["B"]]
            dists[name] += ds
            cds = [v for v in (C.centre_dist(atoms["A"][i], atoms["B"][j]) for i, j in M
                               if i in atoms["A"] and j in atoms["B"]) if v is not None]
            cdists[name] += cds
            uds = [v for v in (C.spatial_dist(cfg["distance"], atoms["A"][i], atoms["B"][j]) for i, j in M
                               if i in atoms["A"] and j in atoms["B"]) if v is not None]
            udists[name] += uds
            row.update({f"{name}_matchings": len(M), f"{name}_bp_conserved": cons, f"{name}_canonical_conserved": can,
                        f"{name}_noncanonical_conserved": cons - can, f"{name}_isosteric_conserved": isos,
                        f"{name}_median_c1": round(statistics.median(ds), 3) if ds else "",
                        f"{name}_median_centre": round(statistics.median(cds), 3) if cds else "",
                        f"{name}_median_dist": round(statistics.median(uds), 3) if uds else "",
                        f"{name}_bp_conserved_incl_no_coord": cons_all})
            tot[f"{name}_bp_conserved_incl_no_coord"] += cons_all
            for k in ("matchings", "bp_conserved", "canonical_conserved", "noncanonical_conserved",
                      "isosteric_conserved"):
                tot[f"{name}_{k}"] += row[f"{name}_{k}"]
        # base pairs of A conserved by one of Rfam and STAR3D but not the other (canonical = in that alignment)
        for x, y in (("rfam", "star3d"), ("star3d", "rfam")):
            for q, c in kept[x].items():
                if q not in kept[y]:
                    tot[f"{x}_only_{'canonical' if c else 'noncanonical'}_conserved"] += 1
        for q, c in kept["rfam"].items():
            if q in kept["star3d"]:
                tot[f"both_{'canonical' if c and kept['star3d'][q] else 'noncanonical'}_conserved"] += 1
        tot["bp_A"] += row["bp_A"]
        tot["bp_B"] += row["bp_B"]
        rows.append(row)
    out = dict(tot)
    for name, ds in dists.items():
        ds.sort()
        out[f"{name}_c1_median"] = round(statistics.median(ds), 3)
        out[f"{name}_c1_mean"] = round(statistics.mean(ds), 3)
        out[f"{name}_c1_share_le_4A"] = round(sum(v <= 4.0 for v in ds) / len(ds), 4)
    for name, ds in cdists.items():
        ds.sort()
        out[f"{name}_centre_median"] = round(statistics.median(ds), 3)
        out[f"{name}_centre_mean"] = round(statistics.mean(ds), 3)
        out[f"{name}_centre_n"] = len(ds)
    for name, ds in udists.items():
        ds.sort()
        out[f"{name}_dist_median"] = round(statistics.median(ds), 3)
        out[f"{name}_dist_mean"] = round(statistics.mean(ds), 3)
        out[f"{name}_dist_n"] = len(ds)
    out["distance"] = cfg["distance"]
    out["pairs"] = len(rows)
    out["pairs_refined_conserves_more_bp_than_rfam"] = sum(r["refined_bp_conserved"] > r["rfam_bp_conserved"] for r in rows)
    out["pairs_refined_conserves_fewer_bp_than_rfam"] = sum(r["refined_bp_conserved"] < r["rfam_bp_conserved"] for r in rows)
    d = C.outdir("a3")
    tag = f"_{variant}" if variant else ""
    C.write_tsv(os.path.join(d, f"evaluation{tag}.tsv"), rows)
    C.write_json(os.path.join(d, f"evaluation{tag}.json"), out)
    for k in sorted(out):
        print(f"{k:45s} {out[k]}")


if __name__ == "__main__":
    main()
