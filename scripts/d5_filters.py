"""Step d5b: pair filters F1 and F2 on the STAR3D alignments, over residues with coordinates.

F1 coverage = 2 x aligned residue pairs / (n_A + n_B) > 0.60, n = residues with coordinates (STAR3D's input).
F2 longest run of consecutive unaligned residues (over residues with coordinates, in either structure)
   <= 1.2 |n_A - n_B| + 5.
A pair without a STAR3D alignment, or with n_A + n_B = 0, fails both.
Inputs: outputs/d2/pairs.tsv, outputs/d3/residues.tsv, outputs/d5/aln/<pair>.aln. Outputs (outputs/d5/): pairs_filtered.tsv,
final_pairs.tsv, summary.json
"""
import collections
import os

import common as C

ALN = C.ALN


def read_aln(pid):
    path = os.path.join(ALN, f"{pid}.aln")
    if not os.path.exists(path) or "#Nucleotide mapping" not in open(path).read():
        return None
    m = []
    for line in open(path):
        if "<->" in line and not line.startswith("#"):
            x, y = line.strip().split("<->")
            m.append((int(x.split(":")[1]), int(y.split(":")[1])))
    return m


def main():
    d = C.outdir("d5")
    modelled = collections.defaultdict(set)
    for r in C.read_tsv(os.path.join(C.OUT, "d3", "residues.tsv")):
        modelled[r["structure_id"]].add(int(r["seed_pos"]))
    rows, checks = [], collections.Counter()
    for p in C.read_tsv(os.path.join(C.OUT, "d2", "pairs.tsv")):
        A, B = p["a"], p["b"]
        rr = read_aln(p["pair_id"])
        aligned = rr is not None
        rr = rr or []
        checks["aligned residue without coordinates"] += sum(a not in modelled[A] or b not in modelled[B] for a, b in rr)
        s = sorted(rr)
        checks["crossing matchings"] += any(s[t + 1][1] <= s[t][1] for t in range(len(s) - 1))
        na, nb = len(modelled[A]), len(modelled[B])
        cov = (2 * len(rr)) / (na + nb) if aligned and na + nb > 0 else 0.0
        gmax = 0
        for sid, mapped in ((A, {a for a, _ in rr}), (B, {b for _, b in rr})):
            run = 0
            for pos in sorted(modelled[sid]):
                run = 0 if pos in mapped else run + 1
                gmax = max(gmax, run)
        f1 = aligned and na + nb > 0 and cov > 0.60
        f2 = aligned and na + nb > 0 and gmax <= 1.2 * abs(na - nb) + 5
        rows.append(dict(p, n_a=na, n_b=nb, star3d_alignment="yes" if aligned else "no", aligned_pairs=len(rr),
                         coverage=f"{cov:.4f}", G_max=gmax, F1="pass" if f1 else "fail", F2="pass" if f2 else "fail",
                         both_filters="pass" if f1 and f2 else "fail"))
    C.write_tsv(f"{d}/pairs_filtered.tsv", rows)
    final = [r for r in rows if r["both_filters"] == "pass"]
    C.write_tsv(f"{d}/final_pairs.tsv", final)
    summ = dict(pairs=len(rows), with_alignment=sum(r["star3d_alignment"] == "yes" for r in rows),
                F1_fail=sum(r["F1"] == "fail" and r["star3d_alignment"] == "yes" for r in rows),
                F2_fail=sum(r["F2"] == "fail" and r["star3d_alignment"] == "yes" for r in rows),
                filter_fail=sum(r["both_filters"] == "fail" and r["star3d_alignment"] == "yes" for r in rows),
                final_pairs=len(final), final_structures=len({x for r in final for x in (r["a"], r["b"])}),
                final_families=len({r["family"] for r in final}), checks=checks)
    C.write_json(f"{d}/summary.json", summ)
    print(summ)


if __name__ == "__main__":
    main()
