"""Step a4: result tables for the manuscript (all values computed from outputs/a1, a2, a3; nothing typed by hand).

T2  alignment comparison: matchings in Rfam (S), STAR3D (T), shared (C), Jaccard = |C| / |S u T|
T3  discordant matchings by Rfam consensus structure (loop region or helix) and by the base pairs of their residues
T4  RDGs by type and outcome
T5  spatial proximity of the two competing matchings of an RDG
T6  base-pair conservation of the Rfam, STAR3D and refined alignments
T7  base-pair conservation per family
T8  refinement summary
Definitions
  matching in a loop region: none of its residues sits at a column that is base-paired in the family's SS_cons;
  residue with a noncanonical base pair: MC-Annotate lists at least one base pair of the residue that is not a
  cis Watson-Crick A-U, G-C or G-U pair (canonical = column 'canonical' of outputs/a1/basepairs).
Outputs (outputs/tables/): T2..T8 as .tsv, tables.md, values.json
"""
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from a2_resolve import colpos, ss_pairs  # noqa: E402

A1, A2, A3 = (os.path.join(C.OUT, x) for x in ("a1", "a2", "a3"))


def pct(a, b):
    return f"{100 * a / b:.1f}" if b else "–"


def f(n):
    return f"{n:,}" if isinstance(n, int) else n


def md_table(rows, head):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(f(r[h])) for h in head) + " |" for r in rows]
    return "\n".join(out)


def main():
    ev = {r["pair_id"]: r for r in C.read_tsv(os.path.join(A3, "evaluation.tsv"))}
    pairs = {p["pair_id"]: p for p in C.read_tsv(os.path.join(A1, "pairs.tsv")) if p["pair_id"] in ev}
    structs = {s for p in pairs.values() for s in (p["a"], p["b"])}
    stats = json.load(open(os.path.join(A2, "refined", "stats.json")))
    evj = json.load(open(os.path.join(A3, "evaluation.json")))
    V = {}

    # residue context: SS_cons paired column? base pairs (canonical / noncanonical)?
    seed = {(r["family"], r["row_id"]): r["gapped"] for r in C.read_tsv(os.path.join(C.D0, "seed_rows.tsv.gz"))}
    ss = {r["family"]: r["ss_cons"] for r in C.read_tsv(os.path.join(C.D0, "ss_cons.tsv"))}
    st = {s["structure_id"]: s for s in C.read_tsv(os.path.join(C.OUT, "d2", "to_stage.tsv"))}
    helix = collections.defaultdict(set)          # structure -> positions at SS_cons-paired columns
    for s in structs:
        fam = st[s]["family"]
        cols = {c for pr in ss_pairs(ss[fam]) for c in pr}
        cp = colpos(seed[(fam, st[s]["row_id"])])
        helix[s] = {pos for col, pos in cp.items() if col in cols}
    nonc, canon = collections.defaultdict(set), collections.defaultdict(set)
    for r in C.read_tsv(os.path.join(A1, "basepairs.tsv.gz")):
        if r["structure"] in structs:
            tgt = canon if r["canonical"] == "yes" else nonc
            tgt[r["structure"]].update((int(r["i"]), int(r["k"])))

    # T2 / T3: matchings of the final pairs
    k = collections.Counter()
    ctx = collections.Counter()
    for r in C.read_tsv(os.path.join(A1, "matchings.tsv.gz")):
        p = pairs.get(r["pair_id"])
        if p is None:
            continue
        a, b = int(r["a_pos"]), int(r["b_pos"])
        inS, inT, rr = r["in_S"] == "1", r["in_T"] == "1", a != 0 and b != 0
        k[("S", rr)] += inS
        k[("T", rr)] += inT
        k[("C", rr)] += inS and inT
        if inS == inT:
            continue
        src = "Rfam only" if inS else "STAR3D only"
        res = [(p["a"], a)] * (a != 0) + [(p["b"], b)] * (b != 0)
        loop = not any(i in helix[s] for s, i in res)
        bpk = ("noncanonical" if any(i in nonc[s] for s, i in res) else
               "canonical only" if any(i in canon[s] for s, i in res) else "no base pair")
        for key in (src, "all"):
            ctx[(key, "n")] += 1
            ctx[(key, "loop")] += loop
            if loop:
                ctx[(key, "loop", bpk)] += 1
            else:
                ctx[(key, "helix", bpk)] += 1
    t2 = []
    for lab, rrs in (("all matchings", (True, False)), ("residue–residue matchings", (True,))):
        nS, nT, nC = (sum(k[(x, q)] for q in rrs) for x in "STC")
        t2.append({"matchings": lab, "Rfam |S|": nS, "STAR3D |T|": nT, "shared |C|": nC, "Rfam only": nS - nC,
                   "STAR3D only": nT - nC, "Jaccard": f"{nC / (nS + nT - nC):.3f}"})
    V["T2"] = t2
    t3 = []
    for key in ("all", "Rfam only", "STAR3D only"):
        n, lp = ctx[(key, "n")], ctx[(key, "loop")]
        row = {"discordant matchings": key, "n": n, "in loop regions": lp, "% in loop": pct(lp, n)}
        for bk in ("noncanonical", "canonical only", "no base pair"):
            row[f"loop: {bk}"] = ctx[(key, "loop", bk)]
            row[f"loop: % {bk}"] = pct(ctx[(key, "loop", bk)], lp)
        t3.append(row)
    V["T3"] = t3

    # T4: RDGs by type and outcome
    bt = stats["by_type_and_outcome"]
    t4 = []
    for typ in ("paired ungapped", "paired gapped", "unpaired ungapped", "unpaired gapped"):
        row = {"RDG type": typ}
        for o in ("Rfam", "STAR3D", "unresolved", "no coordinates"):
            row[o] = bt.get(f"{typ} | {o}", 0)
        row["total"] = sum(row[o] for o in ("Rfam", "STAR3D", "unresolved", "no coordinates"))
        res = row["Rfam"] + row["STAR3D"]
        row["% STAR3D of resolved"] = pct(row["STAR3D"], res)
        t4.append(row)
    tot = {"RDG type": "all"}
    for o in ("Rfam", "STAR3D", "unresolved", "no coordinates", "total"):
        tot[o] = sum(r[o] for r in t4)
    tot["% STAR3D of resolved"] = pct(tot["STAR3D"], tot["Rfam"] + tot["STAR3D"])
    t4.append(tot)
    V["T4"] = t4

    # T5: spatial proximity of the two matchings of an RDG
    rdgs = [r for r in C.read_tsv(os.path.join(A2, "rdg", "rdgs.tsv")) if r["pair_id"] in ev]
    c = stats["p95"]
    t5 = []
    for lab, sel in (("ungapped RDGs (both matchings residue–residue)", lambda r: r["type"].endswith("ungapped")),
                     ("  paired ungapped", lambda r: r["type"] == "paired ungapped"),
                     ("  unpaired ungapped", lambda r: r["type"] == "unpaired ungapped")):
        both = [(float(r["d_S"]), float(r["d_T"])) for r in rdgs if sel(r) and r["d_S"] and r["d_T"]]
        n = len(both)
        tc = sum(t < s for s, t in both)
        sc = sum(s < t for s, t in both)
        med = lambda v: sorted(v)[len(v) // 2] if v else 0  # noqa: E731
        t5.append({"RDGs": lab, "n": n, "STAR3D closer": tc, "% STAR3D closer": pct(tc, n), "Rfam closer": sc,
                   "% Rfam closer": pct(sc, n), "median Rfam (Å)": f"{med([s for s, _ in both]):.2f}",
                   "median STAR3D (Å)": f"{med([t for _, t in both]):.2f}"})
    gap = [r for r in rdgs if r["type"].endswith(" gapped") and r["outcome"] != "no coordinates"]
    for lab, side in (("gapped RDGs, residue–residue matching from Rfam", "S"),
                      ("gapped RDGs, residue–residue matching from STAR3D", "T")):
        ds = [float(r[f"d_{side}"]) for r in gap if r[f"d_{side}"]]
        n, le = len(ds), sum(d < c for d in ds)
        t5.append({"RDGs": lab, "n": n, "STAR3D closer": "", "% STAR3D closer": "", "Rfam closer": "",
                   "% Rfam closer": "", "median Rfam (Å)": f"{sorted(ds)[n // 2]:.2f}" if side == "S" and n else "",
                   "median STAR3D (Å)": f"{sorted(ds)[n // 2]:.2f}" if side == "T" and n else "",
                   })
        t5[-1]["< c"] = f"{le:,} ({pct(le, n)}%)"
    for r in t5:
        r.setdefault("< c", "")
    V["T5"] = t5
    V["c"] = c

    # T6: base-pair conservation
    t6 = []
    for lab, pre in (("Rfam", "rfam"), ("STAR3D", "star3d"), ("refined", "refined")):
        t6.append({"alignment": lab, "residue–residue matchings": evj[f"{pre}_matchings"],
                   "base pairs conserved": evj[f"{pre}_bp_conserved"],
                   "canonical": evj[f"{pre}_canonical_conserved"], "noncanonical": evj[f"{pre}_noncanonical_conserved"],
                   "isosteric": evj[f"{pre}_isosteric_conserved"],
                   "% of base pairs of A": pct(evj[f"{pre}_bp_conserved"], evj["bp_A"]),
                   "median distance (Å)": evj[f"{pre}_dist_median"]})
    V["T6"] = t6
    V["T6_one_side"] = {
        "canonical": {"both": evj["both_canonical_conserved"], "Rfam only": evj["rfam_only_canonical_conserved"],
                      "STAR3D only": evj["star3d_only_canonical_conserved"]},
        "noncanonical": {"both": evj["both_noncanonical_conserved"], "Rfam only": evj["rfam_only_noncanonical_conserved"],
                         "STAR3D only": evj["star3d_only_noncanonical_conserved"]},
        "bp_A": evj["bp_A"]}

    # T7: per family
    fam = collections.defaultdict(collections.Counter)
    for p in ev.values():
        F = fam[p["family"]]
        F["pairs"] += 1
        for pre in ("rfam", "star3d", "refined"):
            for kind in ("canonical", "noncanonical"):
                F[f"{pre}_{kind}"] += int(p[f"{pre}_{kind}_conserved"])
    rdg_f = collections.defaultdict(collections.Counter)
    for r in rdgs:
        rdg_f[pairs[r["pair_id"]]["family"]][r["outcome"]] += 1
    t7 = []
    for fa in sorted(fam, key=lambda x: -fam[x]["pairs"]):
        F, R = fam[fa], rdg_f[fa]
        t7.append({"family": fa, "pairs": F["pairs"], "RDGs": sum(R.values()), "to Rfam": R["Rfam"],
                   "to STAR3D": R["STAR3D"], "canonical Rfam": F["rfam_canonical"],
                   "canonical STAR3D": F["star3d_canonical"], "canonical refined": F["refined_canonical"],
                   "noncanonical Rfam": F["rfam_noncanonical"], "noncanonical STAR3D": F["star3d_noncanonical"],
                   "noncanonical refined": F["refined_noncanonical"]})
    V["T7"] = t7

    # T8: refinement summary
    summ = [r for r in C.read_tsv(os.path.join(A2, "refined", "summary.tsv")) if r["pair_id"] in ev]
    t8 = [
        {"quantity": "pairs", "value": len(ev)},
        {"quantity": "RDGs", "value": stats["rdgs"]},
        {"quantity": "cutoff c (95th percentile of concordant distances, Å)", "value": round(c, 3)},
        {"quantity": "conflicts in M resolved (Algorithm 1 line 9)", "value": stats["m_conflicts"]},
        {"quantity": "matchings of M removed for a conflict with R or C", "value": stats["removed_for_conflict_with_R"]},
        {"quantity": "matchings added by gap filling", "value": sum(int(r["gap_filled"]) for r in summ)},
        {"quantity": "refined residue–residue matchings", "value": stats["refined_matchings"]},
        {"quantity": "refined matchings not in Rfam", "value": stats["refined_not_in_rfam"]},
        {"quantity": "Rfam matchings not in the refined alignment", "value": stats["rfam_not_in_refined"]},
        {"quantity": "pairs whose alignment changed", "value": stats["pairs_changed"]},
        {"quantity": "pairs: refined conserves more base pairs than Rfam", "value": evj["pairs_refined_conserves_more_bp_than_rfam"]},
        {"quantity": "pairs: refined conserves fewer base pairs than Rfam", "value": evj["pairs_refined_conserves_fewer_bp_than_rfam"]},
    ]
    V["T8"] = t8

    out = C.outdir("tables")
    titles = {"T2": f"Table 2. Rfam and STAR3D alignments compared ({len(pairs):,} pairs)",
              "T3": "Table 3. Discordant matchings by Rfam consensus structure and base pairing",
              "T4": "Table 4. RDGs by type and outcome",
              "T5": f"Table 5. Spatial proximity of competing matchings (c = {c:.2f} Å)",
              "T6": "Table 6. Base pairs of A conserved by each alignment",
              "T7": "Table 7. Base-pair conservation per family",
              "T8": "Table 8. Refinement summary"}
    md = ["# Result tables\n", "All values computed by scripts/a4_tables.py from outputs/a1, a2 and a3.\n"]
    for key in ("T2", "T3", "T4", "T5", "T6", "T7", "T8"):
        rows = V[key]
        C.write_tsv(os.path.join(out, f"{key}.tsv"), rows, list(rows[0].keys()))
        md += [f"## {titles[key]}\n", md_table(rows, list(rows[0].keys())), ""]
        if key == "T6":
            o = V["T6_one_side"]
            md += [f"Conserved by one alignment only: canonical Rfam {o['canonical']['Rfam only']}, STAR3D "
                   f"{o['canonical']['STAR3D only']}; noncanonical Rfam {o['noncanonical']['Rfam only']}, STAR3D "
                   f"{o['noncanonical']['STAR3D only']}. Base pairs of A: {o['bp_A']:,}.", ""]
    open(os.path.join(out, "tables.md"), "w").write("\n".join(md) + "\n")
    C.write_json(os.path.join(out, "values.json"), V)
    print("\n".join(md))


if __name__ == "__main__":
    main()
