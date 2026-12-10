"""Step a2: RDG resolution and refined alignments for all analysed pairs (Algorithms 1-5, rdg_core.py).

Inputs : outputs/a1/ (matchings, residues, base pairs, pairs), inputs/isostericity/idi_within_family.tsv,
         outputs/d0 (seed rows, SS_cons), outputs/d2/to_stage.tsv (structure -> seed row), scripts/config.py
Outputs: outputs/a2/rdg/      rdgs.tsv, selections.tsv, m_conflicts.tsv
         outputs/a2/refined/  alignments.tsv.gz, summary.tsv, checks.json, stats.json, aln/{pair_id}.aln
Residues without coordinates: residues the model does not contain (with distance = "beads" also residues with none of
the five beads; with distance = "ring_centre" also residues that lack C1' or part of the rigid base ring). Their RDGs are not resolved or counted and Rfam's matching is kept (no_coords = rfam_kept).
Usage  : python scripts/a2_resolve.py [key=value ...]   (overrides config.py, e.g. distance=beads; outputs go to a
         subfolder named after the overrides)
"""
import collections
import json
import os
import sys

import common as C
import rdg_core as K
from config import CONFIG

A1DIR = os.path.join(C.OUT, "a1")
DIST_COL = {"beads": "bead_dist", "ring_centre": "centre_dist", "mean_atoms": "atom_dist", "c1": "c1_dist"}
NO_COORDS = collections.defaultdict(set)   # structure -> residues treated as without coordinates (filled by load)
PAIRS = {"<": ">", "(": ")", "[": "]", "{": "}"}


def ss_pairs(ss):
    """WUSS SS_cons -> list of (col_i, col_j), 0-based (same parser as d4_guided_mca.py)."""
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


def colpos(gapped):
    out, pos = {}, 0
    for col, ch in enumerate(gapped):
        if ch.isalpha():
            pos += 1
            out[col] = pos
    return out


def render(ref, S, La, Lb, baseA, baseB):
    """Rfam and refined alignment as text; '*' marks residues whose partner changed."""
    def rows(M):
        a, b, i, j = [], [], 1, 1
        for (p, q) in sorted(m for m in M if K.rr(m)) + [(La + 1, Lb + 1)]:
            while i < p:
                a.append(i), b.append(0)
                i += 1
            while j < q:
                a.append(0), b.append(j)
                j += 1
            if p <= La:
                a.append(p), b.append(q)
            i, j = p + 1, q + 1
        return a, b
    pS = {m[0]: m[1] for m in S if m[0]}
    qS = {m[1]: m[0] for m in S if m[1]}
    pR = {i: j for i, j in ref}
    qR = {j: i for i, j in ref}
    out = []
    for name, M in (("Rfam", S), ("refined", ref)):
        a, b = rows(M)
        sa = "".join(baseA.get(i, "-") if i else "-" for i in a)
        sb = "".join(baseB.get(j, "-") if j else "-" for j in b)
        mark = "".join("*" if (i and pR.get(i, 0) != pS.get(i, 0)) or (j and qR.get(j, 0) != qS.get(j, 0)) else " "
                       for i, j in zip(a, b))
        out += [f"{name}", f"  A {sa}", f"  B {sb}", f"    {mark}", ""]
    return "\n".join(out)


def load(cfg):
    pairs = [p for p in C.read_tsv(os.path.join(A1DIR, "pairs.tsv"))
             if not cfg["pair_filters"] or p["both_filters"] == "pass"]
    base, no_c1 = collections.defaultdict(dict), set()
    for r in C.read_tsv(os.path.join(A1DIR, "residues.tsv.gz")):
        base[r["structure"]][int(r["pos"])] = r["base"]
        if C.without_coords(r, cfg["distance"]):
            NO_COORDS[r["structure"]].add(int(r["pos"]))
        if r["has_c1"] != "yes":
            no_c1.add(r["structure"])
    if cfg["pair_set"] == "all_c1":           # ideal case: every residue of both RNAs has a C1' atom
        pairs = [p for p in pairs if p["a"] not in no_c1 and p["b"] not in no_c1]
    want = {p["pair_id"] for p in pairs}
    bp = collections.defaultdict(dict)
    for r in C.read_tsv(os.path.join(A1DIR, "basepairs.tsv.gz")):
        s, i, k = r["structure"], int(r["i"]), int(r["k"])
        bp[s].setdefault(i, {})[k] = r["cls"]
        bp[s].setdefault(k, {})[i] = K.flip(r["cls"])
    mt = collections.defaultdict(list)
    for r in C.read_tsv(os.path.join(A1DIR, "matchings.tsv.gz")):
        if r["pair_id"] in want:
            mt[r["pair_id"]].append(r)
    idi = {}
    for r in C.read_tsv(os.path.join(C.ROOT, "inputs", "isostericity", "idi_within_family.tsv")):
        idi.setdefault(r["family"], {})[(r["bp"], r["other"])] = float(r["idi"])
    seed = {(r["family"], r["row_id"]): r["gapped"] for r in C.read_tsv(os.path.join(C.D0, "seed_rows.tsv.gz"))}
    ss = {r["family"]: r["ss_cons"] for r in C.read_tsv(os.path.join(C.D0, "ss_cons.tsv"))}
    st = {s["structure_id"]: s for s in C.read_tsv(os.path.join(C.OUT, "d2", "to_stage.tsv"))}
    return pairs, base, bp, mt, idi, seed, ss, st


def build_input(p, base, bp, mt, seed, ss, st, cfg, checks):
    """PairInput of one pair (S, T, distances, base pairs, R)."""
    pid, A, B = p["pair_id"], p["a"], p["b"]
    S, T, dist = set(), set(), {}
    for r in mt[pid]:
        m = (int(r["a_pos"]), int(r["b_pos"]))
        if r["in_S"] == "1":
            S.add(m)
        if r["in_T"] == "1":
            T.add(m)
        col = DIST_COL[cfg["distance"]]
        if r[col]:
            dist[m] = float(r[col])
    La, Lb = int(p["La"]), int(p["Lb"])
    # R: Rfam canonical matchings of the consensus structure, A-U / G-C / G-U in both sequences
    ga, gb = seed[(p["family"], st[A]["row_id"])], seed[(p["family"], st[B]["row_id"])]
    ca, cb = colpos(ga), colpos(gb)
    R = set()
    for ci, cj in ss_pairs(ss[p["family"]]):
        if all(c in ca for c in (ci, cj)) and all(c in cb for c in (ci, cj)):
            if base[A][ca[ci]] + base[A][ca[cj]] in C.CANON and base[B][cb[ci]] + base[B][cb[cj]] in C.CANON:
                if cfg["r_rule"] == "both_canonical_in_3D" and not (
                        ca[cj] in bp[A].get(ca[ci], {}) and cb[cj] in bp[B].get(cb[ci], {})):
                    continue
                R |= {(ca[ci], cb[ci]), (ca[cj], cb[cj])}
    checks["R matching not in S"] += len(R - S)
    x = K.PairInput(La, Lb, S, T, dist, bp[A], bp[B], base[A], base[B], R, pid, set(NO_COORDS[A]), set(NO_COORDS[B]))
    return x, dist


def main():
    cfg = dict(CONFIG)
    over = dict(a.split("=", 1) for a in sys.argv[1:])
    for k, v in over.items():
        assert k in cfg, f"unknown switch {k}"
        cfg[k] = type(cfg[k])(v) if not isinstance(cfg[k], (bool, tuple)) else (v == "True" if isinstance(cfg[k], bool) else eval(v))
    allowed = {"distance": set(DIST_COL), "pair_set": {"all", "all_c1"}, "pair_distance": {"sum", "max"},
               "r_rule": {"both_canonical", "both_canonical_in_3D"},
               "no_coords": {"rfam_kept", "as_any_residue"}}
    for k, ok in allowed.items():
        assert cfg[k] in ok, f"{k}={cfg[k]!r} is not one of {sorted(ok)}"
    tag = "_".join(f"{k}-{v}" for k, v in sorted(over.items()))
    d_rdg = C.outdir(os.path.join("a2", "rdg", tag) if tag else os.path.join("a2", "rdg"))
    d_ref = C.outdir(os.path.join("a2", "refined", tag) if tag else os.path.join("a2", "refined"))
    os.makedirs(os.path.join(d_ref, "aln"), exist_ok=True)

    pairs, base, bp, mt, idi, seed, ss, st = load(cfg)
    col = DIST_COL[cfg["distance"]]
    conc = sorted(float(r[col]) for p in pairs for r in mt[p["pair_id"]]
                  if r["kind"] == "concordant" and r["a_pos"] != "0" and r["b_pos"] != "0" and r[col])
    p95 = conc[max(0, -(-95 * len(conc) // 100) - 1)]
    prm = K.Params(p95=p95, idi=idi, idi_max=cfg["idi_max"], pair_distance=cfg["pair_distance"],
                   gap_scores=cfg["gap_scores"], keep_gap_decisions=cfg["keep_gap_decisions"],
                   concordant_partners=cfg["concordant_partners"], no_coords=cfg["no_coords"],
                   fill_end_segments=cfg["fill_end_segments"])

    rdg_rows, sel_rows, mc_rows, ali_rows, summ = [], [], [], [], []
    checks, stats = collections.Counter(), collections.Counter()
    for p in pairs:
        pid, A, B = p["pair_id"], p["a"], p["b"]
        x, dist = build_input(p, base, bp, mt, seed, ss, st, cfg, checks)
        La, Lb = x.La, x.Lb
        S, T, R = x.S, x.T, x.R
        z = K.Resolver(x, prm)
        z.resolve()
        for k, v in z.checks().items():
            checks[k] += v
        y = K.Resolver(K.swap(x), prm)
        y.resolve()
        sym = {(j, i) for i, j in y.refined}
        checks["pairs where swapping A and B changes the refined alignment"] += sym != z.refined
        checks["pairs where swapping A and B changes the anchors U"] += {(j, i) for i, j in y.U} != z.U

        for r in z.rdgs:
            w = r.get("winner")
            typ = ("paired" if r["paired"] else "unpaired") + (" gapped" if r["gapped"] else " ungapped")
            rdg_rows.append(dict(pair_id=pid, shared=r["shared"], type=typ, note=r.get("note", ""),
                                 step=r["step"], m_S=f"{r['mS'][0]}|{r['mS'][1]}", m_T=f"{r['mT'][0]}|{r['mT'][1]}",
                                 d_S=dist.get(r["mS"], ""), d_T=dist.get(r["mT"], ""),
                                 votes_S=r["votes_S"], votes_T=r["votes_T"], rule=r.get("rule", ""),
                                 outcome=r["outcome"], winner="" if w is None else f"{w[0]}|{w[1]}",
                                 winner_in_refined="" if w is None else ("yes" if (w in z.refined or (not K.rr(w) and (w[0] or w[1]) not in
                                                                         ({i for i, _ in z.refined} if w[0] else {j for _, j in z.refined}))) else "no")))
            stats[(typ, r["outcome"])] += 1
        for s_ in z.selections:
            sel_rows.append(dict(pair_id=pid, **s_))
        for e in z.m_log:
            mc_rows.append(dict(pair_id=pid, **e))
        Srr = {m for m in S if K.rr(m)}
        origin = {}
        for m in z.refined:
            origin[m] = ("C" if m in z.C else "M-Rfam" if m in z.M and m in S else "M-STAR3D" if m in z.M
                         else "R" if m in R else "Rfam compatible" if m in z.U else "gap filling")
        for m in sorted(z.refined):
            ali_rows.append(dict(pair_id=pid, a_pos=m[0], b_pos=m[1], origin=origin[m],
                                 changed_vs_Rfam="no" if m in Srr else "yes"))
        changed_res = sum(1 for i in range(1, La + 1) if {a: b for a, b in z.refined}.get(i, 0) != {a: b for a, b in S if a}.get(i, 0))
        summ.append(dict(pair_id=pid, family=p["family"], La=La, Lb=Lb, rdgs=len(z.rdgs),
                         rfam=sum(r["outcome"] == "Rfam" for r in z.rdgs), star3d=sum(r["outcome"] == "STAR3D" for r in z.rdgs),
                         unresolved=sum(r["outcome"] == "unresolved" for r in z.rdgs),
                         no_coordinates=sum(r["outcome"] == "no coordinates" for r in z.rdgs), M=len(z.M), R=len(R),
                         U=len(z.U), gap_filled=len(z.gapfilled), refined_matchings=len(z.refined),
                         rfam_matchings=len(Srr), refined_not_in_rfam=len(z.refined - Srr),
                         rfam_not_in_refined=len(Srr - z.refined), residues_of_A_with_new_partner=changed_res))
        with open(os.path.join(d_ref, "aln", f"{pid}.aln"), "w") as f:
            f.write(f"# {pid} {p['family']} A={A} ({p['a_chain']}) B={B} ({p['b_chain']})\n\n")
            f.write(render(z.refined, S, La, Lb, base[A], base[B]))

    C.write_tsv(os.path.join(d_rdg, "rdgs.tsv"), rdg_rows)
    C.write_tsv(os.path.join(d_rdg, "selections.tsv"), sel_rows,
                ["pair_id", "base_pair", "cls", "n_P", "n_after_tier1", "n_after_tier2", "tier", "chosen",
                 "chosen_isosteric", "distance"])
    C.write_tsv(os.path.join(d_rdg, "m_conflicts.tsv"), mc_rows,
                ["pair_id", "matching", "step", "kept", "strength_dropped", "strength_kept", "d_dropped", "d_kept"])
    C.write_tsv(os.path.join(d_ref, "alignments.tsv.gz"), ali_rows)
    C.write_tsv(os.path.join(d_ref, "summary.tsv"), summ)
    hier = sum(1 for e in mc_rows if e["step"] == "4.5 conflict in M" and e["strength_dropped"] < e["strength_kept"])
    out = dict(config=cfg, pairs=len(pairs), p95=p95, concordant_distances=len(conc),
               rdgs=len(rdg_rows), by_type_and_outcome={f"{t} | {o}": n for (t, o), n in sorted(stats.items())},
               selections=dict(collections.Counter(s["tier"] for s in sel_rows)),
               m_conflicts=sum(e["step"] == "4.5 conflict in M" for e in mc_rows),
               m_conflicts_where_distance_overrode_a_stronger_base_pair_decision=hier,
               removed_for_conflict_with_R=sum(e["step"] == "4.6 conflicts with R" for e in mc_rows),
               refined_matchings=sum(s["refined_matchings"] for s in summ),
               refined_not_in_rfam=sum(s["refined_not_in_rfam"] for s in summ),
               rfam_not_in_refined=sum(s["rfam_not_in_refined"] for s in summ),
               pairs_changed=sum(s["refined_not_in_rfam"] > 0 for s in summ))
    C.write_json(os.path.join(d_ref, "stats.json"), out)
    C.write_json(os.path.join(d_ref, "checks.json"), dict(checks))
    print(json.dumps(out, indent=1))
    print(json.dumps(dict(checks), indent=1))


if __name__ == "__main__":
    main()
