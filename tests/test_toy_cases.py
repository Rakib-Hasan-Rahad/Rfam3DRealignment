"""Toy cases for the RDG resolution core (scripts/rdg_core.py, Algorithms 1-5 of the manuscript).

Run: python3 tests/test_toy_cases.py   (or pytest)
"""
import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import rdg_core as K  # noqa: E402

IDI = {}
with open(os.path.join(ROOT, "inputs", "isostericity", "idi_within_family.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        IDI.setdefault(r["family"], {})[(r["bp"], r["other"])] = float(r["idi"])


def bp(lst):
    out = {}
    for i, k, cls in lst:
        out.setdefault(i, {})[k] = cls
        out.setdefault(k, {})[i] = K.flip(cls)
    return out


def toy(La, Lb, S_rr, T_rr, dist=None, bpA=(), bpB=(), baseA=None, baseB=None, R=()):
    def full(rr_):
        Z = set(rr_)
        Z |= {(i, 0) for i in range(1, La + 1) if i not in {a for a, _ in rr_}}
        Z |= {(0, j) for j in range(1, Lb + 1) if j not in {b for _, b in rr_}}
        return Z
    S, T = full(S_rr), full(T_rr)
    dist = dict(dist or {})
    for m in S | T:                       # every residue-residue matching has a distance unless set to None
        if K.rr(m) and m not in dist:
            dist[m] = 1.0
    dist = {m: v for m, v in dist.items() if v is not None}
    baseA = baseA or "A" * La
    baseB = baseB or "A" * Lb
    return K.PairInput(La, Lb, S, T, dist, bp(bpA), bp(bpB), {i + 1: c for i, c in enumerate(baseA)},
                       {j + 1: c for j, c in enumerate(baseB)}, set(R), "toy")


def run(x, **kw):
    prm = K.Params(idi=IDI, **kw)
    z = K.Resolver(x, prm)
    z.resolve()
    return z


def rdg(z, shared):
    return next(r for r in z.rdgs if r["shared"] == shared)


def assert_checks(z):
    bad = {k: v for k, v in z.checks().items() if v}
    assert not bad, bad


# T1 case 1: the base pair beats a shorter distance


def t1_input():
    return toy(6, 6, [(1, 1), (3, 3), (4, 4), (5, 5), (6, 6)], [(1, 2), (3, 3), (4, 4), (5, 5), (6, 6)],
               dist={(1, 1): 3.0, (1, 2): 1.0}, bpA=[(1, 5, "cWW")], bpB=[(1, 5, "cWW")],
               baseA="AAAAUA", baseB="AGAAUA")


def test_conflict_definition():
    assert K.conflict((2, 3), (3, 2)) and K.conflict((2, 3), (4, 3)) and not K.conflict((2, 2), (3, 3))


def p5_case2(with_b_pair=True):
    return toy(8, 8, [(1, 1), (5, 5), (3, 3)], [(1, 2), (5, 6), (3, 3)], dist={(1, 1): 3, (1, 2): 1, (5, 5): 3, (5, 6): 1},
               bpA=[(1, 5, "cWW")], bpB=[(1, 5, "cWW")] if with_b_pair else [], baseA="GAAACAAA", baseB="GAAACAAA")


def test_alg_1_concordant_partners_off():
    """concordant_partners=False: partner = another paired RDG only. A1's only base-pair partner A5 is
    concordant, so A1 gets no support and stays unresolved."""
    z = run(t1_input(), keep_gap_decisions=False, concordant_partners=False)
    r = rdg(z, "A1")
    assert r["paired"] and r["partners"] == [] and r["winner"] is None and r["rule"] == "no partner", r
    assert_checks(z)


def test_alg_1b_concordant_matching_is_a_partner():
    """concordant_partners=True (default): the concordant matching (5,5) is a partner of A1 and supports (1,1)."""
    z = run(t1_input(), keep_gap_decisions=False)
    r = rdg(z, "A1")
    assert r["winner"] == (1, 1) and (r["votes_S"], r["votes_T"]) == (1, 0), r
    assert (1, 1) in z.refined and (1, 2) not in z.refined
    assert_checks(z)


def test_alg_1c_concordant_gapped_partner_gives_no_support():
    """concordant_partners=True: A2 is unaligned in both alignments (a concordant gapped matching) and pairs with A1, so it
    is a partner of A1, but no matching pair with a gap preserves a base pair: support 0 : 0, unresolved."""
    x = toy(6, 6, [(1, 1), (3, 3), (4, 4), (5, 5), (6, 6)], [(1, 2), (3, 3), (4, 4), (5, 5), (6, 6)],
            dist={(1, 1): 3.0, (1, 2): 1.0}, bpA=[(1, 2, "cWW")], bpB=[], baseA="AAAAUA", baseB="AGAAUA")
    r = rdg(run(x, keep_gap_decisions=False), "A1")
    assert r["partners"] == ["concordant (2, 0)"] and r["winner"] is None, r
    assert r["rule"] == "equal support 0 : 0 from 1 partner(s)", r
    r = rdg(run(x, keep_gap_decisions=False, concordant_partners=False), "A1")
    assert r["partners"] == [] and r["rule"] == "no partner", r


def test_alg_6_no_coordinates_option2():
    """no_coords="rfam_kept" (default): A3 has no coordinates. Its RDGs (A3, and B3 through Rfam's (3,3)) are not resolved
    or counted, Rfam's (3,3) is an anchor, so STAR3D's closer (4,3) from RDG A4 conflicts with it and is removed."""
    def x_():
        x = toy(5, 5, [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5)], [(1, 1), (2, 2), (4, 3), (5, 5)],
                dist={(3, 3): None, (4, 3): 0.5, (4, 4): 3.0})
        x.noA = {3}
        return x
    z = run(x_(), keep_gap_decisions=False)
    assert rdg(z, "A3")["outcome"] == "no coordinates" and rdg(z, "B3")["outcome"] == "no coordinates"
    assert rdg(z, "A4")["outcome"] == "STAR3D"                 # resolved and counted as usual
    assert (3, 3) in z.refined and (4, 3) not in z.refined
    assert_checks(z)
    y = run(K.swap(x_()), keep_gap_decisions=False)
    assert {(b, a) for a, b in y.refined} == z.refined
    z = run(x_(), keep_gap_decisions=False, no_coords="as_any_residue")
    assert rdg(z, "A3")["outcome"] == "unresolved" and (4, 3) in z.refined and (3, 3) not in z.refined


def test_alg_2_partner_support_beats_distance():
    """A1 and A5 are partner RDGs (A1~A5). Only ((1,1),(5,5)) preserves the pair in B, so (1,1) gets support from
    the partners A5 and B5 (2 : 0) although (1,2) is closer."""
    z = run(p5_case2(), keep_gap_decisions=False)
    r = rdg(z, "A1")
    assert r["winner"] == (1, 1) and (r["votes_S"], r["votes_T"]) == (2, 0) and sorted(r["partners"]) == ["A5", "B5", "B6"], r
    assert {(1, 1), (5, 5)} <= z.refined and (1, 2) not in z.refined
    y = run(K.swap(p5_case2()), keep_gap_decisions=False)
    assert {(b, a) for a, b in y.refined} == z.refined
    assert_checks(z)


def test_alg_3_no_base_pair_preserved_gives_no_support():
    """Algorithm 3 line 3: no candidate preserves a base pair -> nothing selected; no fall-back to distance."""
    z = run(p5_case2(with_b_pair=False), keep_gap_decisions=False)
    r = rdg(z, "A1")
    assert r["winner"] is None and r["rule"].startswith("equal support 0 : 0"), r


def test_alg_4_unpaired_gapped_cutoff():
    """Algorithm 4: distance below c supports the residue matching; >= c gives no support, so by Algorithm 1 the RDG is
    unresolved (0 : 0) and the residue is free for gap filling."""
    x = toy(3, 3, [(1, 1), (2, 2), (3, 3)], [(1, 1), (3, 3)], dist={(2, 2): 3.5})
    z = run(x, keep_gap_decisions=False)
    assert rdg(z, "A2")["winner"] == (2, 2) and (2, 2) in z.M
    x = toy(3, 3, [(1, 1), (2, 2), (3, 3)], [(1, 1), (3, 3)], dist={(2, 2): 6.0})
    z = run(x, keep_gap_decisions=False)
    r = rdg(z, "A2")
    assert r["winner"] is None and r["outcome"] == "unresolved" and (r["votes_S"], r["votes_T"]) == (0, 0), r
    assert (2, 2) not in z.M and (2, 2) in z.gapfilled
    z = run(x, keep_gap_decisions=True)
    assert (2, 2) not in z.refined


def test_alg_4_distance_equal_to_c_gives_no_support():
    """Algorithm 4 text: support only if the distance is below c; a distance exactly at c gives no support."""
    x = toy(3, 3, [(1, 1), (2, 2), (3, 3)], [(1, 1), (3, 3)], dist={(2, 2): 5.21})
    z = run(x, keep_gap_decisions=False)
    r = rdg(z, "A2")
    assert z.prm.p95 == 5.21 and r["winner"] is None and (r["votes_S"], r["votes_T"]) == (0, 0), r


def test_alg_5_conflict_paired_origin_first():
    """Algorithm 1 line 9: a matching from a paired RDG beats one from an unpaired RDG even if it is longer; with the
    same origin the shorter distance wins."""
    for origin, keep in (({(1, 1): 0, (1, 2): 1}, (1, 1)), ({(1, 1): 1, (1, 2): 1}, (1, 2))):
        z = K.Resolver(t1_input(), K.Params(idi=IDI, keep_gap_decisions=False))
        z.build_rdgs()
        z.origin = dict(origin)
        z.refine()
        assert z.M_accepted == [keep], (origin, z.M_accepted)



# gap filling with BLASTN scores
def test_gap_fill():
    got = K.gap_fill([(1, 1), (6, 5)], 6, 5, set(), set(), dict(enumerate("AGCAUA", 1)), dict(enumerate("AGCUA", 1)),
                     (2, -3, 5, 2))
    assert sorted(got) == [(2, 2), (3, 3), (5, 4)], got


# Algorithm 5 line 7: only regions between consecutive anchors are aligned; the ends stay gaps
def test_gap_fill_no_end_segments():
    a, b = dict(enumerate("GAGCAG", 1)), dict(enumerate("GAGCAG", 1))
    got = K.gap_fill([(3, 3), (4, 4)], 6, 6, set(), set(), a, b, (2, -3, 5, 2))
    assert got == [], got
    got = K.gap_fill([(1, 1), (4, 4)], 6, 6, set(), set(), a, b, (2, -3, 5, 2))
    assert sorted(got) == [(2, 2), (3, 3)], got
    got = K.gap_fill([(3, 3), (4, 4)], 6, 6, set(), set(), a, b, (2, -3, 5, 2), ends=True)
    assert sorted(got) == [(1, 1), (2, 2), (5, 5), (6, 6)], got


def test_mean_atom_distance():
    """Spatial distance: mean over corresponding heavy atoms; no hydrogens or OP3; purine-pyrimidine = sugar-phosphate."""
    import common as C
    a = ("A", {"P": (0, 0, 0), "C1'": (1, 0, 0), "N9": (2, 0, 0), "N6": (3, 0, 0), "H8": (9, 9, 9), "OP3": (5, 5, 5)})
    g = ("G", {"P": (0, 0, 1), "C1'": (1, 0, 1), "N9": (2, 0, 2), "O6": (3, 0, 0), "H8": (0, 0, 0), "OP3": (5, 5, 6)})
    u = ("U", {"C1'": (1, 0, 3), "N1": (2, 0, 0)})
    assert C.corresponding_atoms(a, g) == ["C1'", "N9", "P"]
    assert abs(C.mean_atom_dist(a, g) - 4 / 3) < 1e-9
    assert C.corresponding_atoms(a, u) == ["C1'"]          # P missing in u: mean over the atoms present in both
    assert abs(C.mean_atom_dist(a, u) - 3.0) < 1e-9
    assert C.mean_atom_dist(a, ("U", {"H1'": (0, 0, 0)})) is None


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_")]
    failed = 0
    for n, f in tests:
        try:
            f()
            print("PASS", n)
        except Exception as e:  # noqa: BLE001
            failed += 1
            print("FAIL", n, repr(e))
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)
