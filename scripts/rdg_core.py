"""RDG resolution and alignment refinement for one RNA pair (Algorithms 1-5 of the manuscript).

Pure functions, no file input/output, so that the toy tests and the real run use the same code.

Notation (manuscript Section 2.2): a matching is (i, j), (i, 0) or (0, j) with 0 = gap; S = Rfam, T = STAR3D;
C = S n T; an RDG is the pair {S-matching, T-matching} of a residue whose two matchings differ (the shared residue).
"""
import collections
import math
from dataclasses import dataclass, field

GAP = 0
STEP_PAIRED, STEP_UNGAPPED, STEP_GAPPED = 1, 2, 3


def flip(cls):
    """Leontis-Westhof class seen from the other residue: tHS -> tSH."""
    return cls[0] + cls[2] + cls[1]


@dataclass
class PairInput:
    La: int
    Lb: int
    S: set                      # Rfam matchings, every residue exactly once
    T: set                      # STAR3D matchings, every residue exactly once
    dist: dict                  # residue-residue matching -> spatial distance (config "distance"; absent = no distance)
    bpA: dict                   # i -> {k: class oriented i -> k}
    bpB: dict
    baseA: dict                 # i -> base letter
    baseB: dict
    R: set = field(default_factory=set)   # Rfam canonical matchings of the consensus structure
    pair_id: str = ""
    noA: set = field(default_factory=set)  # residues of A without any coordinates (unobserved in the PDB entry)
    noB: set = field(default_factory=set)


@dataclass
class Params:
    p95: float = 5.21                                # cut-off c of Algorithm 4 (set by a2_resolve.py from the data)
    idi: dict = field(default_factory=dict)          # family -> {(bp, other): idi}
    idi_max: float = 2.0
    pair_distance: str = "sum"
    keep_gap_decisions: bool = False  # True: a residue whose RDG was left to the gap is not realigned by gap filling
    gap_scores: tuple = (2, -3, 5, 2)
    fill_end_segments: bool = False   # False (manuscript): only regions between consecutive anchors are aligned;
                                      # residues before the first / after the last anchor stay gaps
    concordant_partners: bool = True  # a concordant matching can be the partner of a paired RDG (False: only RDGs)
    no_coords: str = "rfam_kept"      # "rfam_kept": an RDG with a residue without coordinates is not resolved or
                                      # counted, and Rfam's matching of that residue is an anchor;
                                      # "as_any_residue" = processed like any other RDG



def rr(m):
    return m[0] != GAP and m[1] != GAP


def conflict(m, n):
    """Conflict (manuscript definition): (i,j), (k,l) conflict if i <= k and j >= l, or i >= k and j <= l (m != n)."""
    (i, j), (k, l) = m, n
    return m != n and ((i <= k and j >= l) or (i >= k and j <= l))


class Side:
    """Gives A and B the same interface, so every step is written once (not pair-centric)."""

    def __init__(self, name, L, bp, base, S, T):
        self.name, self.L, self.bp, self.base = name, L, bp, base
        k = 0 if name == "A" else 1
        self.k = k
        self.s = {m[k]: m for m in S if m[k]}
        self.t = {m[k]: m for m in T if m[k]}

    def own(self, m):
        return m[self.k]

    def partner(self, m):
        return m[1 - self.k]


def iso(cls_x, bases_x, cls_y, bases_y, table, idi_max):
    """Isosteric: same family in the same orientation and IDI <= idi_max (Stombaugh et al. 2009)."""
    if cls_x != cls_y or len(bases_x) != 2 or len(bases_y) != 2:
        return False
    fam, bx, by = cls_x, bases_x, bases_y
    if fam not in table:
        fam, bx, by = flip(fam), bx[::-1], by[::-1]
    v = table.get(fam, {}).get((bx, by))
    return v is not None and v <= idi_max


class Resolver:
    def __init__(self, x: PairInput, prm: Params):
        # Rfam residue-residue matchings of residues without coordinates (option 2 anchors)
        self.Rnc = {m for m in x.S if rr(m) and (m[0] in x.noA or m[1] in x.noB)}
        self.x, self.prm = x, prm
        self.A = Side("A", x.La, x.bpA, x.baseA, x.S, x.T)
        self.B = Side("B", x.Lb, x.bpB, x.baseB, x.S, x.T)
        self.other = {"A": self.B, "B": self.A}
        self.C = x.S & x.T
        self.rdgs, self.selections, self.m_log = [], [], []

    # ---------- distances ----------
    def d(self, m):
        return self.x.dist.get(m)

    def pd(self, pair):
        a, b = self.d(pair[0]), self.d(pair[1])
        if a is None or b is None:
            return None
        return a + b if self.prm.pair_distance == "sum" else max(a, b)

    # ---------- 4.1 RDGs ----------
    def build_rdgs(self):
        for side in (self.A, self.B):
            for p in range(1, side.L + 1):
                s, t = side.s[p], side.t[p]
                if s != t:
                    self.rdgs.append(dict(shared=f"{side.name}{p}", side=side, pos=p, mS=s, mT=t,
                                          gapped=not (rr(s) and rr(t)), paired=bool(side.bp.get(p))))


    # ---------- Algorithm 3 helper: shortest summed distance ----------
    def rank(self, P):
        if len(P) == 1:
            return P[0], ""
        ds = [self.pd(q) for q in P]
        if any(v is None for v in ds):
            return None, "no distance"
        best = sorted(zip(ds, P))
        if math.isclose(best[0][0], best[1][0]):
            return None, "tie"
        return best[0][1], ""

    # ---------- resolution of one RDG ----------
    def by_distance(self, r):
        a, b = self.d(r["mS"]), self.d(r["mT"])
        if a is None or b is None:
            return None, "no distance"
        if math.isclose(a, b):
            return None, "tie"
        return (r["mS"], "shorter distance") if a < b else (r["mT"], "shorter distance")


    # ---------- Algorithms 1-5 of the manuscript ----------
    # Where the algorithms leave a detail open, the choice made here is marked "ours".
    def constituents(self, r):
        """Constituent nucleotide residues of an RDG: the shared residue and the residues of both matchings."""
        out = set()
        for m in (r["mS"], r["mT"]):
            if m[0]:
                out.add(("A", m[0]))
            if m[1]:
                out.add(("B", m[1]))
        return out

    def base_pairs_of(self, side, i):
        return (self.A if side == "A" else self.B).bp.get(i, {})

    def select_matching_pair(self, P):
        """Algorithm 3 SelectMatchingPair. P: candidate matching pairs (x from r, x' from r'), ungapped and
        mutually non-conflicting (definition of a matching pair). Returns (pair or None, tier, n1, n2, why)."""
        A, B = self.A, self.B

        def preserves(q):                              # lines 1-2: A_i ~ A_k and B_j ~ B_l
            (i, j), (k, l) = q
            return k in A.bp.get(i, {}) and l in B.bp.get(j, {})

        def isosteric(q):                              # lines 5-6 (Leontis-Westhof isostericity, IDI <= idi_max)
            (i, j), (k, l) = q
            return iso(A.bp[i][k], A.base.get(i, "") + A.base.get(k, ""), B.bp[j][l],
                       B.base.get(j, "") + B.base.get(l, ""), self.prm.idi, self.prm.idi_max)

        P = [q for q in P if preserves(q)]
        n1 = len(P)
        if not P:                                      # line 3: no pair preserves a base pair -> nothing selected
            return None, "no candidate preserves a base pair", 0, None, ""
        Pr = list(P)                                   # line 4
        P = [q for q in P if isosteric(q)]
        n2 = len(P)
        tier = "base pair preserved, isosteric"
        if not P:                                      # line 7: restore the base-pair-preserving pairs
            P, tier = Pr, "base pair preserved, not isosteric"
        if len(P) == 1:                                # line 8 ClosestSpatialDist (sum of the two distances)
            return P[0], tier, n1, n2, ""
        q, why = self.rank(P)                          # ours: a missing distance or an exact tie selects nothing
        return q, tier + ("; shortest summed distance" if q is not None else ""), n1, n2, why

    def resolve(self):
        """Algorithm 1 ConsolidateMatchings with Algorithms 2-4, then refine() (line 9 and Algorithm 5)."""
        prm = self.prm
        self.build_rdgs()
        # definitions: paired RDG = at least one constituent residue forms a base pair, in A or in B
        for n, r in enumerate(self.rdgs):
            r["id"], r["cons"] = n, self.constituents(r)
            r["paired"] = any(self.base_pairs_of(s, i) for s, i in r["cons"])
            r["nocoord"] = any(i in (self.x.noA if s == "A" else self.x.noB) for s, i in r["cons"])
            r["sup"] = {r["mS"]: 0, r["mT"]: 0}
            r["partners"], r["evidence"] = [], []
            r["step"] = STEP_PAIRED if r["paired"] else (STEP_GAPPED if r["gapped"] else STEP_UNGAPPED)
        paired = [r for r in self.rdgs if r["paired"]]
        by_res = collections.defaultdict(list)
        for r in paired:
            for u in r["cons"]:
                by_res[u].append(r)
        # Algorithm 2 ResolvePairedRDG, for every paired RDG r
        for r in paired:
            partners = {}                              # partner RDGs: a constituent residue of r pairs with one of r'
            for s, u in sorted(r["cons"]):
                for v in self.base_pairs_of(s, u):
                    for rp in by_res.get((s, v), ()):
                        if rp is not r:
                            partners[rp["id"]] = rp
            todo = [(partners[k]["shared"], (partners[k]["mS"], partners[k]["mT"])) for k in sorted(partners)]
            if prm.concordant_partners:                           # a concordant matching (in S and T,
                seen = set()                           # gapped or not) whose residue base-pairs with r is a partner
                for s, u in sorted(r["cons"]):
                    sd = self.A if s == "A" else self.B
                    for v in sorted(self.base_pairs_of(s, u)):
                        c = sd.s.get(v)
                        if c is not None and c == sd.t.get(v) and c not in seen:
                            seen.add(c)
                            todo.append((f"concordant ({c[0]}, {c[1]})", (c,)))
            r["partners"] = [name for name, _ in todo]
            for pname, pm in todo:                     # line 2: for each partner r' of r
                P = [(x_, xp) for x_ in (r["mS"], r["mT"]) for xp in pm                     # lines 3-5
                     if rr(x_) and rr(xp) and not conflict(x_, xp)]
                row = dict(base_pair=f"RDG {r['shared']} with partner {pname}", cls="", n_P=len(P))
                if not P:
                    self.selections.append(dict(row, tier="no candidate matching pair"))
                    continue
                o, tier, n1, n2, why = self.select_matching_pair(P)                                    # line 6
                row.update(n_after_tier1=n1, n_after_tier2="" if n2 is None else n2,
                           tier=tier if o is not None else f"{tier}{': ' + why if why else ''}")
                if o is not None:                      # lines 7-9: the matching of r in o gets one support count
                    z = o[0]
                    r["sup"][z] += 1
                    pd_ = self.pd(o)
                    row.update(chosen=f"{o[0]}|{o[1]}", distance="" if pd_ is None else round(pd_, 3),
                               chosen_isosteric="yes" if "isosteric" in tier and "not" not in tier else "no")
                    r["evidence"].append((pname, z, tier))
                self.selections.append(row)
        # Algorithm 4 ResolveUnpairedRDG (cutoff c = 95th percentile of concordant distances)
        for r in self.rdgs:
            if r["paired"]:
                continue
            if r["gapped"]:
                x_ = r["mS"] if rr(r["mS"]) else r["mT"]
                dx = self.d(x_)
                if dx is None:
                    r["why"] = "no distance"
                elif dx < prm.p95:                     # lines 2-5; text: "below c" (pseudocode: <= c)
                    r["sup"][x_] += 1
                    r["why"] = "distance < c: residue matching supported"
                else:
                    r["why"] = "distance >= c: no support"
            else:
                w, why = self.by_distance(r)
                if w is None:
                    r["why"] = why
                else:
                    r["sup"][w] += 1
                    r["why"] = "shorter distance"
        # Algorithm 1 lines 5-8: the matching with the higher support enters M
        origin = {}
        for r in self.rdgs:
            sS, sT = r["sup"][r["mS"]], r["sup"][r["mT"]]
            r["votes_S"], r["votes_T"] = sS, sT
            if r["nocoord"] and prm.no_coords == "rfam_kept":   # option 2: not resolved, not counted, Rfam kept
                r["winner"], r["outcome"] = r["mS"], "no coordinates"
                r["rule"] = "residue without coordinates: Rfam matching kept (anchor)"
                continue
            if sS != sT:
                w = r["mS"] if sS > sT else r["mT"]
                r["winner"] = w
                if rr(w):
                    origin[w] = min(origin.get(w, 1), 0 if r["paired"] else 1)
                r["rule"] = (f"support Rfam {sS} : STAR3D {sT} from {len(r['partners'])} partner(s)"
                             if r["paired"] else r["why"])
            else:
                r["winner"] = None
                if r["paired"]:
                    r["rule"] = ("no partner" if not r["partners"] else
                                 f"equal support {sS} : {sT} from {len(r['partners'])} partner(s)")
                else:                                  # Algorithm 1 line 7: equal support (incl. 0 : 0) -> unresolved
                    r["rule"] = r["why"]
            r["outcome"] = "unresolved" if r["winner"] is None else ("Rfam" if r["winner"] == r["mS"] else "STAR3D")
        self.origin = origin
        return self.refine()

    def refine(self):
        """Algorithm 1 line 9 RemoveConflictMatchings, then Algorithm 5 RefineAlignment."""
        x, prm = self.x, self.prm
        origin = self.origin
        # line 9: paired-RDG origin before unpaired-RDG origin; same origin: shorter spatial distance
        # (ours: greedy acceptance in this order; a matching without a distance ranks last)
        def key(m):
            dm = self.d(m)
            return (origin[m], dm is None, dm if dm is not None else 0.0, m)
        accepted = []
        for m in sorted(origin, key=key):
            hit = next((n for n in accepted if conflict(m, n)), None)
            if hit is None:
                accepted.append(m)
            else:
                self.m_log.append(dict(matching=f"{m[0]}|{m[1]}", step="4.5 conflict in M", kept=f"{hit[0]}|{hit[1]}",
                                       strength_dropped=origin[m], strength_kept=origin[hit],
                                       d_dropped=self.d(m), d_kept=self.d(hit)))
        self.M_accepted = list(accepted)
        # Algorithm 5 lines 1-2: R = Rfam canonical-base-pair matchings u (S n T)
        Rcan = {m for m in x.R if rr(m)}
        Crr = {m for m in self.C if rr(m)}
        core = Rcan | Crr
        if prm.no_coords == "rfam_kept":               # option 2: Rfam's matchings of residues without coordinates
            core |= self.Rnc
        M2 = []                                        # lines 4-5: remove matchings of M that conflict with R
        for m in accepted:
            hit = next((r for r in sorted(core) if conflict(m, r)), None)
            if hit is None:
                M2.append(m)
            else:
                self.m_log.append(dict(matching=f"{m[0]}|{m[1]}", step="4.6 conflicts with R",
                                       kept=f"{hit[0]}|{hit[1]}"))
        self.M = set(M2)
        U = core | self.M                              # line 6
        self.U = U
        # line 7 AnchoredAlignment: residues of concordant gapped matchings (part of S n T) stay gaps
        fixedA = {m[0] for m in self.C if m[1] == GAP}
        fixedB = {m[1] for m in self.C if m[0] == GAP}
        self.gap_decided = set()
        if prm.keep_gap_decisions:                     # ours; off by default
            inU_A, inU_B = {m[0] for m in U}, {m[1] for m in U}
            for r in self.rdgs:                        # unpaired gapped RDGs whose residue matching got no support
                w = None
                if r.get("winner") is None and r["gapped"] and not r["paired"] and \
                        r.get("why", "").startswith("distance >= c"):
                    w = r["mT"] if rr(r["mS"]) else r["mS"]
                if w is not None and not rr(w):
                    if w[1] == GAP and w[0] not in inU_A:
                        fixedA.add(w[0])
                        self.gap_decided.add(w)
                    elif w[0] == GAP and w[1] not in inU_B:
                        fixedB.add(w[1])
                        self.gap_decided.add(w)
        self.gapfilled = gap_fill(sorted(U), x.La, x.Lb, fixedA, fixedB, x.baseA, x.baseB, prm.gap_scores,
                                  prm.fill_end_segments)
        self.refined = U | set(self.gapfilled)
        return self.refined

    # ---------- 4.9 checks ----------
    def checks(self):
        x, ref = self.x, sorted(self.refined)
        ca, cb = {}, {}
        for i, j in ref:
            ca[i] = ca.get(i, 0) + 1
            cb[j] = cb.get(j, 0) + 1
        out = {
            "residue of A matched twice": sum(v > 1 for v in ca.values()),
            "residue of B matched twice": sum(v > 1 for v in cb.values()),
            "crossing matchings": sum(ref[t + 1][1] <= ref[t][1] for t in range(len(ref) - 1)),
            "R not kept": len({m for m in x.R if rr(m)} - self.refined),
            "C not kept": len({m for m in self.C if rr(m)} - self.refined),
            "concordant gap realigned": sum(m[0] in ca for m in self.C if m[1] == GAP)
                                        + sum(m[1] in cb for m in self.C if m[0] == GAP),
            "RDG without a decision line": sum("outcome" not in r for r in self.rdgs),
            "Rfam matching of a residue without coordinates not kept": len(self.Rnc - self.refined)
                if self.prm.no_coords == "rfam_kept" else 0,
            "RDG without coordinates whose Rfam matching is gapped": sum(
                1 for r in self.rdgs if r.get("nocoord") and not rr(r["mS"])),
            "gap decision realigned by gap filling": sum((w[0] in ca) if w[0] else (w[1] in cb) for w in self.gap_decided),
        }
        return out


def gap_fill(anchors, La, Lb, fixedA, fixedB, baseA, baseB, scores, ends=False):
    """Global alignment of each segment between consecutive anchors (Algorithm 5 line 7); residues fixed as
    concordant gaps take no part. Residues before the first and after the last anchor stay gaps, unless ends=True
    (then these two end segments are also aligned, with free end gaps)."""
    out = []
    bounds = [(0, 0)] + list(anchors) + [(La + 1, Lb + 1)]
    for t in range(len(bounds) - 1):
        (i0, j0), (i1, j1) = bounds[t], bounds[t + 1]
        a = [i for i in range(i0 + 1, i1) if i not in fixedA]
        b = [j for j in range(j0 + 1, j1) if j not in fixedB]
        if not a or not b:
            continue
        lead, trail = t == 0, t == len(bounds) - 2
        if (lead or trail) and not ends:
            continue
        for u, v in align("".join(baseA.get(i, "N") for i in a), "".join(baseB.get(j, "N") for j in b),
                          lead, trail, scores):
            out.append((a[u], b[v]))
    return out


def align(s, t, free_lead, free_trail, scores):
    """Gotoh affine-gap global alignment; returns aligned index pairs. Gap of length L costs open + extend * L."""
    ma, mi, go, ge = scores
    n, m = len(s), len(t)
    NEG = float("-inf")
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]   # s[i-1] against a gap
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]   # t[j-1] against a gap
    M[0][0] = 0.0
    for i in range(1, n + 1):
        X[i][0] = 0.0 if free_lead else -(go + ge * i)
    for j in range(1, m + 1):
        Y[0][j] = 0.0 if free_lead else -(go + ge * j)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sc = ma if s[i - 1] == t[j - 1] and s[i - 1] in "ACGU" else mi
            M[i][j] = sc + max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            X[i][j] = max(M[i - 1][j] - go - ge, X[i - 1][j] - ge, Y[i - 1][j] - go - ge)
            Y[i][j] = max(M[i][j - 1] - go - ge, Y[i][j - 1] - ge, X[i][j - 1] - go - ge)
    # end cell: (n, m), or with free trailing gaps the best cell on the last row or column
    best = (max(M[n][m], X[n][m], Y[n][m]), n, m)
    if free_trail:
        for i in range(n + 1):
            v = max(M[i][m], X[i][m], Y[i][m])
            if v > best[0]:
                best = (v, i, m)
        for j in range(m + 1):
            v = max(M[n][j], X[n][j], Y[n][j])
            if v > best[0]:
                best = (v, n, j)
    _, i, j = best
    st = max((M[i][j], 0), (X[i][j], 1), (Y[i][j], 2), key=lambda z: (z[0], -z[1]))[1]
    pairs = []
    while i > 0 and j > 0:
        if st == 0:
            pairs.append((i - 1, j - 1))
            prev = (M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            i, j = i - 1, j - 1
            st = max(range(3), key=lambda z: (prev[z], -z))
        elif st == 1:
            cand = (M[i - 1][j] - go - ge, X[i - 1][j] - ge, Y[i - 1][j] - go - ge)
            i -= 1
            st = max(range(3), key=lambda z: (cand[z], -z))
        else:
            cand = (M[i][j - 1] - go - ge, Y[i][j - 1] - ge, X[i][j - 1] - go - ge)
            j -= 1
            st = (0, 2, 1)[max(range(3), key=lambda z: (cand[z], -z))]
    return pairs[::-1]


def swap(x: PairInput):
    """The same pair with A and B exchanged (symmetry check)."""
    sw = lambda Z: {(b, a) for a, b in Z}
    return PairInput(x.Lb, x.La, sw(x.S), sw(x.T), {(b, a): v for (a, b), v in x.dist.items()}, x.bpB, x.bpA,
                     x.baseB, x.baseA, sw(x.R), x.pair_id, set(x.noB), set(x.noA))
