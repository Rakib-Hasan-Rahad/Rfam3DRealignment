"""Step d1: candidate chains, removal of ambiguous letters, BLASTN identity check and trimming, one seed row per region.

(a)     candidate chains = Rfam PDB-map chains of each family that are in the PDB and are RNA (polyribonucleotide).
(b)     removed: seed rows with any IUPAC code; chains with N or X anywhere in their full sequence.
(c)     BLASTN (-task blastn) of every remaining seed row (gaps removed) against the remaining chains of its family.
        A hit is accepted only if identity = 100 %, alignment length = seed length, seed 1..L, 0 gaps, plus strand.
        Trimming = BLAST's chain start..end. Safety check: chain[start..end] must equal the seed letter for letter,
        otherwise the hit is rejected (logged). Cross-check: an exact text search must find the same places.
        Copies: a seed matching several places of one chain gives several structures (copy 1, 2, ...).
(d)     several seed rows on one place: identical gapped rows -> first row ID; else the row whose #=GR tag names the
        chain; else the place is not used.
Outputs (outputs/d1/): matches.tsv, excluded_chains.tsv, removed_rows.tsv, removed_chains.tsv, rejected_hits.tsv,
        places_not_used.tsv, summary.json
"""
import collections
import os
import subprocess
import tempfile

import common as C


def blast(rows, chains, work):
    q, s = os.path.join(work, "q.fa"), os.path.join(work, "s.fa")
    rid, cid = list(rows), list(chains)
    with open(q, "w") as f:
        f.writelines(f">r{i}\n{rows[k]}\n" for i, k in enumerate(rid))
    with open(s, "w") as f:
        f.writelines(f">c{i}\n{chains[k]}\n" for i, k in enumerate(cid))
    subprocess.run([os.path.join(C.BLAST, "makeblastdb"), "-in", s, "-dbtype", "nucl", "-out", os.path.join(work, "db")],
                   check=True, capture_output=True)
    out = subprocess.run([os.path.join(C.BLAST, "blastn"), "-task", "blastn", "-query", q, "-db", os.path.join(work, "db"),
                          "-max_target_seqs", "100000", "-num_threads", "8",
                          "-outfmt", "6 qseqid sseqid pident length qlen qstart qend sstart send gaps"],
                         check=True, capture_output=True, text=True).stdout
    hits = set()
    for line in out.splitlines():
        qi, si, pid, ln, ql, qs, qe, ss, se, gp = line.split("\t")
        if float(pid) == 100 and int(ln) == int(ql) and qs == "1" and int(qe) == int(ql) and gp == "0" and int(ss) < int(se):
            hits.add((rid[int(qi[1:])], cid[int(si[1:])], int(ss), int(se)))
    return hits


def exact(rows, chains):
    out = set()
    for k, r in rows.items():
        for c, s in chains.items():
            i = s.find(r)
            while i >= 0:
                out.add((k, c, i + 1, i + len(r)))
                i = s.find(r, i + 1)
    return out


def main():
    d = C.outdir("d1")
    rows_by_fam, gapped, tags, removed_rows = collections.defaultdict(dict), {}, {}, []
    for r in C.read_tsv(os.path.join(C.D0, "seed_rows.tsv.gz")):
        gapped[(r["family"], r["row_id"])] = r["gapped"]
        tags[(r["family"], r["row_id"])] = set(r["pdb_tags"].split(";")) - {""}
        if set(r["ungapped"]) - C.STD:
            removed_rows.append(dict(family=r["family"], row_id=r["row_id"],
                                     letters="".join(sorted(set(r["ungapped"]) - C.STD))))
        else:
            rows_by_fam[r["family"]][r["row_id"]] = r["ungapped"]
    chains_by_fam, excluded, removed_chains = collections.defaultdict(dict), [], []
    for c in C.read_tsv(os.path.join(C.D0, "map_chains.tsv")):
        key = f"{c['pdb_id']}_{c['chain']}"
        why = ("obsolete PDB entry (superseded or withdrawn since Rfam 15.1)" if c["entry_in_rcsb"] == "no" or c["in_seqres"] == "no"
               else "" if c["poly_type"] == "polyribonucleotide" else f"not RNA ({c['poly_type'] or 'unknown type'})")
        if why:
            excluded.append(dict(family=c["family"], pdb_id=c["pdb_id"], chain=c["chain"], reason=why))
        elif set(c["seqres"]) & C.PDB_AMBIGUOUS:
            removed_chains.append(dict(family=c["family"], pdb_id=c["pdb_id"], chain=c["chain"],
                                       N=c["seqres"].count("N"), X=c["seqres"].count("X")))
        else:
            chains_by_fam[c["family"]][key] = c["seqres"]
    work_root = tempfile.mkdtemp(prefix="blast_")      # BLAST needs a path without spaces
    matches, rejected, not_used, agree = [], [], [], collections.Counter()
    for fam in sorted(chains_by_fam):
        rows, chains = rows_by_fam.get(fam, {}), chains_by_fam[fam]
        if not rows:
            continue
        work = os.path.join(work_root, fam)
        os.makedirs(work)
        hits = blast(rows, chains, work)
        ok = set()
        for h in hits:
            rid, k, a, b = h
            if chains[k][a - 1:b] == rows[rid]:
                ok.add(h)
            else:
                rejected.append(dict(family=fam, row_id=rid, chain=k, start=a, end=b, reason="chain[start..end] != seed"))
        ex = exact(rows, chains)
        agree["blast_and_exact"] += len(ok & ex)
        agree["blast_only"] += len(ok - ex)
        agree["exact_only"] += len(ex - ok)
        place = collections.defaultdict(list)
        for rid, k, a, b in ok:
            place[(k, a, b)].append(rid)
        for (k, a, b), rids in sorted(place.items()):
            rids = sorted(rids)
            chosen, basis = None, ""
            if len({gapped[(fam, x)] for x in rids}) == 1:
                chosen, basis = rids[0], "single row" if len(rids) == 1 else "identical gapped rows"
            else:
                tag = k.split("_", 1)[0].upper() + "_" + k.split("_", 1)[1]
                tagged = [x for x in rids if tag in tags[(fam, x)]]
                if len(tagged) == 1:
                    chosen, basis = tagged[0], "#=GR tag names this chain"
            if not chosen:
                not_used.append(dict(family=fam, chain=k, start=a, end=b, rows=";".join(rids)))
                continue
            pdb, ch = k.split("_", 1)
            matches.append(dict(family=fam, pdb_id=pdb, chain=ch, start=a, end=b, chain_length=len(chains[k]),
                                trimmed="no" if (a == 1 and b == len(chains[k])) else "yes", row_id=chosen,
                                rows_same_sequence=";".join(rids), row_choice=basis, sequence=chains[k][a - 1:b]))
    copies = collections.Counter()
    for m in sorted(matches, key=lambda m: (m["family"], m["pdb_id"], m["chain"], m["row_id"], m["start"])):
        copies[(m["family"], m["pdb_id"], m["chain"], m["row_id"])] += 1
        m["copy"] = copies[(m["family"], m["pdb_id"], m["chain"], m["row_id"])]
    C.write_tsv(f"{d}/matches.tsv", matches, ["family", "pdb_id", "chain", "copy", "start", "end", "chain_length", "trimmed",
                                             "row_id", "rows_same_sequence", "row_choice", "sequence"])
    C.write_tsv(f"{d}/excluded_chains.tsv", excluded, ["family", "pdb_id", "chain", "reason"])
    C.write_tsv(f"{d}/removed_rows.tsv", removed_rows, ["family", "row_id", "letters"])
    C.write_tsv(f"{d}/removed_chains.tsv", removed_chains, ["family", "pdb_id", "chain", "N", "X"])
    C.write_tsv(f"{d}/rejected_hits.tsv", rejected, ["family", "row_id", "chain", "start", "end", "reason"])
    C.write_tsv(f"{d}/places_not_used.tsv", not_used, ["family", "chain", "start", "end", "rows"])
    fam_chain = {k for f, ch in chains_by_fam.items() for k in ch}
    summ = dict(
        map_chains_excluded=collections.Counter(e["reason"] for e in excluded),
        rna_chain_entries=sum(len(v) for v in chains_by_fam.values()) + len(removed_chains),
        seed_rows_removed_iupac=len(removed_rows),
        chain_entries_removed_N_or_X=len(removed_chains),
        distinct_chains_removed_N_or_X=len({(r["pdb_id"], r["chain"]) for r in removed_chains}),
        clean_chain_entries=sum(len(v) for v in chains_by_fam.values()), distinct_clean_chains=len(fam_chain),
        blast_hits_rejected_by_safety_check=len(rejected), blast_vs_exact=agree,
        places_not_used=len(not_used), matches=len(matches), families_with_matches=len({m["family"] for m in matches}),
        trimmed=sum(m["trimmed"] == "yes" for m in matches), copies_gt1=sum(m["copy"] > 1 for m in matches),
        row_choice=collections.Counter(m["row_choice"] for m in matches))
    C.write_json(f"{d}/summary.json", summ)
    print(summ)


if __name__ == "__main__":
    main()
