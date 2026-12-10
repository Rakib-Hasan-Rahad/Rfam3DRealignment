"""Step d0: input snapshot = Rfam 15.1 seed rows and consensus structures, Rfam's PDB map, wwPDB sequences and RCSB
entry metadata (GraphQL). Run once on 5 Dec 2026; its outputs in outputs/d0/ are the snapshot every later step reads.
Running it again queries the current RCSB and refuses to overwrite the snapshot unless --refresh is given.

Outputs (outputs/d0/):
  seed_rows.tsv.gz   family, row_id, gapped, ungapped, length, ambiguous (IUPAC codes present), pdb_tags (#=GR ..._SS)
  ss_cons.tsv        family, ss_cons
  map_chains.tsv     every (family, pdb_id, chain) in Rfam.pdb.gz with its PDB sequence and RCSB entity data
  rcsb_entries.json.gz  raw RCSB GraphQL answers (kept for reproducibility)
  summary.json
No PDB organism or description field is requested or used.
"""
import collections
import gzip
import json
import os
import re
import subprocess
import sys
import time

import common as C

GQL = "https://data.rcsb.org/graphql"
QUERY = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id exptl{method}
rcsb_entry_info{resolution_combined} rcsb_accession_info{initial_release_date}
polymer_entities{rcsb_polymer_entity_container_identifiers{entity_id auth_asym_ids}
entity_poly{type pdbx_seq_one_letter_code pdbx_seq_one_letter_code_can}
polymer_entity_instances{rcsb_polymer_entity_instance_container_identifiers{auth_asym_id asym_id}
rcsb_polymer_instance_feature{type feature_positions{beg_seq_id end_seq_id}}}}}}"""


def parse_seed():
    rows, ss, tags = [], {}, collections.defaultdict(list)
    fam, seqs, order = None, {}, []
    for line in gzip.open(C.SEED, "rt", encoding="latin-1"):
        if line.startswith("#=GF AC"):
            fam = line.split()[2]
        elif line.startswith("#=GC SS_cons"):
            ss[fam] = ss.get(fam, "") + line.split()[2]
        elif line.startswith("#=GR "):
            p = line.split()
            if len(p) >= 4 and re.match(r"^[0-9][0-9A-Za-z]{3}_[0-9A-Za-z]+_SS$", p[2]):
                tags[(fam, p[1])].append(p[2][:-3])
        elif line.startswith("//"):
            for rid in order:
                g = seqs[rid]
                u = "".join(c for c in g if c.isalpha())
                rows.append(dict(family=fam, row_id=rid, gapped=g, ungapped=u, length=len(u),
                                 ambiguous="yes" if set(u) - C.STD else "no"))
            fam, seqs, order = None, {}, []
        elif line.strip() and not line.startswith("#"):
            rid, s = line.split()
            if rid not in seqs:
                order.append(rid)
                seqs[rid] = ""
            seqs[rid] += s
    for r in rows:
        r["pdb_tags"] = ";".join(sorted(set(tags.get((r["family"], r["row_id"]), []))))
    return rows, ss


def parse_seqres():
    seq, mol = {}, {}
    cur = None
    for line in gzip.open(C.SEQRES, "rt"):
        if line.startswith(">"):
            p = line[1:].split()
            cur = p[0]
            mol[cur] = p[1].replace("mol:", "")
        else:
            seq[cur] = line.strip()
    return seq, mol


def fetch_rcsb(ids):
    out = {}
    ids = sorted(ids)
    for i in range(0, len(ids), 150):
        batch = ids[i:i + 150]
        body = json.dumps({"query": QUERY, "variables": {"ids": [x.upper() for x in batch]}}).encode()
        for attempt in range(5):
            try:  # curl: this Python build has no CA certificates
                res = subprocess.run(["curl", "-sS", "--fail", "-H", "Content-Type: application/json",
                                      "--data-binary", "@-", GQL], input=body, capture_output=True, timeout=180)
                if res.returncode:
                    raise RuntimeError(res.stderr.decode()[:200])
                data = json.loads(res.stdout)
                break
            except Exception as e:  # retry transient network errors
                if attempt == 4:
                    raise
                time.sleep(5 * (attempt + 1))
        for e in (data.get("data") or {}).get("entries") or []:
            if e:
                out[e["rcsb_id"].lower()] = e
        print(f"  RCSB {min(i + 150, len(ids))}/{len(ids)}", flush=True)
    return out


def tokens(code):
    """pdbx_seq_one_letter_code -> list of residue tokens ('A' or 'PSU' for '(PSU)')."""
    code = code.replace("\n", "")
    return [m.group(1) or m.group(2) for m in re.finditer(r"\(([^)]+)\)|([A-Za-z])", code)]


def main():
    d = C.outdir("d0")
    if os.path.exists(f"{d}/map_chains.tsv") and "--refresh" not in sys.argv:
        sys.exit("outputs/d0 holds the snapshot of 5 Dec 2026; use --refresh to replace it with current RCSB data")
    rows, ss = parse_seed()
    C.write_tsv(f"{d}/seed_rows.tsv.gz", rows, ["family", "row_id", "length", "ambiguous", "pdb_tags", "ungapped", "gapped"])
    C.write_tsv(f"{d}/ss_cons.tsv", [dict(family=f, ss_cons=s) for f, s in sorted(ss.items())])
    seq, mol = parse_seqres()
    fam_map = []
    for line in gzip.open(C.RFAM_PDB, "rt"):
        x = line.rstrip("\n").split("\t")
        if x and x[0].startswith("RF"):
            fam_map.append((x[0], x[1].lower(), x[2]))
    fam_map = sorted(set(fam_map))
    entries = {p for _, p, _ in fam_map}
    print(f"seed rows {len(rows)}; families with SS_cons {len(ss)}; map rows {len(fam_map)}; entries {len(entries)}")
    meta = fetch_rcsb(entries)
    with gzip.open(f"{d}/rcsb_entries.json.gz", "wt") as f:
        json.dump(meta, f)
    chains = []
    for fam, pdb, ch in fam_map:
        k = f"{pdb}_{ch}"
        r = dict(family=fam, pdb_id=pdb, chain=ch, in_seqres="yes" if k in seq else "no", seqres_mol=mol.get(k, ""),
                 seqres=seq.get(k, ""), seqres_length=len(seq.get(k, "")))
        e = meta.get(pdb)
        r["entry_in_rcsb"] = "yes" if e else "no"
        if e:
            r["method"] = ";".join(sorted({m["method"] for m in e.get("exptl") or []}))
            res = (e.get("rcsb_entry_info") or {}).get("resolution_combined")
            r["resolution"] = res[0] if res else ""
            r["release_date"] = ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
            for pe in e.get("polymer_entities") or []:
                ids = pe["rcsb_polymer_entity_container_identifiers"]
                if ch not in (ids.get("auth_asym_ids") or []):
                    continue
                ep = pe.get("entity_poly") or {}
                tok = tokens(ep.get("pdbx_seq_one_letter_code") or "")
                r["entity_id"] = ids["entity_id"]
                r["poly_type"] = ep.get("type", "")
                r["seq_can"] = (ep.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
                r["modified_positions"] = ";".join(f"{i}:{t}" for i, t in enumerate(tok, 1)
                                                   if len(t) > 1 and t not in ("UNK", "N"))
                r["unknown_positions"] = ";".join(f"{i}:{t}" for i, t in enumerate(tok, 1) if t in ("UNK", "N", "X"))
                for inst in pe.get("polymer_entity_instances") or []:
                    if inst["rcsb_polymer_entity_instance_container_identifiers"]["auth_asym_id"] != ch:
                        continue
                    segs = []
                    for ft in inst.get("rcsb_polymer_instance_feature") or []:
                        if ft["type"] == "UNOBSERVED_RESIDUE_XYZ":
                            segs += [f"{p['beg_seq_id']}-{p['end_seq_id']}" for p in ft["feature_positions"]]
                    r["unobserved"] = ";".join(segs)
        chains.append(r)
    fields = ["family", "pdb_id", "chain", "in_seqres", "seqres_mol", "entry_in_rcsb", "entity_id", "poly_type",
              "method", "resolution", "release_date", "seqres_length", "modified_positions", "unknown_positions",
              "unobserved", "seqres", "seq_can"]
    C.write_tsv(f"{d}/map_chains.tsv", chains, fields)
    cnt = collections.Counter((r["in_seqres"], r.get("poly_type", "")) for r in chains)
    summ = dict(seed_rows=len(rows), seed_rows_ambiguous=sum(r["ambiguous"] == "yes" for r in rows),
                families_ss_cons=len(ss), map_rows=len(fam_map), map_entries=len(entries),
                rcsb_entries_returned=len(meta), map_chain_status={f"{a}|{b}": n for (a, b), n in cnt.items()})
    C.write_json(f"{d}/summary.json", summ)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
