"""Step d2: structure checks, one structure per sequence, species, pairs.

(a)     a structure (= its trimmed region) is discarded if it contains a modified nucleotide (RCSB entity sequence;
        confirmed from the mmCIF residue names when staging) or if none of its residues has coordinates (RCSB
        unobserved ranges). Structures in which only some residues lack coordinates are kept.
(b)     one structure per distinct sequence (per family): lowest resolution value (none reported -> last), then more
        residues with coordinates, then copy, then PDB ID and chain.
(c)     species = species-rank ancestor (NCBI Taxonomy) of the taxon of every seed row with this sequence (Rfam only);
        taxa under 'other sequences' (28384) or 'unclassified sequences' (12908) name no organism.
(d)     pairs: same family, different sequences, no species in common, different PDB entries.
Outputs (outputs/d2/): structures.tsv, structures_selected.tsv, structures_not_selected.tsv, pairs.tsv,
        to_stage.tsv, missing_taxa.txt, summary.json
"""
import collections
import itertools
import os
import re

import common as C

NO_NAME_ROOTS = {"28384", "12908"}


def ranges(txt):
    return [tuple(int(x) for x in seg.split("-")) for seg in filter(None, (txt or "").split(";"))]


def load_taxonomy():
    parent, rank, name, merged = {}, {}, {}, {}
    for line in open(os.path.join(C.TAXDIR, "nodes.dmp")):
        p = [x.strip() for x in line.split("|")]
        parent[p[0]], rank[p[0]] = p[1], p[2]
    for line in open(os.path.join(C.TAXDIR, "names.dmp")):
        p = [x.strip() for x in line.split("|")]
        if p[3] == "scientific name":
            name[p[0]] = p[1]
    for line in open(os.path.join(C.TAXDIR, "merged.dmp")):
        p = [x.strip() for x in line.split("|")]
        merged[p[0]] = p[1]
    return parent, rank, name, merged


def species_of(tax, T):
    parent, rank, name, merged = T
    tax = merged.get(tax, tax)
    if tax not in parent:
        return "", "taxon not in NCBI taxonomy"
    sp, x, seen = "", tax, []
    while x != "1" and x in parent:
        seen.append(x)
        if rank[x] == "species" and not sp:
            sp = x
        x = parent[x]
    if NO_NAME_ROOTS & set(seen):
        return "", f"no organism named (NCBI taxon {tax})"
    if not sp:
        return "", "no species-rank ancestor"
    return sp, ""


def main():
    d = C.outdir("d2")
    meta = {(c["family"], c["pdb_id"], c["chain"]): c for c in C.read_tsv(os.path.join(C.D0, "map_chains.tsv"))}
    rows = []
    for m in C.read_tsv(os.path.join(C.OUT, "d1", "matches.tsv")):
        c = meta[(m["family"], m["pdb_id"], m["chain"])]
        a, b = int(m["start"]), int(m["end"])
        mods = [p for p in filter(None, c["modified_positions"].split(";")) if a <= int(p.split(":")[0]) <= b]
        unobs = sum(max(0, min(b, y) - max(a, x) + 1) for x, y in ranges(c["unobserved"]))
        m.update(method=c["method"], resolution=c["resolution"], release_date=c["release_date"],
                 modified_in_region=";".join(mods), region_length=b - a + 1, residues_with_coordinates=b - a + 1 - unobs,
                 status="excluded: modified nucleotide" if mods
                 else "excluded: no residue has coordinates" if unobs >= b - a + 1 else "ok")
        rows.append(m)
    C.write_tsv(f"{d}/structures.tsv", rows)
    structs = [s for s in rows if s["status"] == "ok"]

    T = load_taxonomy()
    acc_tax = {r["accession"]: r["ncbi_id"] for r in C.read_tsv(os.path.join(C.OUT, "d1", "row_taxa.tsv"))}
    missing = set()
    for s in structs:
        taxa, sps, probs = [], set(), []
        for rid in s["rows_same_sequence"].split(";"):
            m = re.match(r"^URS[0-9A-F]+_(\d+)/", rid)
            tax = m.group(1) if m else acc_tax.get(rid.split("/")[0], "")
            if not tax and not m:
                missing.add(rid.split("/")[0])
            sp, why = species_of(tax, T) if tax else ("", "no taxon for the seed row")
            taxa.append(tax)
            (sps.add(sp) if sp else probs.append(why))
        s.update(taxa=";".join(taxa), species_taxon=";".join(sorted(sps)),
                 species_name=";".join(T[2].get(x, x) for x in sorted(sps)),
                 species_problem="" if sps else "; ".join(sorted(set(probs))))
    with open(f"{d}/missing_taxa.txt", "w") as f:
        f.write("\n".join(sorted(missing)) + ("\n" if missing else ""))

    def rank_key(s):
        res = float(s["resolution"]) if s["resolution"] else float("inf")
        return (res, -int(s["residues_with_coordinates"]), int(s["copy"]), s["pdb_id"], s["chain"])
    groups = collections.defaultdict(list)
    for s in structs:
        groups[(s["family"], s["sequence"])].append(s)
    selected, not_selected = [], []
    for _, lst in sorted(groups.items()):
        lst.sort(key=rank_key)
        selected.append(lst[0])
        not_selected += [dict(x, reason=f"same sequence as {lst[0]['pdb_id']}_{lst[0]['chain']}") for x in lst[1:]]
    for i, s in enumerate(sorted(selected, key=lambda s: (s["family"], s["pdb_id"], s["chain"], int(s["start"]))), 1):
        s["structure_id"] = f"S{i:05d}"
    by_fam = collections.defaultdict(list)
    for s in selected:
        if s["species_taxon"]:
            by_fam[s["family"]].append(s)
    pairs = []
    for fam, lst in sorted(by_fam.items()):
        for a, b in itertools.combinations(sorted(lst, key=lambda s: s["structure_id"]), 2):
            if set(a["species_taxon"].split(";")) & set(b["species_taxon"].split(";")) or a["pdb_id"] == b["pdb_id"]:
                continue
            pairs.append(dict(pair_id=f"P{len(pairs) + 1:05d}", family=fam, a=a["structure_id"], b=b["structure_id"],
                              a_pdb_chain=f"{a['pdb_id']}_{a['chain']}", b_pdb_chain=f"{b['pdb_id']}_{b['chain']}",
                              a_species=a["species_name"], b_species=b["species_name"]))
    fields = list(selected[0]) if selected else []
    C.write_tsv(f"{d}/structures_selected.tsv", selected, fields)
    C.write_tsv(f"{d}/structures_not_selected.tsv", not_selected, fields + ["reason"])
    C.write_tsv(f"{d}/pairs.tsv", pairs)
    in_pairs = {x for p in pairs for x in (p["a"], p["b"])}
    stage = [s for s in selected if s["structure_id"] in in_pairs]
    C.write_tsv(f"{d}/to_stage.tsv", stage, ["structure_id", "family", "pdb_id", "chain", "start", "end", "row_id",
                                             "sequence", "region_length", "residues_with_coordinates"])
    summ = dict(matched=len(rows), status=collections.Counter(r["status"] for r in rows),
                ok=len(structs), ok_families=len({s["family"] for s in structs}),
                sequences=len(selected), sequence_families=len({s["family"] for s in selected}),
                with_species=sum(bool(s["species_taxon"]) for s in selected),
                species_problems=collections.Counter(s["species_problem"] for s in selected if s["species_problem"]),
                missing_taxa=len(missing), pairs=len(pairs), pair_families=len({p["family"] for p in pairs}),
                structures_in_pairs=len(in_pairs), entries_in_pairs=len({s["pdb_id"] for s in stage}),
                pairs_by_family=collections.Counter(p["family"] for p in pairs).most_common())
    C.write_json(f"{d}/summary.json", summ)
    print(summ)


if __name__ == "__main__":
    main()
