"""Step d3a (gemmi 0.7.5): stage one structure = mmCIF first model, first alternate location, the chain's polymer
residues whose label_seq_id lies in the matched region, written as a PDB file with chain A and residue number = seed
position (label_seq_id - start + 1). Check: every staged residue is A/C/G/U and equals the expected sequence letter.
Usage: python d3_stage.py <to_stage.tsv> <task index (1-based)> <cif_dir> <out_dir>
Writes <out_dir>/PDB/<sid>.pdb, <out_dir>/meta/<sid>.residues.tsv, <out_dir>/meta/<sid>.status.tsv"""
import csv, hashlib, os, sys
import gemmi

STD = {"A", "C", "G", "U"}
tsv, idx, cif_dir, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
j = list(csv.DictReader(open(tsv), delimiter="\t"))[idx - 1]
sid, pdb, ch = j["structure_id"].lower(), j["pdb_id"], j["chain"]
a, b, seq = int(j["start"]), int(j["end"]), j["sequence"]
os.makedirs(f"{out}/PDB", exist_ok=True); os.makedirs(f"{out}/meta", exist_ok=True)
st = gemmi.read_structure(f"{cif_dir}/{pdb}.cif.gz")
st.setup_entities()
st.remove_alternative_conformations()
new, m, nc = gemmi.Structure(), gemmi.Model("1"), gemmi.Chain("A")
new.name = sid
problems, seen, rmap = [], set(), []
for chain in st[0]:
    if chain.name != ch:
        continue
    for r in chain:
        if r.entity_type != gemmi.EntityType.Polymer or r.label_seq is None or not a <= r.label_seq <= b:
            continue
        pos = r.label_seq - a + 1
        if pos in seen:
            continue
        seen.add(pos)
        if r.name not in STD:
            problems.append(f"{pos}:{r.name} not A/C/G/U")
        elif r.name != seq[pos - 1]:
            problems.append(f"{pos}:{r.name}!={seq[pos - 1]}")
        rr = r.clone(); rr.seqid = gemmi.SeqId(pos, " "); rr.het_flag = "A"
        nc.add_residue(rr)
        rmap.append((pos, r.label_seq, f"{r.seqid.num}{r.seqid.icode.strip()}", r.name, len(r)))
m.add_chain(nc); new.add_model(m); new.setup_entities()
path = f"{out}/PDB/{sid}.pdb"
opt = gemmi.PdbWriteOptions(minimal=True); opt.ter_records = True
new.write_pdb(path, opt)
n = len(seen)
status = "ok" if n and not problems else ("no residues" if not n else "check failed: " + ";".join(problems[:5]))
with open(f"{out}/meta/{sid}.residues.tsv", "w") as f:
    f.write("structure_id\tseed_pos\tlabel_seq_id\tauth\tresname\tatoms\n")
    f.writelines(f"{j['structure_id']}\t{p}\t{l}\t{au}\t{nm}\t{na}\n" for p, l, au, nm, na in rmap)
with open(f"{out}/meta/{sid}.status.tsv", "w") as f:
    f.write("structure_id\tpdb_id\tchain\tstart\tend\tregion_length\tstaged_residues\tstatus\tsha256\n")
    f.write(f"{j['structure_id']}\t{pdb}\t{ch}\t{a}\t{b}\t{b - a + 1}\t{n}\t{status}\t{hashlib.sha256(open(path, 'rb').read()).hexdigest()}\n")
print(sid, pdb, ch, n, status)
