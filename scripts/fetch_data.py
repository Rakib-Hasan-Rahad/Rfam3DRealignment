"""Download the release archives and unpack them into inputs/ and outputs/.

outputs_large.tar.gz  (133 MB)  outputs/d3/PDB (structures as staged), outputs/d5/aln (STAR3D alignments with superposed
                                coordinates), outputs/d0/map_chains.tsv and rcsb_entries.json.gz (PDB snapshot).
                                Needed to rerun steps a1-a6.
inputs.tar.gz         (162 MB)  inputs/rfam (Rfam 15.1 files), inputs/pdb (PDB sequences), inputs/taxonomy (NCBI Taxonomy),
                                inputs/rcsb_modelserver (RCSB models used by the checks). Needed only to rebuild the
                                dataset (steps d0-d6).

Usage: python scripts/fetch_data.py            outputs_large.tar.gz only
       python scripts/fetch_data.py --all      both archives
Each archive is checked against its SHA-256 before it is unpacked. Files already present are overwritten.
"""
import hashlib
import os
import sys
import tarfile
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
URL = "https://github.com/Rakib-Hasan-Rahad/Rfam3DRealignment/releases/download/v1.0.0/"
ARCHIVES = {
    "outputs_large.tar.gz": "795f6ee4c82350db55a736f77abe458e80fca19dcbef59068d91e4502ddf07dc",
    "inputs.tar.gz": "a202c2acd54a6dec8d3622d18a08c94fb1ac495987ab79f7541c026efa62518d",
}


def download(name):
    path = os.path.join(ROOT, name)
    if not os.path.exists(path):
        print(f"downloading {name} ...", flush=True)
        urllib.request.urlretrieve(URL + name, path + ".part")
        os.replace(path + ".part", path)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    if h.hexdigest() != ARCHIVES[name]:
        os.remove(path)
        sys.exit(f"{name}: SHA-256 mismatch; the file was removed, run the script again")
    return path


def unpack(path):
    with tarfile.open(path) as t:
        for m in t.getmembers():
            target = os.path.realpath(os.path.join(ROOT, m.name))
            if not m.isfile() or not m.name.startswith(("inputs/", "outputs/")) or not target.startswith(ROOT + os.sep):
                sys.exit(f"unexpected entry in {path}: {m.name}")
        t.extractall(ROOT, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
        print(f"unpacked {len(t.getmembers())} files from {os.path.basename(path)}")


def main():
    names = ["outputs_large.tar.gz"] + (["inputs.tar.gz"] if "--all" in sys.argv[1:] else [])
    for name in names:
        path = download(name)
        unpack(path)
        os.remove(path)


if __name__ == "__main__":
    main()
