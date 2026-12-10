# Rfam3DRealignment

Rfam seed alignments compared with RNA 3D structures. For pairs of RNAs from the same Rfam family whose 3D structures
are known, the Rfam seed alignment is compared with the STAR3D structural alignment. Every residue that the two
alignments match differently is resolved with base pairing and spatial proximity, and a refined alignment is built.

**Website:** https://rakib-hasan-rahad.github.io/Rfam3DRealignment/ lets you browse every pair: the three alignments,
the evidence for each decision, and the two structures superposed in 3D.

## 1. Dataset

| | Count |
|---|---|
| Rfam families (Rfam 15.1) | 12 |
| RNA 3D structures | 107 (103 PDB chains, 100 PDB entries) |
| candidate pairs | 805 |
| final pairs (with a STAR3D alignment that passes both pair filters) | 696 |

Each structure's sequence is an Rfam 15.1 seed sequence, letter for letter. Everything is in [`dataset/`](dataset/),
and [`dataset/README.md`](dataset/README.md) gives the file formats and how the dataset was built.

| Path | Content |
|---|---|
| `dataset/structures.tsv` | one row per structure: Rfam family and seed sequence, PDB entry and chain, species, method, resolution |
| `dataset/pairs.tsv` | the 805 candidate pairs, with the two pair filters; `in_final_dataset = yes` for the 696 pairs |
| `dataset/structures/` | the 107 structures in PDB format (residues numbered as in the Rfam seed sequence) |
| `dataset/annotations/` | MC-Annotate base pairs of each structure |
| `dataset/star3d_alignments/` | the STAR3D alignment of each of the 696 pairs |

**Release archives.** Files too large for the repository are attached to release
[v1.0.0](https://github.com/Rakib-Hasan-Rahad/Rfam3DRealignment/releases/tag/v1.0.0).
`python3 scripts/fetch_data.py` downloads them, checks their SHA-256 and unpacks them in place.

| Archive | Content | Needed for |
|---|---|---|
| `outputs_large.tar.gz` (133 MB) | STAR3D alignments with superposed coordinates (`outputs/d5/aln`), the structures as staged (`outputs/d3/PDB`), the PDB snapshot (`outputs/d0`) | rerunning the analysis (steps a1–a6) |
| `inputs.tar.gz` (162 MB) | Rfam 15.1 files, PDB sequences, NCBI Taxonomy, RCSB models of each chain | rebuilding the dataset (steps d0–d6) |

## 2. Results

Totals over the 696 pairs (all tables: [`outputs/tables/tables.md`](outputs/tables/tables.md)).

| | Rfam | STAR3D | Refined |
|---|---|---|---|
| residue–residue matchings | 58,539 | 54,147 | 58,214 |
| base pairs of RNA A kept in RNA B (of 21,997) | 16,953 | 16,987 | 17,209 |
| canonical / non-canonical | 13,657 / 3,296 | 13,549 / 3,438 | 13,788 / 3,421 |
| median distance of matched residues (Å) | 1.929 | 1.811 | 1.884 |

The two alignments match 27,830 residues differently (RDGs). Of these, 5,229 were resolved for Rfam and 7,269 for
STAR3D. Another 9,434 had equal support and stayed unresolved. The remaining 5,898 involve residues without coordinates
and keep Rfam's matching. The refined alignments change 514 of the 696 pairs. They keep more base pairs than Rfam in
153 pairs and fewer in 8.

## 3. Method

For each pair (RNA A, RNA B):

1. **Matchings.** Every residue gets one matching in the Rfam alignment and one in the STAR3D alignment: a residue of
   the other RNA, or a gap. Matchings found by both alignments are concordant.
2. **RDGs.** A residue whose two matchings differ forms a related discordant group (RDG). It is *paired* if it, or a
   residue it is matched to, forms a base pair (MC-Annotate). Otherwise it is *unpaired*. It is *gapped* if one of the
   two matchings is a gap.
3. **Paired RDGs.** Each base-pairing partner gives one support. The support goes through the matching pair that keeps
   a base pair in both RNAs: isosteric pairs are preferred, then the smallest summed distance.
4. **Unpaired RDGs.** Ungapped: the matching whose residues are closer in STAR3D's superposition gets the support.
   Gapped: the residue matching gets support only if its distance is below c = 5.126 Å. This cut-off is the 95th
   percentile of the distances of concordant matchings.
5. **Decision.** Higher support wins. Equal support, including 0 : 0, leaves the RDG unresolved. Conflicts between
   winners are removed: winners with a paired origin are kept first, then the shorter distance.
6. **Refined alignment.** The anchors are the winning matchings, the Rfam consensus base pairs that are canonical in
   both sequences, and the concordant matchings. The residues between consecutive anchors are aligned again (global
   alignment, BLASTN scores).

Distances are the mean over corresponding atoms in STAR3D's superposition of the two structures. Residues without
coordinates cannot be measured: their RDGs are not counted and Rfam's matching is kept. The code of steps 1–6 is
[`scripts/rdg_core.py`](scripts/rdg_core.py). The settings are in [`scripts/config.py`](scripts/config.py).

## 4. Reproduce

**Requirements.** The analysis (steps a1–a6) needs only Python 3.9 or newer, with no extra packages; it was run with
Python 3.11. Rebuilding the dataset (steps d0–d6) also needs BLAST+ 2.17.0, gemmi 0.7.5 (`pip install -r
requirements.txt`), and STAR3D v1.2 (Java 8), which ships with MC-Annotate.

### 4.1 Check the results (about a minute)

```bash
git clone https://github.com/Rakib-Hasan-Rahad/Rfam3DRealignment
cd Rfam3DRealignment
python3 scripts/fetch_data.py        # outputs_large.tar.gz -> outputs/
python3 tests/test_toy_cases.py      # 13 toy cases of the algorithm
python3 scripts/a1_matchings.py      # matchings, residues and base pairs of every pair
python3 scripts/a2_resolve.py        # RDGs, their resolution and the refined alignments
python3 scripts/a3_evaluate.py       # base pairs kept and distances, per alignment
python3 scripts/a4_tables.py         # result tables
git status --short                   # no output = every result file was reproduced exactly
```

| Step | Output |
|---|---|
| a1 | `outputs/a1/`: matchings (Rfam and STAR3D), residues, MC-Annotate base pairs |
| a2 | `outputs/a2/rdg/` (every RDG with its support and outcome; the matching pair chosen for each partner), `outputs/a2/refined/` (refined alignments, per-pair summary, totals) |
| a3 | `outputs/a3/evaluation.tsv` and `.json` |
| a4 | `outputs/tables/` (`tables.md`, one TSV per table) |

Other settings can be tried without touching the main results. For example, `python3 scripts/a2_resolve.py
distance=c1` writes to a subfolder of `outputs/a2/refined/`. The options are listed in `scripts/config.py`.

### 4.2 Rebuild the dataset

Run `python3 scripts/fetch_data.py --all` first. The steps run in order; each writes `outputs/<step>/`.

| Step | Script | What it does |
|---|---|---|
| d0 | `d0_snapshot.py` | Rfam seed rows and consensus structures, Rfam's PDB map, PDB sequences and entry data. The snapshot was taken on 5 Dec 2026; the script will not overwrite it unless `--refresh` is given. |
| d1 | `d1_match.py` | BLASTN of each seed sequence against the PDB chains of its family; only full-length, 100% identity, gap-free hits are kept |
| d1b | `d1b_row_taxa.py <rfamseq.txt.gz>` | taxon of each matched seed row. It needs `rfamseq.txt.gz` from the Rfam 15.1 `database_files` (about 1 GB, not included); its output is in the repository. |
| d2 | `d2_structures.py` | one structure per sequence, species (NCBI Taxonomy), candidate pairs |
| d3 | `external/d3_stage_annotate.sh`, then `d3_collect.py` | structures extracted with gemmi (`d3_stage.py`) and annotated with MC-Annotate |
| d4 | `d4_guided_mca.py` | MC-Annotate files for STAR3D, with the Rfam canonical consensus pairs added |
| d5 | `external/d5_star3d.sh`, then `d5_filters.py` | STAR3D on every candidate pair, then the coverage and gap filters |
| d6 | `d6_checks.py` | checks against the RCSB model of every chain and against the seed sequences |

The two shell scripts in `scripts/external/` run the external tools. Their headers describe the folder they expect.

### 4.3 Dataset folder and website data

`python3 scripts/a5_export_dataset.py <folder>` writes the `dataset/` folder. It reads the family names from the
Rfam seed file, so it needs `fetch_data.py --all`. `python3 scripts/a6_site_data.py` writes the website data in
`site/data/`.

## 5. Repository layout

```
dataset/            the dataset (section 1)
scripts/            pipeline: d0-d6 build the dataset, a1-a6 analyse it
  rdg_core.py       the algorithm (matchings, RDGs, support, decision, refined alignment)
  config.py         analysis settings
  common.py         shared paths and file readers
  external/         shell scripts that run gemmi, MC-Annotate and STAR3D
  fetch_data.py     downloads the release archives
tests/              toy cases of the algorithm
inputs/isostericity base-pair isostericity tables (Stombaugh et al. 2009)
outputs/            results of every step (large files in the release archives)
site/               website (static; 3Dmol.js for the 3D view)
```

## 6. Website

The website is the static folder `site/`. GitHub Pages publishes it together with `dataset/structures/`. To view it
locally:

```bash
cp -r dataset/structures site/structures
python3 -m http.server -d site 8000      # then open http://localhost:8000
```

## 7. License and data sources

The code is under the MIT License ([`LICENSE`](LICENSE)). The data come from public resources:

- **Rfam 15.1:** seed alignments and PDB mapping.
- **Protein Data Bank (RCSB PDB):** structures and entry data.
- **NCBI Taxonomy.**
- **Base-pair isostericity:** Stombaugh et al. (2009).
- **Annotation and alignment tools:** base pairs by MC-Annotate, structural alignments by STAR3D v1.2.

The website includes 3Dmol.js (BSD 3-Clause License, `site/lib/3Dmol-LICENSE.txt`).

## References

- Ontiveros-Palacios N. et al. Rfam 15: RNA families database in 2025. *Nucleic Acids Res* 53, D258–D267 (2025).
- Ge P., Zhang S. STAR3D: a stack-based RNA 3D structural alignment tool. *Nucleic Acids Res* 43, e137 (2015).
- Gendron P., Lemieux S., Major F. Quantitative analysis of nucleic acid three-dimensional structures. *J Mol Biol*
  308, 919–936 (2001).
- Stombaugh J., Zirbel C.L., Westhof E., Leontis N.B. Frequency and isostericity of RNA base pairs. *Nucleic Acids
  Res* 37, 2294–2312 (2009).
- Berman H.M. et al. The Protein Data Bank. *Nucleic Acids Res* 28, 235–242 (2000).
- Rego N., Koes D. 3Dmol.js: molecular visualization with WebGL. *Bioinformatics* 31, 1322–1324 (2015).
