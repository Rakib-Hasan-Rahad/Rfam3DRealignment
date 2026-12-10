# Dataset

Pairs of experimentally determined RNA 3D structures from the same Rfam family, with their Rfam sequence mappings and
their STAR3D structural alignments. This is the dataset of Rfam3DRealignment, which compares Rfam seed
alignments with 3D structure-based alignments and refines them.

| | Count |
|---|---|
| Rfam families | 12 |
| RNA 3D structures | 107 (103 PDB chains, 100 PDB entries) |
| candidate pairs | 805 |
| final pairs (STAR3D alignments) | 696 |

Final pairs by family: tRNA 463, 5S rRNA 170, 5.8S rRNA 20, SAM riboswitch 16, others 27 (`pairs.tsv`).

## Contents

```
structures.tsv            one row per structure: Rfam mapping, PDB entry and chain, species, method, resolution
pairs.tsv                 all 805 candidate pairs with the two pair filters; in_final_dataset = yes for the 696 pairs
structures/S00001.pdb     the 107 structures in PDB format, as given to STAR3D
annotations/S00001.mca    MC-Annotate annotation of each structure (base pairs and stacking)
star3d_alignments/P00001.aln   STAR3D alignment of each of the 696 final pairs
summary.json              the counts above
```

### `structures.tsv`

| Column | Meaning |
|---|---|
| `structure_id` | identifier used in all files (S00001 …) |
| `family`, `family_name` | Rfam family |
| `pdb_id`, `chain`, `chain_region` | PDB entry, chain, and the positions of the chain sequence that match the Rfam sequence |
| `rfam_seed_sequence` | the Rfam 15.1 seed sequence the structure matches (accession/start-end) |
| `length` | length of the sequence (= the Rfam seed sequence) |
| `residues_with_coordinates`, `residues_without_coordinates` | residues observed / unobserved in the PDB entry |
| `species` | species of the Rfam seed sequence (NCBI Taxonomy) |
| `method`, `resolution`, `release_date` | from the PDB entry |
| `sequence` | the sequence (identical to the Rfam seed sequence and to the PDB chain region) |
| `structure_file`, `annotation_file`, `sha256` | files of this structure; SHA-256 of the PDB file |

### `pairs.tsv`

| Column | Meaning |
|---|---|
| `structure_a`, `structure_b` | the two structures (same family, different sequences, no species in common, different PDB entries) |
| `residues_with_coordinates_a/_b` | L_A, L_B: residues with atomic coordinates (the residues STAR3D aligns) |
| `star3d_alignment` | whether STAR3D produced an alignment |
| `aligned_residue_pairs`, `coverage` | aligned residue pairs n; coverage = 2n / (L_A + L_B) |
| `longest_unaligned_run` | G_max: longest run of consecutive unaligned residues with coordinates, in either structure, ends included |
| `filter_coverage` | pass if coverage > 0.60 |
| `filter_gap` | pass if G_max ≤ 1.2 · \|L_A − L_B\| + 5 |
| `in_final_dataset` | yes if both filters pass (696 pairs) |

### Structure files

Each PDB file holds one chain region: the first model, the first alternate location of each atom, residues numbered
1 … length in the order of the Rfam seed sequence, chain A. Residues without coordinates in the PDB entry are absent.
File names inside the STAR3D alignments use lower case (`s00001`).

## How the dataset was built

1. **RNA chains.** Chains that Rfam 15.1 maps to PDB entries, keeping RNA chains of current PDB entries (12,612
   chain–family entries). Chains with unknown nucleotides (N or X) and Rfam seed sequences with ambiguous IUPAC codes
   were removed.
2. **Sequence mapping.** Each Rfam seed sequence was searched against the chains of its family with BLASTN; a match
   was accepted only if it covered the whole seed sequence with 100% identity and no gaps (checked letter for letter).
   The chain was trimmed to the matching region.
3. **Structures.** Regions containing modified nucleotides were excluded. For each distinct sequence, the structure
   with the best resolution was kept (ties: more residues with coordinates).
4. **Pairs.** All pairs within a family with different sequences, no species in common and different PDB entries.
5. **Alignment and annotation.** Regions were extracted with gemmi in PDB format, annotated with MC-Annotate and
   aligned with STAR3D v1.2 (default parameters).
6. **Pair filters.** Coverage > 0.60 and G_max ≤ 1.2 · |L_A − L_B| + 5, both over residues
   with coordinates: 696 of the 805 pairs (5 pairs without a STAR3D alignment, 104 failing a filter).

All structures were checked against the RCSB model of each chain (identical atoms; largest coordinate difference
0.001 Å) and each sequence against its Rfam seed sequence.

## Sources

| Source | Version / date |
|---|---|
| Rfam | 15.1 (seed alignments and PDB mapping) |
| PDB sequences and entry data (RCSB PDB) | downloaded 5 December 2026 (sequence file of 2 December 2026) |
| PDB structures (mmCIF) | downloaded 5 and 8 December 2026 |
| NCBI Taxonomy | 5 December 2026 |
| Tools | BLAST+ 2.17.0, gemmi 0.7.5, MC-Annotate, STAR3D v1.2 |

## References

- Ontiveros-Palacios N. et al. Rfam 15: RNA families database in 2025. Nucleic Acids Res 53, D258–D267 (2025).
- Ge P., Zhang S. STAR3D: a stack-based RNA 3D structural alignment tool. Nucleic Acids Res 43, e137 (2015).
- Gendron P., Lemieux S., Major F. Quantitative analysis of nucleic acid three-dimensional structures. J Mol Biol 308,
  919–936 (2001) (MC-Annotate).
- Berman H.M. et al. The Protein Data Bank. Nucleic Acids Res 28, 235–242 (2000).
