# Base-pair isostericity data

Source: Stombaugh J, Zirbel CL, Westhof E, Leontis NB. Frequency and isostericity of RNA base pairs.
Nucleic Acids Res. 2009;37(7):2294–2312 (doi:10.1093/nar/gkp011, PMC2673412). It revises the isostericity matrices of
Leontis NB, Stombaugh J, Westhof E. Nucleic Acids Res. 2002;30(16):3497–3531 (doi:10.1093/nar/gkf481).
Tables parsed from the paper's Supplementary Data 6 and 7 (downloaded 7 Dec 2026 from the Europe PMC
supplementary-files service; the original files are available there and are not redistributed here).

| File | Content |
|---|---|
| `idi_within_family.tsv` | parsed from S7: family, bp (first base on the first edge of the family name), other, IDI (Å); 144 base pairs, 1,858 values; symmetric |
| `isosteric_subgroups.tsv` | parsed from S6: family, bp, variant, isosteric subgroup 2002 (LSW) and 2009 (updated), count in 3D structures |

Definitions from the paper: a base pair = geometric family + ordered base combination (cWW UA and tWH UA differ).
Isosteric: IDI ≤ 2.0; near isosteric: 2.0 < IDI ≤ 3.3; non-isosteric: IDI > 3.3. The IDI is not transitive, so the
paper recommends the IDI values over the 4×4 subgroup matrices. Values agree with the paper's text (cWW AU–GC 0.21,
AU–GU 2.11, GU–UG 4.48, GU–AC 0.80).
