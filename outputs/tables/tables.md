# Result tables

All values computed by scripts/a4_tables.py from outputs/a1, a2 and a3.

## Table 2. Rfam and STAR3D alignments compared (696 pairs)

| matchings | Rfam |S| | STAR3D |T| | shared |C| | Rfam only | STAR3D only | Jaccard |
|---|---|---|---|---|---|---|
| all matchings | 63,373 | 67,765 | 48,518 | 14,855 | 19,247 | 0.587 |
| residue–residue matchings | 58,539 | 54,147 | 45,564 | 12,975 | 8,583 | 0.679 |

## Table 3. Discordant matchings by Rfam consensus structure and base pairing

| discordant matchings | n | in loop regions | % in loop | loop: noncanonical | loop: % noncanonical | loop: canonical only | loop: % canonical only | loop: no base pair | loop: % no base pair |
|---|---|---|---|---|---|---|---|---|---|
| all | 34,102 | 18,867 | 55.3 | 4,633 | 24.6 | 1,762 | 9.3 | 12,472 | 66.1 |
| Rfam only | 14,855 | 8,590 | 57.8 | 2,693 | 31.4 | 1,077 | 12.5 | 4,820 | 56.1 |
| STAR3D only | 19,247 | 10,277 | 53.4 | 1,940 | 18.9 | 685 | 6.7 | 7,652 | 74.5 |

## Table 4. RDGs by type and outcome

| RDG type | Rfam | STAR3D | unresolved | no coordinates | total | % STAR3D of resolved |
|---|---|---|---|---|---|---|
| paired ungapped | 3,524 | 4,956 | 4,512 | 240 | 13,232 | 58.4 |
| paired gapped | 959 | 516 | 2,692 | 2,186 | 6,353 | 35.0 |
| unpaired ungapped | 456 | 1,497 | 0 | 101 | 2,054 | 76.7 |
| unpaired gapped | 290 | 300 | 2,230 | 3,371 | 6,191 | 50.8 |
| all | 5,229 | 7,269 | 9,434 | 5,898 | 27,830 | 58.2 |

## Table 5. Spatial proximity of competing matchings (c = 5.13 Å)

| RDGs | n | STAR3D closer | % STAR3D closer | Rfam closer | % Rfam closer | median Rfam (Å) | median STAR3D (Å) | < c |
|---|---|---|---|---|---|---|---|---|
| ungapped RDGs (both matchings residue–residue) | 14,945 | 11,352 | 76.0 | 3,592 | 24.0 | 5.79 | 3.51 |  |
|   paired ungapped | 12,992 | 9,855 | 75.9 | 3,136 | 24.1 | 5.63 | 3.43 |  |
|   unpaired ungapped | 1,953 | 1,497 | 76.7 | 456 | 23.3 | 6.85 | 4.54 |  |
| gapped RDGs, residue–residue matching from Rfam | 5,107 |  |  |  |  | 8.75 |  | 1,074 (21.0%) |
| gapped RDGs, residue–residue matching from STAR3D | 1,880 |  |  |  |  |  | 3.79 | 1,227 (65.3%) |

## Table 6. Base pairs of A conserved by each alignment

| alignment | residue–residue matchings | base pairs conserved | canonical | noncanonical | isosteric | % of base pairs of A | median distance (Å) |
|---|---|---|---|---|---|---|---|
| Rfam | 58,539 | 16,953 | 13,657 | 3,296 | 14,375 | 77.1 | 1.929 |
| STAR3D | 54,147 | 16,987 | 13,549 | 3,438 | 14,294 | 77.2 | 1.811 |
| refined | 58,214 | 17,209 | 13,788 | 3,421 | 14,559 | 78.2 | 1.884 |

Conserved by one alignment only: canonical Rfam 618, STAR3D 578; noncanonical Rfam 369, STAR3D 443. Base pairs of A: 21,997.

## Table 7. Base-pair conservation per family

| family | pairs | RDGs | to Rfam | to STAR3D | canonical Rfam | canonical STAR3D | canonical refined | noncanonical Rfam | noncanonical STAR3D | noncanonical refined |
|---|---|---|---|---|---|---|---|---|---|---|
| RF00005 | 463 | 18,884 | 3,257 | 4,410 | 7,658 | 7,410 | 7,686 | 1,430 | 1,556 | 1,461 |
| RF00001 | 170 | 5,670 | 1,284 | 2,137 | 4,773 | 4,943 | 4,866 | 1,522 | 1,541 | 1,600 |
| RF00002 | 20 | 1,108 | 194 | 297 | 374 | 365 | 377 | 200 | 209 | 218 |
| RF00162 | 16 | 665 | 323 | 89 | 411 | 379 | 411 | 71 | 64 | 71 |
| RF00027 | 7 | 572 | 39 | 171 | 133 | 137 | 133 | 10 | 11 | 10 |
| RF00015 | 6 | 466 | 16 | 0 | 59 | 59 | 59 | 8 | 8 | 8 |
| RF01852 | 5 | 237 | 58 | 103 | 132 | 131 | 135 | 22 | 20 | 20 |
| RF00169 | 3 | 108 | 36 | 25 | 17 | 18 | 18 | 10 | 6 | 9 |
| RF03013 | 3 | 79 | 20 | 33 | 43 | 49 | 45 | 4 | 5 | 5 |
| RF00059 | 1 | 12 | 0 | 3 | 17 | 18 | 18 | 7 | 7 | 7 |
| RF00442 | 1 | 29 | 2 | 1 | 19 | 19 | 19 | 11 | 10 | 11 |
| RF00622 | 1 | 0 | 0 | 0 | 21 | 21 | 21 | 1 | 1 | 1 |

## Table 8. Refinement summary

| quantity | value |
|---|---|
| pairs | 696 |
| RDGs | 27,830 |
| cutoff c (95th percentile of concordant distances, Å) | 5.126 |
| conflicts in M resolved (Algorithm 1 line 9) | 1,410 |
| matchings of M removed for a conflict with R or C | 2,546 |
| matchings added by gap filling | 2,858 |
| refined residue–residue matchings | 58,214 |
| refined matchings not in Rfam | 2,151 |
| Rfam matchings not in the refined alignment | 2,476 |
| pairs whose alignment changed | 514 |
| pairs: refined conserves more base pairs than Rfam | 153 |
| pairs: refined conserves fewer base pairs than Rfam | 8 |

