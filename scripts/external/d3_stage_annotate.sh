#!/bin/bash
# Step d3a: stage every structure with gemmi (scripts/d3_stage.py) and annotate it with MC-Annotate (the binary
# distributed with STAR3D v1.2).
# Run folder layout: to_stage.tsv (copy of outputs/d2/to_stage.tsv), cif/<pdb>.cif.gz (mmCIF files from the PDB),
# star3d/ (STAR3D v1.2, which contains tools/MC-Annotate) and d3_stage.py.
# Usage (from the run folder): bash d3_stage_annotate.sh        then: python3 scripts/d3_collect.py <run folder>
# Environment: PYTHON = a Python with gemmi 0.7.5 (default: python3).
set -u
R=$(pwd); PY=${PYTHON:-python3}; MCA=$R/star3d/tools/MC-Annotate
mkdir -p $R/mca
n=$(( $(wc -l < $R/to_stage.tsv) - 1 ))
for i in $(seq 1 $n); do
  $PY $R/d3_stage.py $R/to_stage.tsv $i $R/cif $R/stage
  SID=$(sed -n "$((i+1))p" $R/to_stage.tsv | cut -f1 | tr 'A-Z' 'a-z')
  $MCA $R/stage/PDB/$SID.pdb > $R/mca/$SID.mca 2> $R/mca/$SID.err
  echo "$SID mca_lines=$(wc -l < $R/mca/$SID.mca)"
done
