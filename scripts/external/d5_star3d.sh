#!/bin/bash
# Step d5a: STAR3D v1.2 on every candidate pair. Requires Java 8.
# Run folder layout: to_stage.tsv (outputs/d2/to_stage.tsv), pairs.tsv (outputs/d2/pairs.tsv) and run_guided/ =
# a STAR3D v1.2 working folder holding STAR3D.jar, PDB/<sid>.pdb (outputs/d3/PDB) and the guided MC-Annotate files
# of step d4 in STAR3D_struct_info/ (outputs/d4/guided_mca).
# 1. STAR3D's own preprocessing of every structure (.ct, pseudoknots removed -> .npk.ct).
# 2. STAR3D with its default parameters (-r 4.0 -s 3 -g -5 -e -2 -m 3 -i 0 -t 1) plus -p (superposed coordinates);
#    query = structure a of the pair. Output: aln/<pair_id>.aln, .aln.pdb, .log  (= outputs/d5/aln)
# Usage (from the run folder): bash d5_star3d.sh        then: python3 scripts/d5_filters.py
set -u
R=$(pwd); D=$R/run_guided; O=$R/aln; mkdir -p $O $R/logs
n=$(( $(wc -l < $R/to_stage.tsv) - 1 ))
for i in $(seq 1 $n); do
  SID=$(sed -n "$((i+1))p" $R/to_stage.tsv | cut -f1 | tr 'A-Z' 'a-z')
  (cd $D && java -cp STAR3D.jar Preprocess $SID A > $R/logs/pre_$SID.txt 2>&1)
  echo "$SID preprocess exit=$?"
done
tail -n +2 $R/pairs.tsv | while IFS=$'\t' read pid fam a b rest; do
  q=$(echo $a | tr 'A-Z' 'a-z'); t=$(echo $b | tr 'A-Z' 'a-z')
  (cd $D && timeout 3600 java -jar STAR3D.jar -r 4.0 -s 3 -g -5 -e -2 -m 3 -i 0 -t 1 -p -o $O/$pid.aln $q A $t A > $O/$pid.log 2>&1)
  echo "$pid $q $t exit=$?"
done
