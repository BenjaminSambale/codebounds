#!/bin/sh
# No set of 21 points of PG(4,7), any four linearly independent, is invariant under an element of prime order of
# PGL(5,7) (propaut21 in codetables.tex).  mats.txt: one representative g in GL(5,7) (row by row) for every conjugacy
# class of subgroups of order 2 (2a, 2b: -1 with multiplicity 1, 2), 3 (3_abc: eigenvalues 1, 2, 4 with multiplicities
# a, b, c), 5, 7 (7_*: unipotent Jordan types) and 19 of PGL(5,7).  gcc -O2 -o presc4 presc4.c
# Usage: run.sh [N [CLASS...]]   (default N = 21 and all classes), logs in logs/nN_CLASS.log
cd "$(dirname "$0")" && mkdir -p logs
N=${1:-21}; [ $# -gt 0 ] && shift
[ $# -eq 0 ] && set -- $(awk '{print $1}' mats.txt)
for c in "$@"; do
  m=$(awk -v c="$c" '$1==c{$1="";print}' mats.txt)
  ./presc4 $N $m > logs/n${N}_$c.log 2>&1 < /dev/null
done
