#!/bin/sh
# For every class of mats.txt and 2 <= N <= 21: is there an invariant set of N points, any four linearly independent?
# presc4 stops at the first solution, which chk.py checks independently.  Output logs/maxn.txt.
cd "$(dirname "$0")" && mkdir -p logs; T=$(mktemp)
for c in $(awk '{print $1}' mats.txt); do
  m=$(awk -v c="$c" '$1==c{$1="";print}' mats.txt); yes=""
  for n in $(seq 2 21); do
    timeout 60 ./presc4 $n $m 1 > $T 2>&1
    if grep -q SOLUTION $T; then yes="$yes $n($(python3 chk.py < $T | cut -d' ' -f2))"
    elif ! grep -q DONE $T; then yes="$yes $n(timeout)"; fi
  done
  echo "$c: solutions for N =$yes" >> logs/maxn.txt
done
rm -f $T
