#!/bin/bash
# No [16,9,7]_8 code: cases j = 7 (the two classes of 9-arcs in PG(2,8), python3 arcsq.py 8 3 9) and j = 8,
# all orbit representatives.  amdsq.py writes the data files read by amdsc2 (gcc -O2 -o amdsc2 amdsc2.c).
cd "$(dirname "$0")"
mkdir -p logs
for c in q8_j7c1_d7 q8_j7c0_d7 q8_j8_d7; do
  EXPORT=$c.dat python3 amdsq.py $c.json
  n=$(sed -n 2p $c.dat | cut -d" " -f1)
  ./amdsc2 $c.dat 0 $n > logs/$c.log 2>&1
done
