#!/bin/sh
# Case m = 6 of the proof that there is no [21,16,5]_7 code (propseven4 in codetables.tex).
# arc6.py: the 6-arcs of PG(3,7) form one orbit; prep15.py writes prep15.txt (the arc A in the hyperplane x5 = 0 and
# generators of its stabilizer, translations and a homothety).  The 41 classes of the second point are searched with
# j15c/j15e, the classes 5 and 6 split at the root into their children (43 and 42) and the branch "none" (j15f).
# All 126 logs in logs/ end with "solutions 0".  Test: ./j15e 1 2 20 7 1 finds a set of 20 points (logs/et20_c1.log),
# whose hyperplane intersection numbers (python3 hyp.py < logs/et20_c1.log) are those of the [20,15,5]_7 code.
# The cases m = 7, 8 (j = 14, 13) were run with amds.py and amdsc of ../search19 on n21_j13.json and n21_j14.json;
# their logs are in logs_j13_j14/.
cd "$(dirname "$0")" && mkdir -p logs
python3 arc6.py && python3 prep15.py
gcc -O2 -o j15c j15c.c -lm && gcc -O2 -o j15f j15f.c -lm && cp j15f j15e
J=""; for i in $(seq 0 42); do J="$J 5:$i"; done; J="$J 5:none"; for i in $(seq 0 41); do J="$J 6:$i"; done; J="$J 6:none"
sh queue15b.sh 0 1 2 3 4 7 $J $(seq 8 40)
