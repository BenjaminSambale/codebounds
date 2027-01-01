"""Write the SOLUTION lines of a prescg8 log that belong to the subtree of the second-level root R2 (the solutions
printed before the line 'r2 R2 ...' and after the previous r2 line) to stdout.  Usage: splitr2.py LOG R2"""
import sys
buf = []
for line in open(sys.argv[1]):
    if line.startswith('SOLUTION'):
        buf.append(line)
    elif line.lstrip().startswith('r2 '):
        if line.split()[1] == sys.argv[2]:
            sys.stdout.write(''.join(buf))
            break
        buf = []
