"""Check the first SOLUTION of a presc5 log: build the parity check matrix (columns = points) and compute the minimum
distance with src/codes.py (weight distribution of the dual code and MacWilliams).  Usage (in paper/search22q9): python3 verify_sol.py q K R LOG"""
import sys
sys.path.insert(0, '../../src')
import codes
q, K, R = map(int, sys.argv[1:4])
line = next(l for l in open(sys.argv[4]) if l.startswith('SOLUTION'))
pts = line.split()[1:]
n = len(pts)
rows = [''.join(p[i] for p in pts) for i in range(K)]
c = {'q': q, 'n': n, 'k': n - K, 'd': R + 1, 'parity_check': rows}
A = codes.weight_distribution(c)
d = next(w for w in range(1, n + 1) if A[w])
print('%s: [%d,%d,%d]_%d (expected d >= %d) %s rows %s' % (sys.argv[4], n, n - K, d, q, R + 1, 'OK' if d >= R + 1 else 'FAIL', ' '.join(rows)))
