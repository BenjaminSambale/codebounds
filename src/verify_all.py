"""Check all upper bounds of a run of independent.py without using codetables.de.

Usage: python3 src/verify_all.py q OUTDIR NMAX [--write]

The certificates of batch b (length n = b mod 1000, see independent.py and extra_pass.py) are checked against the bounds obtained from the
Singleton bound, the published results (data/facts_literature.txt, cache/facts_maruta.txt) and
the certificates of the batches before b, so no certificate depends on itself. At the end the
closure of all facts is compared with OUTDIR/bounds.txt; with --write it replaces bounds.txt.
"""
import sys as _sys
if hasattr(_sys, 'set_int_max_str_digits'): _sys.set_int_max_str_digits(0)
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
from propagate import closure
from lpbound import ubfun
from verify_lp import verify

def main():
    q, out, NMAX = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    cells = [(n, k) for n in range(1, NMAX + 1) for k in range(1, n + 1)]
    L = {x: 1 for x in cells}; U = {(n, k): n - k + 1 for (n, k) in cells}
    facts = []
    for fn in ('data/facts_literature.txt', 'cache/facts_maruta.txt'):
        for line in open(fn):
            f = line.split()
            if len(f) >= 5 and f[0] == 'N' and int(f[1]) == q:
                facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
    certs = {}
    for fn in sorted(os.listdir(os.path.join(out, 'certs'))):
        c = json.load(open(os.path.join(out, 'certs', fn)))
        assert c['q'] == q
        certs.setdefault(c['batch'], []).append((fn, c))
    bad = 0; checked = 0
    _, Ucur, _, _ = closure(q, L, U, facts)
    for b in sorted(certs):
        u = ubfun(Ucur)
        for fn, c in certs[b]:
            assert c['n'] == b % 1000, fn
            if not verify(c, u):
                print('INVALID', fn); bad += 1
            checked += 1
            facts.append(('N', c['n'], c['k'], c['d'], f'LP{b}'))
        _, Ucur, _, _ = closure(q, L, U, facts)
    if '--write' in sys.argv:
        with open(os.path.join(out, 'bounds.txt'), 'w') as fh:
            for (n, k) in cells: fh.write(f'{q} {n} {k} {Ucur[(n, k)]}\n')
    final = {}
    for line in open(os.path.join(out, 'bounds.txt')):
        a = list(map(int, line.split()))
        if a[1] <= NMAX: final[(a[1], a[2])] = a[-1]
    diff = [x for x in cells if final.get(x) != Ucur[x]]
    print(f'q={q}: {checked} certificates checked, {bad} invalid, {len(diff)} cells differ from bounds.txt')
    for x in diff[:10]: print('  ', x, 'bounds.txt', final.get(x), 'recomputed', Ucur[x])
    sys.exit(1 if bad or diff else 0)

if __name__ == '__main__':
    main()
