"""Additional pass over a finished run of independent.py.

Usage: python3 src/extra_pass.py q OUTDIR NMAX PASS [NPROC] [all]

Starts from everything OUTDIR already contains (published results and all LP certificates) and
goes through the lengths n = 1, ..., NMAX once more, now with the linear program that also uses
A_w <= A_q(n,d,w) (lpmp.mp_test_cw). By default only entries are tested whose upper bound is still
weaker than the one of codetables.de; with "all" also the open entries. Certificates of this pass
get the batch number 1000*PASS + n, so each of them only uses bounds from earlier batches.
"""
import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from propagate import closure
from lpbound import ubfun
from lpmp import mp_test_cw
from independent import load

def work(args):
    q, n, k, cur, T, Lct, U = args
    u = ubfun(U)
    found = []
    def attempt(d):
        c = mp_test_cw(q, n, k, d, u)
        if c: found.append(c)
        return c is not None
    if cur <= T:                       # open entry: try to improve on codetables.de
        attempt(cur)
    elif not attempt(T + 1) and cur > T + 1 and attempt(cur):
        lo, hi = T + 1, cur            # lo not provable, hi provable
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if attempt(mid): hi = mid
            else: lo = mid
    return found

def main():
    q, out, NMAX, PASS = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    everything = len(sys.argv) > 6 and sys.argv[6] == 'all'
    ct = {x: v for x, v in load(f'cache/codetables/q{q}.txt').items() if x[0] <= NMAX}
    base_L = {x: 1 for x in ct}; base_U = {(n, k): n - k + 1 for (n, k) in ct}
    facts = []
    for fn in ('data/facts_literature.txt', 'cache/facts_maruta.txt', os.path.join(out, 'facts_lp.txt')):
        for line in open(fn):
            f = line.split()
            if len(f) >= 5 and f[0] == 'N' and int(f[1]) == q:
                facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
    log = open(os.path.join(out, 'log.txt'), 'a'); lpf = open(os.path.join(out, 'facts_lp.txt'), 'a')
    _, U, _, _ = closure(q, base_L, base_U, facts)
    with Pool(nproc) as pool:
        for n in range(1, NMAX + 1):
            t0 = time.time(); b = 1000 * PASS + n
            tasks = [(q, n, k, U[(n, k)], ct[(n, k)][1], ct[(n, k)][0], U) for k in range(1, n)
                     if U[(n, k)] > ct[(n, k)][1] or (everything and ct[(n, k)][0] < U[(n, k)])]
            new = 0
            for found in pool.imap_unordered(work, tasks):
                for c in found:
                    c['batch'] = b
                    fn = os.path.join(out, 'certs', f'q{q}_n{c["n"]}_k{c["k"]}_d{c["d"]}.json')
                    json.dump(c, open(fn, 'w'))
                    facts.append(('N', c['n'], c['k'], c['d'], f'LP{b}'))
                    lpf.write(f'N {q} {c["n"]} {c["k"]} {c["d"]} LP{b}\n'); new += 1
            lpf.flush()
            if new:
                _, U, _, _ = closure(q, base_L, base_U, facts)
            if tasks or new:
                weaker = sum(1 for x in ct if U[x] > ct[x][1])
                stronger = sum(1 for x in ct if U[x] < ct[x][1])
                conflict = [x for x in ct if U[x] < ct[x][0]]
                log.write(f'pass{PASS} n={n} tasks={len(tasks)} newLP={new} weaker={weaker} stronger={stronger} conflicts={conflict[:5]} t={time.time()-t0:.0f}s\n'); log.flush()
    with open(os.path.join(out, 'bounds.txt'), 'w') as fh:
        for (n, k) in sorted(U): fh.write(f'{q} {n} {k} {U[(n, k)]}\n')

if __name__ == '__main__':
    main()
