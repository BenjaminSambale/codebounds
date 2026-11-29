"""Recompute upper bounds on d_q(n,k) independently of codetables.de.

Usage: python3 src/independent.py q OUTDIR NMAX [NPROC]

Entries with n > NMAX are ignored. A run can be resumed: LP results in OUTDIR/facts_lp.txt are
reused and the computation continues after the last completed layer recorded in OUTDIR/log.txt.

Start: Singleton bound ub = n-k+1, published nonexistence results (data/facts_literature.txt) and
Maruta's tables (cache/facts_maruta.txt). Then, layer by layer in n, the Delsarte LP with table
lookups (lpmp.py) is applied to every entry, and all results are propagated (propagate.py).
codetables.de is only used to decide which bound to aim for (its upper bound) and which entries
are closed (its lower bound); every bound we obtain is proved by a published result, an LP
certificate or a propagation rule.

Output in OUTDIR: certs/*.json (certificate with batch number = layer n), facts_lp.txt,
bounds.txt (final upper bounds), log.txt.
"""
import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from propagate import closure
from lpbound import ubfun
from lpmp import mp_test, mp_test_cw

def load(fn):
    T = {}
    for line in open(fn):
        a = list(map(int, line.split())); T[(a[1], a[2])] = (a[3], a[4])
    return T

def work(args):
    q, n, k, cur, T, Lct, U = args
    u = ubfun(U)
    found = []
    def attempt(d):
        c = mp_test(q, n, k, d, u) or mp_test_cw(q, n, k, d, u)
        if c: found.append(c)
        return c is not None
    if cur > T:
        if attempt(T + 1): return found
        if cur > T + 1 and attempt(cur):
            lo, hi = T + 1, cur          # lo not provable, hi provable
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if attempt(mid): hi = mid
                else: lo = mid
    elif Lct < cur:
        attempt(cur)
    return found

def main():
    q = int(sys.argv[1]); out = sys.argv[2]; NMAX = int(sys.argv[3]); nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    os.makedirs(os.path.join(out, 'certs'), exist_ok=True)
    ct = {x: v for x, v in load(f'cache/codetables/q{q}.txt').items() if x[0] <= NMAX}
    base_L = {x: 1 for x in ct}; base_U = {(n, k): n - k + 1 for (n, k) in ct}
    facts = []
    for fn in ('data/facts_literature.txt', 'cache/facts_maruta.txt'):
        for line in open(fn):
            f = line.split()
            if len(f) >= 5 and f[0] == 'N' and int(f[1]) == q:
                facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
    done = 1
    if os.path.exists(os.path.join(out, 'log.txt')):
        for line in open(os.path.join(out, 'log.txt')):
            if line.startswith('n='): done = int(line.split()[0][2:])
    if os.path.exists(os.path.join(out, 'facts_lp.txt')):
        for line in open(os.path.join(out, 'facts_lp.txt')):
            f = line.split()
            if int(f[2]) <= done: facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5]))
        lines = [l for l in open(os.path.join(out, 'facts_lp.txt')) if int(l.split()[2]) <= done]
        open(os.path.join(out, 'facts_lp.txt'), 'w').writelines(lines)
    for fn in os.listdir(os.path.join(out, 'certs')):
        if json.load(open(os.path.join(out, 'certs', fn))).get('batch', 0) > done:
            os.remove(os.path.join(out, 'certs', fn))
    log = open(os.path.join(out, 'log.txt'), 'a'); lpf = open(os.path.join(out, 'facts_lp.txt'), 'a')
    nmax = max(n for n, k in ct)
    _, U, _, _ = closure(q, base_L, base_U, facts)
    with Pool(nproc) as pool:
        for n in range(done + 1, nmax + 1):
            t0 = time.time()
            tasks = []
            for k in range(1, n):
                cur = U[(n, k)]; Lct, Uct = ct[(n, k)]
                if cur > Uct or Lct < cur:
                    tasks.append((q, n, k, cur, Uct, Lct, U))
            new = 0
            for found in pool.imap_unordered(work, tasks):
                for c in found:
                    c['batch'] = n
                    fn = os.path.join(out, 'certs', f'q{q}_n{c["n"]}_k{c["k"]}_d{c["d"]}.json')
                    json.dump(c, open(fn, 'w'))
                    facts.append(('N', c['n'], c['k'], c['d'], f'LP{n}'))
                    lpf.write(f'N {q} {c["n"]} {c["k"]} {c["d"]} LP{n}\n'); new += 1
            lpf.flush()
            if new:
                _, U, _, _ = closure(q, base_L, base_U, facts)
            weaker = sum(1 for (m, k) in ct if m <= n and U[(m, k)] > ct[(m, k)][1])
            stronger = sum(1 for (m, k) in ct if m <= n and U[(m, k)] < ct[(m, k)][1])
            conflict = [(m, k) for (m, k) in ct if U[(m, k)] < ct[(m, k)][0]]
            log.write(f'n={n} tasks={len(tasks)} newLP={new} weaker={weaker} stronger={stronger} conflicts={conflict[:5]} t={time.time()-t0:.0f}s\n'); log.flush()
    with open(os.path.join(out, 'bounds.txt'), 'w') as fh:
        for (n, k) in sorted(U): fh.write(f'{q} {n} {k} {U[(n, k)]}\n')

if __name__ == '__main__':
    main()
