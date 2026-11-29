"""Download the current bounds from codetables.de into cache/codetables/q*.txt (lines "q n k lb ub").

Usage: python3 src/fetch_codetables.py
The tables are not part of this repository; they are fetched when needed.
"""
import os, re, time, urllib.request

NMAX = {2: 256, 3: 243, 4: 256, 5: 130, 7: 100, 8: 130, 9: 130}
URL = 'https://codetables.de/BKLC/Tables.php?q={q}&n0={n0}&n1={n1}&k0=1&k1={k1}'

def fetch(q):
    out = {}
    for n0 in range(1, NMAX[q] + 1, 64):
        n1 = min(n0 + 63, NMAX[q])
        req = urllib.request.Request(URL.format(q=q, n0=n0, n1=n1, k1=NMAX[q]), headers={'User-Agent': 'codebounds'})
        h = urllib.request.urlopen(req).read().decode('latin-1')
        for m in re.finditer(r'title="n=(\d+), k=(\d+)"[^>]*>([^<]*)</A>', h):
            n, k, v = int(m.group(1)), int(m.group(2)), m.group(3).strip()
            lb, ub = map(int, v.split('-')) if '-' in v else (int(v), int(v))
            out[(n, k)] = (lb, ub)
        time.sleep(2)
    return out

if __name__ == '__main__':
    os.makedirs('cache/codetables', exist_ok=True)
    for q in NMAX:
        T = fetch(q)
        with open(f'cache/codetables/q{q}.txt', 'w') as fh:
            for (n, k), (lb, ub) in sorted(T.items()):
                fh.write(f'{q} {n} {k} {lb} {ub}\n')
        print(q, len(T))
