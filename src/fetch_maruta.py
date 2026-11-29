"""Download Maruta's tables of n_q(k,d) and turn them into statements for propagate.py.

Usage: python3 src/fetch_maruta.py   -> cache/facts_maruta.txt
Lines "N q n k d src" (no [n,k,d]_q code, from n_q(k,d) > n) and "E q n k d src" ([n,k,d]_q code exists).
Source: http://mars39.lomo.jp/opu/griesmer.htm (T. Maruta).
"""
import os, re, time, urllib.request

BASE = 'http://mars39.lomo.jp/opu/'
PAGES = {(3, 5): ['bound3_5.htm'], (3, 6): ['bound3_6.htm', 'bound3_6-2.htm', 'bound3_6-3.htm', 'bound3_6-4.htm'],
         (4, 5): ['bound4_5.htm', 'bound4_5-2.htm', 'bound4_5-3.htm'],
         (5, 5): ['bound5_5.htm'] + [f'bound5_5-{i}.htm' for i in range(2, 10)],
         (7, 4): [f'bound7_4-{i}.htm' for i in range(1, 5)],
         (8, 4): ['bound8_4.htm'] + [f'bound8_4-{i}.htm' for i in range(2, 7)],
         (9, 4): [f'bound9_4-{i}.htm' for i in range(1, 7)]}
NMAX = {3: 243, 4: 256, 5: 130, 7: 100, 8: 130, 9: 130}
# Statements on the index page griesmer.htm: n_q(k,d) = g_q(k,d) + 1 for the listed d, otherwise g_q(k,d).
# For n_5(4,d) the list predates the note on the same page that there is no [g_5(4,d),4,d]_5 code for
# d = 82, 162; d = 82 was settled by Kurz, Landjev and Rousseva (Adv. Math. Commun. 17 (2023), 172-206).
K3 = {3: '3', 4: '7-8', 5: '5,9-10,13-15', 7: '7,13-14,19-21,25-28,31-35', 8: '13-16,29-32,37-40,43-48',
      9: '9,15-18,25-27,33-36,43-45,49-54,58-63'}
K4 = {3: ('3,7-9,13-15', {}), 4: ('3-4,7-8,13-16,23-32,37-44,77-80', {}),
      5: ('4-5,9-10,12-15,21-24,31-50,61-75,82-95,146-150,162-175', {25: (2, 2), 81: (0, 1), 161: (0, 1)})}

def g(q, k, d):
    return sum(-(-d // q ** i) for i in range(k))

def ranges(s):
    out = set()
    for part in s.split(','):
        a, _, b = part.partition('-')
        out |= set(range(int(a), int(b or a) + 1))
    return out

def cells(html):
    """table rows as lists of cells, each cell a list of values (cells may hold several values)"""
    rows = []
    for tr in re.split(r'(?i)<tr[^>]*>', html)[1:]:
        tds = re.split(r'(?i)<td[^>]*>', tr)[1:]
        row = []
        for td in tds:
            td = re.split(r'(?i)</td>', td)[0]
            td = re.sub(r'(?i)<br\s*/?>', ';', td)
            td = re.sub(r'<[^>]*>', '', td).replace('&nbsp;', ' ')
            td = re.sub(r'\(\d\)', '', td)
            row.append([x for x in (y.strip() for y in td.split(';')) if re.fullmatch(r'\d+(-\d+)?', x)])
        rows.append(row)
    return rows

def table(q, k):
    res = {}
    for name in PAGES[(q, k)]:
        req = urllib.request.Request(BASE + name, headers={'User-Agent': 'codebounds'})
        html = urllib.request.urlopen(req).read().decode('latin-1')
        time.sleep(2)
        for row in cells(html):
            row = [c for c in row]
            for i in range(0, len(row) - 2):
                ds, gs, ns = row[i], row[i + 1], row[i + 2]
                if not ds or not all(x.isdigit() for x in ds) or len(ds) != len(gs) or len(ds) != len(ns): continue
                if not all(x.isdigit() for x in gs) or not all(re.fullmatch(r'\d+(-\d+)?', x) for x in ns): continue
                for dd, gg, nn in zip(ds, gs, ns):
                    d = int(dd)
                    if int(gg) != g(q, k, d): continue
                    a, _, b = nn.partition('-')
                    res[d] = (int(a), int(b or a))
    return res

def main():
    vals = {}
    for (q, k) in PAGES:
        T = table(q, k)
        for d in range(1, NMAX[q] + 1):
            vals[(q, k, d)] = T.get(d, (g(q, k, d), g(q, k, d)))
    for q, s in K3.items():
        ex = ranges(s)
        for d in range(1, NMAX[q] + 1):
            v = g(q, 3, d) + (d in ex); vals[(q, 3, d)] = (v, v)
    for q, (s, special) in K4.items():
        ex = ranges(s)
        for d in range(1, NMAX[q] + 1):
            G = g(q, 4, d)
            if d in special: vals[(q, 4, d)] = (G + special[d][0], G + special[d][1])
            else: vals[(q, 4, d)] = (G + (d in ex), G + (d in ex))
    os.makedirs('cache', exist_ok=True)
    with open('cache/facts_maruta.txt', 'w') as fh:
        for (q, k, d), (a, b) in sorted(vals.items()):
            if a - 1 >= k: fh.write(f'N {q} {a - 1} {k} {d} Maruta\n')
            fh.write(f'E {q} {b} {k} {d} Maruta\n')

if __name__ == '__main__':
    main()
