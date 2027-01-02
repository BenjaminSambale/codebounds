"""Build the web pages in docs/.

Usage: python3 src/build_site.py INDEPDIR   (from the repository root)

Upper bounds: our own (src/independent.py, recomputed here from the facts and LP results found so far).
Lower bounds: codetables.de for the time being (cache/codetables), marked as such.
"""
import os, sys, re, json, glob, html, datetime, unicodedata
sys.path.insert(0, os.path.dirname(__file__))
from propagate import closure
import codes

FIELDS = {2: 128, 3: 64, 4: 64, 5: 32, 7: 32, 8: 32, 9: 32}
REPO = 'https://github.com/BenjaminSambale/codebounds'
CT = 'https://codetables.de/BKLC/BKLC.php?q={q}&n={n}&k={k}'

MATH = re.compile(r'(?<![A-Za-z])(?:\[[^\]]*\]|[A-Za-z])_(?:\{[^}]*\}|\w)(?:\^\{[^}]*\})?(?:\([^()]*\))?|\[\d+(?:,\d+)+\]')

def tex(t):
    """Plain text of references.tsv to HTML: terms with a subscript ([46,9,20]_2, n_q(k,d), S_{4,3}, F_2^{4k+3})
    and parameter tuples ([35,10,13]) as KaTeX, with F_q as \\mathbb{F}_q; d-d as en dash."""
    t = html.escape(t)
    math = []
    def cut(m):
        s = m.group(0)
        math.append('\\mathbb{F}' + s[1:] if s.startswith('F_') else s)
        return '\0'
    t = MATH.sub(cut, t)
    t = re.sub(r'(\d)-(\d)', r'\1&ndash;\2', t)
    for m in math:
        t = t.replace('\0', f'\\({m}\\)', 1)
    return t

def ref_sort_key(r):
    """Surname of the first author (with particles, so 'M. van Eupen' is sorted under V), then the remaining
    authors, the place of publication (which contains the year) and the title."""
    authors, title, where = (r + [''] * 6)[2:5]
    first = ' '.join(w for w in authors.split(',')[0].split() if not w.endswith('.'))
    norm = lambda s: unicodedata.normalize('NFKD', s).encode('ascii', 'ignore').decode().casefold()
    return (norm(first), norm(authors), norm(where), norm(title))

def load_refs():
    refs = {}
    rows = [l.rstrip('\n').split('\t') for l in open('data/references.tsv', encoding='utf-8')][1:]
    rows.sort(key=ref_sort_key)
    for i, r in enumerate(rows, 1):
        key, status, authors, title, where, url = (r + [''] * 6)[:6]
        refs[key] = dict(num=i, status=status, authors=authors, title=title, where=where, url=url)
    return refs

REFS = load_refs()

# News on the overview page, newest first: (date, HTML with KaTeX, link to the certificates or '')
NEWS = [
    ('2027-01-02', 'The tables now contain binary codes from three further recent sources: the \\([109,46,22]_2\\) and '
     '\\([115,39,27]_2\\) codes of S. Duplichan (<a href="https://arxiv.org/abs/2612.07889v2">preprint</a>), the '
     '\\([111,37,27]_2\\) code of K. Kumar (<a href="https://generalised.si/research/candidate-binary-codes">report</a>) and '
     '11 codes with \\(72 \\le n \\le 81\\) of Z. Zhang et al. (<a href="https://arxiv.org/abs/2612.30175v1">preprint</a>). '
     'Their minimum distances are checked here by a Brouwer-Zimmermann program. Together they improve 26 further lower bounds '
     'for \\(q = 2\\). The generator matrices of the other codes of Zhang et al. are not published.',
     f'{REPO}/blob/master/data/codes_literature.json'),
    ('2027-01-02', 'V. Grauman showed that a Sidon set in \\(\\mathbb{F}_2^{12}\\) has at most 82 elements, that is, there is no '
     '\\([82,70,5]_2\\) code (<a href="https://arxiv.org/abs/2612.35052v1">preprint</a>). Hence \\(d_2(82,70) = d_2(83,71) = 4\\) '
     'and, with the \\([85,72,5]_2\\) code of Grauman and Sobolev, \\(d_2(83,70) = d_2(84,71) = 5\\); codetables.de lists the '
     'upper bounds 5 and 6.', ''),
    ('2027-01-01', 'V. Grauman and I. Sobolev constructed a \\([85,72,5]_2\\) code by extending the graph of a quadratic APN '
     'function (<a href="https://arxiv.org/abs/2612.18678v1">preprint</a>). Hence \\(d_2(85,72) = 5\\), '
     '\\(d_2(n,n-14) = 6\\) for \\(83 \\le n \\le 86\\) and \\(d_2(n,n-13) \\ge 5\\) for \\(82 \\le n \\le 84\\); '
     'codetables.de lists the lower bounds 4, 5 and 4.',
     f'{REPO}/blob/master/data/codes_literature.json'),
    ('2026-12-31', 'There is a \\([22,17,5]_9\\) code, found by a search for 22 points of \\(\\mathrm{PG}(4,9)\\), any four of '
     'them linearly independent, that are invariant under a unipotent matrix with Jordan blocks of sizes 3 and 2. Hence '
     '\\(d_9(21,16) = d_9(22,17) = 5\\); codetables.de and MinT list the lower bound 4.',
     f'{REPO}/tree/master/paper/search22q9'),
    ('2026-12-30', 'There is an \\([18,12,6]_9\\) code, found by a search for 18 points of \\(\\mathrm{PG}(5,9)\\), any five of '
     'them linearly independent, that are invariant under \\(\\mathrm{diag}(1,1,1,1,-1,-1)\\). Hence \\(d_9(18,12) = 6\\); '
     'codetables.de and MinT list the lower bound 5.',
     f'{REPO}/tree/master/paper/search18q9'),
    ('2026-12-30', 'There is no \\([21,16,5]_7\\) code, and hence no \\([21,5,15]_7\\) code, by exhaustive computer searches, '
     'one for each possible number 6, 7, 8 of columns of a parity check matrix in a hyperplane. Hence the '
     '\\([20,15,5]_7\\) code below is optimal, \\(d_7(n,n-5) = 4\\) for \\(21 \\le n \\le 30\\) and \\(d_7(21,5) = 14\\). '
     'This improves 70 entries of codetables.de for \\(q = 7\\), 15 of them in the range of these pages.',
     f'{REPO}/tree/master/paper/search21'),
    ('2026-12-27', 'There is no \\([16,9,7]_8\\) code, by an exhaustive computer search as for \\([16,10,6]_7\\), with '
     'arithmetic in \\(\\mathbb{F}_8\\). Hence \\(d_8(n,n-7) = 6\\) for \\(16 \\le n \\le 57\\) and \\(d_8(n,n-8) = 7\\) '
     'for \\(17 \\le n \\le 24\\). This improves 165 entries of codetables.de for \\(q = 8\\), 43 of them in the range '
     'of these pages.',
     f'{REPO}/tree/master/paper/search16q8'),
    ('2026-12-24', 'There are \\([19,14,5]_7\\) and \\([20,15,5]_7\\) codes, found by the search used for the upper bounds '
     'below. Hence \\(d_7(19,14) = d_7(20,15) = 5\\); codetables.de lists the lower bound 4. These are the first lower bounds '
     'here that are better than on codetables.de; the search for longer \\([n,n-5,5]_7\\) codes is running.',
     f'{REPO}/tree/master/paper/search19'),
    ('2026-12-24', 'There is no \\([16,10,6]_7\\) code, by an exhaustive computer search as for \\([15,8,7]_7\\). Hence '
     '\\(d_7(n,n-6) = 5\\) for \\(16 \\le n \\le 31\\), and \\(d_7(22,6) = 14\\), \\(d_7(23,6) = 15\\) and \\(d_7(24,6) = 16\\). '
     'This improves 188 entries of codetables.de for \\(q = 7\\), 21 of them in the range of these pages.',
     f'{REPO}/tree/master/paper/search16'),
    ('2026-12-22', 'There is no \\([15,8,7]_7\\) code, by an exhaustive computer search. Hence \\(d_7(15,8) = 6\\), and this was the '
     'only entry of codetables.de with \\(n \\le 15\\) that is not exact. By shortening, \\(d_7(n,n-7) = 6\\) for '
     '\\(15 \\le n \\le 25\\), and the upper bounds of \\(d_7(23,7)\\), \\(d_7(24,7)\\) and \\(d_7(25,7)\\) drop by one. '
     'Beyond the range of these pages, 23 further entries of codetables.de improve, for instance \\(d_7(58,9) \\le 42\\).',
     f'{REPO}/tree/master/paper/search15'),
    ('2026-12-21', 'There are no \\([32,25,5]_3\\) and \\([29,23,5]_4\\) codes, by linear programming with the split '
     'weight distributions with respect to a word of minimum weight of the dual code. Hence \\(d_3(32,25) = 4\\), '
     '\\(d_4(29,23) = 4\\) and \\(d_4(30,23) = 5\\); codetables.de and MinT list the upper bounds 5, 5 and 6.',
     f'{REPO}/tree/master/paper/lp_anchored'),
    ('2026-12-21', 'The upper bound \\(d_3(33,18) \\le 9\\) of codetables.de and MinT is attributed by both to an '
     '&ldquo;LP&rdquo; entry in Brouwer\'s database, without a derivation. None of our linear programs reproduces it, and '
     'A.&nbsp;E.&nbsp;Brouwer could not confirm it from his records. We regard it as an error. '
     'The table for \\(q = 3\\) now shows the bounds proved here in this entry and in the 41 entries whose upper bound on '
     'codetables.de follows from it, marked in red.', ''),
    ('2026-12-20', 'V. Grauman showed that there are no \\([48,37,5]_2\\) and \\([85,73,5]_2\\) codes '
     '(<a href="https://doi.org/10.5281/zenodo.25024283">preprint</a>). Together with \\(d_2(84,12) \\le 36\\) and '
     'Construction \\(Y_1\\), this shows that there is no \\([84,72,5]_2\\) code, so a Sidon set in \\(\\mathbb{F}_2^{12}\\) '
     'has at most 84 elements. These results improve 28 further entries for \\(q = 2\\), and 23 of them become exact values. '
     'They also give \\(d_2(57,46) = 4\\) and \\(d_2(58,46) = 5\\), independently of the linear program.', ''),
    ('2026-12-13', 'There are no \\([58,46,6]_2\\), \\([38,21,12]_3\\) and \\([31,23,7]_5\\) codes, by linear programming '
     'with a case distinction on the minimum distance of the dual code. Hence \\(d_2(57,46) = 4\\), \\(d_2(58,46) = 5\\), '
     '\\(d_5(31,23) = 6\\) and \\(d_5(32,23) \\le 7\\), and the upper bound \\(d_3(38,21) \\le 11\\) is now proved here.',
     f'{REPO}/tree/master/paper/lp_dual'),
    ('2026-11-29', 'First version.', ''),
]
UNPUBLISHED = {'email': 'unpublished', 'preprint': 'preprint', 'report': 'technical report', 'thesis': 'thesis', 'web': 'web page'}

def ref_item(r):
    t = f'<a href="{r["url"]}">{tex(r["title"])}</a>' if r['url'] else tex(r['title'])
    st = '' if r['status'] == 'journal' or r['status'] in r['where'] else f' ({UNPUBLISHED[r["status"]]})'
    title = f'{t}, ' if r['title'] else ''
    return f'<li id="ref-{r["num"]}">{html.escape(r["authors"])}, {title}{tex(r["where"])}{st}.</li>'

def cite(key):
    r = REFS[key]
    return f'<a href="index.html#ref-{r["num"]}">[{r["num"]}]</a>'

RULE = {'zero': 'add a zero coordinate to \\([{m},{j}]\\)', 'subcode': 'subcode of \\([{m},{j}]\\)',
        'shorten': 'shorten to \\([{m},{j}]\\)', 'puncture': 'puncture to \\([{m},{j}]\\)',
        'parity': 'parity extension to \\([{m},{j}]\\)', 'residual': 'residual code \\([{m},{j}]\\)',
        'Y1': 'construction \\(Y_1\\) via the dual \\([{m},{j}]\\)'}

def load(fn):
    T = {}
    for line in open(fn):
        a = list(map(int, line.split())); T[(a[1], a[2])] = (a[3], a[4])
    return T

def iv(l, u):
    return str(l) if l == u else f'{l}&ndash;{u}'

def dtex(l, u):
    """KaTeX for l <= d <= u."""
    return f'\\(d = {l}\\)' if l == u else f'\\({l} \\le d \\le {u}\\)'

def page(title, body, active, script=''):
    nav = [('index.html', 'Overview', 'home')] + [(f'q{q}.html', f'\\(q={q}\\)', f'q{q}') for q in FIELDS]
    links = ''.join(f'<a target="_self" href="{h}"{" class=active" if a == active else ""}>{t}</a>' for h, t, a in nav)
    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{title}</title>
<base target="_blank">
<link rel="stylesheet" href="style.css">
<link rel="stylesheet" href="katex/katex.min.css">
<script defer src="katex/katex.min.js"></script>
<script defer src="katex/auto-render.min.js"></script>
<script defer src="katex/renderKatex.js"></script>
</head>
<body>
<nav>{links}<a target="_self" href="{REPO}">Source</a></nav>
<main>
{body}
</main>
{script}
</body>
</html>
'''

def ours(q, indep, nmax):
    ct = {x: v for x, v in load(f'cache/codetables/q{q}.txt').items() if x[0] <= nmax}
    facts = []
    for fn in ('data/facts_literature.txt', 'cache/facts_maruta.txt'):
        for line in open(fn):
            f = line.split()
            if len(f) >= 5 and f[0] == 'N' and int(f[1]) == q:
                facts.append(('N', int(f[2]), int(f[3]), int(f[4]), f[5] if len(f) > 5 else '-'))
    done = 1
    lg = os.path.join(indep, f'q{q}', 'log.txt')
    if os.path.exists(lg):
        for line in open(lg):
            if line.startswith('n='): done = int(line.split()[0][2:])
    for line in open('paper/lp_dual/order.txt'):
        f = re.match(r'q(\d+)_n(\d+)_k(\d+)_d(\d+)\.json', line.strip())
        if f and int(f.group(1)) == q:
            facts.append(('N', int(f.group(2)), int(f.group(3)), int(f.group(4)), 'DUAL'))
    lp = os.path.join(indep, f'q{q}', 'facts_lp.txt')
    if os.path.exists(lp):
        for line in open(lp):
            f = line.split()
            if int(f[2]) <= done: facts.append(('N', int(f[2]), int(f[3]), int(f[4]), 'LP'))
    base_L = {x: 1 for x in ct}; base_U = {(n, k): n - k + 1 for (n, k) in ct}
    _, U, why, _ = closure(q, base_L, base_U, facts)
    # the certificates in paper/lp_dual use the bounds in paper/lp_dual/table.txt; inside the range of these
    # pages they have to be proved here as well
    for line in open('paper/lp_dual/table.txt'):
        q0, n, k, v = map(int, line.split())
        if q0 == q and (n, k) in U and U[(n, k)] > v:
            sys.exit(f'paper/lp_dual uses ub_{q}({n},{k}) = {v}, but only {U[(n, k)]} is proved here')
    # the certificates in paper/lp_anchored (anchored linear programs) record the bounds they look up; these have
    # to be proved here without them
    # the same for the exhaustive searches (paper/search*/result*.json)
    anch = []
    for fn in sorted(glob.glob(f'paper/lp_anchored/anch_q{q}_*.json')) + sorted(glob.glob('paper/search*/result*.json')):
        c = json.load(open(fn))
        if c.get('q', q) != q: continue
        for m, j, v in c['table']:
            if (m, j) in U and U[(m, j)] > v:
                sys.exit(f'{fn} uses ub_{q}({m},{j}) = {v}, but only {U[(m, j)]} is proved here')
            if (m, j) not in U and 1 <= j <= m and v < m - j + 1:
                sys.exit(f'{fn} uses ub_{q}({m},{j}) = {v} outside the range of these pages')
        anch.append(('N', c['n'], c['k'], c['d'], 'ANCH' if 'lp_anchored' in fn else 'SEARCH:' + fn.split('/')[1]))
    if anch:
        facts = facts + anch
        _, U, why, _ = closure(q, base_L, base_U, facts)
    # upper bounds of codetables.de that are presumably wrong (data/unproven_codetables.txt), and the bounds
    # UR they imply together with everything proved here; an entry whose displayed bound is not better than UR
    # depends on one of these values
    roots = []
    for line in open('data/unproven_codetables.txt'):
        f = line.split()
        if f and not f[0].startswith('#') and int(f[0]) == q:
            roots.append((int(f[1]), int(f[2]), int(f[3]), f[4] if len(f) > 4 else None))
    UR = U
    if roots:
        _, UR, _, _ = closure(q, base_L, base_U, facts + [('N', n, k, u + 1, 'UNPROVEN') for n, k, u, _ in roots])
    # lower bounds: codetables.de, the codes found here (paper/search*/codes.json) and the codes from the literature
    # (data/codes_literature.json), checked by src/codes.py
    efacts = []
    for c in codes.load(q):
        codes.check(c)
        efacts.append(('E', c['n'], c['k'], c['d'], 'REF:' + c['ref'] if 'ref' in c else 'CODE:' + c['file'].split('/')[1]))
        MATRIX[(q, c['n'], c['k'])] = 'generator matrix' if 'generator' in c else 'parity check matrix'
    L, _, _, why_l = closure(q, {x: v[0] for x, v in ct.items()}, U, efacts)
    bad = sorted(x for x in U if L[x] > U[x])
    if bad: sys.exit(f'q = {q}: lower bound above the upper bound at {bad[:5]}')
    return ct, U, why, done, roots, UR, L, why_l

LRULE = {'zero': 'append a zero coordinate to the \\([{m},{j}]\\) code', 'subcode': 'subcode of the \\([{m},{j}]\\) code',
         'shorten': 'shorten the \\([{m},{j}]\\) code', 'puncture': 'puncture the \\([{m},{j}]\\) code',
         'parity': 'parity extension of the \\([{m},{j}]\\) code'}

def authors(key):
    a = REFS[key]['authors'].split(', ')
    if len(a) > 3: return a[0] + ' et al.'
    return a[0] if len(a) == 1 else ', '.join(a[:-1]) + ' and ' + a[-1]

def lroot(why_l, x):
    """the entry of the code from which the lower bound of the entry x is derived (None if the derivation starts
    from a lower bound of codetables.de)"""
    while x in why_l and why_l[x][0] != 'fact': x = why_l[x][2]
    return x if x in why_l else None

MATRIX = {}

def lreason(q, n, k, L, why_l):
    """HTML text saying where a lower bound better than codetables.de comes from."""
    rule, src, par = why_l[(n, k)]
    if rule == 'fact':
        if src.startswith('REF:'):
            return (f'the \\([{n},{k},{L[(n, k)]}]_{q}\\) code of {authors(src[4:])} {cite(src[4:])}, '
                    f'<a href="{REPO}/blob/master/data/codes_literature.json">{MATRIX[(q, n, k)]}</a>')
        return (f'a \\([{n},{k},{L[(n, k)]}]_{q}\\) code found by a computer search, '
                f'<a href="{REPO}/blob/master/paper/{src[5:]}/codes.json">parity check matrix</a>')
    return LRULE[rule].format(m=par[0], j=par[1])

def reason(q, n, k, U, why):
    """HTML text saying where the upper bound comes from."""
    w = why.get((n, k))
    if w is None: return 'Singleton bound'
    rule, src, par = w
    if rule == 'fact':
        d = U[(n, k)] + 1
        if src == 'LP':
            return f'no \\([{n},{k},{d}]\\) code by linear programming, <a href="{REPO}/blob/master/results/q{q}/certs/q{q}_n{n}_k{k}_d{d}.json">certificate</a>'
        if src == 'ANCH':
            return (f'no \\([{n},{k},{d}]\\) code by linear programming with split weight distributions with respect to a word '
                    f'of minimum weight of the dual code, <a href="{REPO}/blob/master/paper/lp_anchored/anch_q{q}_n{n}_k{k}_d{d}.json">certificate</a>')
        if src.startswith('SEARCH:'):
            return (f'no \\([{n},{k},{d}]\\) code by an exhaustive computer search, '
                    f'<a href="{REPO}/tree/master/paper/{src[7:]}">programs and logs</a>')
        if src == 'DUAL':
            return (f'no \\([{n},{k},{d}]\\) code by linear programming with a case distinction on the minimum distance of the dual code, '
                    f'<a href="{REPO}/blob/master/paper/lp_dual/q{q}_n{n}_k{k}_d{d}.json">certificate</a>')
        return f'no \\([{n},{k},{d}]\\) code {cite(src)}'
    if rule == 'johnson':
        return f'no [{n},{k},{U[(n, k)] + 1}] code by the Johnson bound as sharpened by Brouwer and Tolhuizen {cite("BT1993")}'
    return RULE[rule].format(m=par[0], j=par[1])

CSS = '''body { margin: 0; font-family: "DejaVu Sans", "Noto Sans", "Segoe UI", sans-serif; color: #000; }
nav { display: flex; flex-wrap: wrap; background: hsl(230, 40%, 90%); position: sticky; top: 0; z-index: 3; }
nav a { padding: 8px 14px; color: #000; text-decoration: none; }
nav a:hover, nav a.active { background: hsl(230, 40%, 80%); }
main { padding: 0 16px 24px; }
p, li { line-height: 150%; }
a { color: #1a3a8a; }
.wrap { overflow: auto; max-height: calc(100vh - 170px); border: 1px solid #ccc; }
table.grid { border-collapse: separate; border-spacing: 0; font-size: 12px; }
table.grid th, table.grid td { border-right: 1px solid #e2e2e2; border-bottom: 1px solid #e2e2e2; padding: 1px 3px; text-align: center; white-space: nowrap; }
table.grid thead th { position: sticky; top: 0; background: #f3f3f3; z-index: 2; }
table.grid tbody th { position: sticky; left: 0; background: #f3f3f3; z-index: 1; }
table.grid td.e { color: #777; }
table.grid td.n, .key span.n { background: hsl(140, 45%, 85%); }
table.grid td.c, .key span.c { background: hsl(40, 90%, 85%); }
table.grid td.x, .key span.x { background: hsl(0, 70%, 88%); }
table.grid td.l, .key span.l { background: hsl(205, 70%, 86%); }
table.grid td.nl { background: linear-gradient(135deg, hsl(140, 45%, 85%) 50%, hsl(205, 70%, 86%) 50%); }
.key span.e { color: #777; }
table.grid td:hover { outline: 1px solid #000; cursor: pointer; }
table.grid td.pin { outline: 2px solid #1a3a8a; }
.key span { display: inline-block; padding: 0 6px; margin-right: 6px; border: 1px solid #ccc; font-size: 12px; }
#info { min-height: 3em; font-size: 13px; }
table.list { border-collapse: collapse; display: block; overflow-x: auto; max-width: 100%; }
table.list th, table.list td { border-bottom: 1px solid #ccc; padding: 3px 10px; text-align: left; }
'''

SCRIPT = '''<script>
const info = document.getElementById('info');
const grid = document.querySelector('table.grid');
let pinned = null;
grid.addEventListener('mouseover', e => {
  const td = e.target.closest('td'); if (pinned || !td || !td.dataset.n) return;
  show(td);
});
grid.addEventListener('click', e => {
  const td = e.target.closest('td'); if (!td || !td.dataset.n) return;
  if (pinned) pinned.classList.remove('pin');
  pinned = (pinned === td) ? null : td;
  if (pinned) pinned.classList.add('pin');
  show(td);
});
function show(td) {
  info.innerHTML = td.dataset.t;
  if (window.renderMathInElement) renderMathInElement(info);
}
</script>'''

def build(indep):
    os.makedirs('docs', exist_ok=True)
    open('docs/style.css', 'w').write(CSS)
    rows_overview = []; notes = []; total_weaker = 0
    for q, nmax in FIELDS.items():
        ct, U, why, done, roots, UR, L, why_l = ours(q, indep, nmax)
        stat = {'better': 0, 'weaker': 0, 'unproven': 0, 'exact': 0, 'open': 0, 'lbetter': 0}
        lroots = set()
        root_txt = ', '.join(f'\\(d_{q}({n},{k}) \\le {u}\\)' for n, k, u, _ in roots)
        head = ''.join(f'<th>{k}</th>' for k in range(1, nmax + 1))
        trs = []
        for n in range(1, nmax + 1):
            tds = []
            for k in range(1, nmax + 1):
                if k > n: tds.append('<td></td>'); continue
                lct, uct = ct[(n, k)]; u = U[(n, k)]; l = L[(n, k)]
                unproven = u > uct and UR[(n, k)] <= uct
                best = u if unproven else min(u, uct)
                cls = ''
                if u < uct: cls = 'n'; stat['better'] += 1
                elif unproven: cls = 'x'; stat['unproven'] += 1
                elif u > uct: cls = 'c'; stat['weaker'] += 1
                if l > lct:
                    stat['lbetter'] += 1; cls = 'nl' if cls == 'n' else (cls or 'l')
                    if lroot(why_l, (n, k)): lroots.add(lroot(why_l, (n, k)))
                if l == best: stat['exact'] += 1
                else: stat['open'] += 1
                if l == best and not cls: cls = 'e'
                if unproven:
                    why_unproven = ('codetables.de and MinT attribute it to an &ldquo;LP&rdquo; entry in Brouwer&rsquo;s '
                                    'database without a derivation, none of the linear programs here reproduces it, and '
                                    f'A.&nbsp;E.&nbsp;Brouwer could not confirm it from his records {cite("Brouwer2026pc")}')
                    is_root = any((n0, k0) == (n, k) for n0, k0, _, _ in roots)
                    ub_txt = (f'{reason(q, n, k, U, why)}. codetables.de {cite("Grassl")} shows the upper bound {uct}, '
                              + (f'which is presumably wrong: {why_unproven}' if is_root else
                                 f'which follows from {root_txt}; this bound is presumably wrong: {why_unproven}'))
                elif u <= uct: ub_txt = reason(q, n, k, U, why)
                else: ub_txt = f'codetables.de {cite("Grassl")}, not yet reproduced (our bound so far: {u})'
                lb_txt = (f'codetables.de, <a href="{CT.format(q=q, n=n, k=k)}">construction</a>' if l == lct else
                          f'{lreason(q, n, k, L, why_l)} (codetables.de: {lct})')
                t = f'\\([{n},{k}]_{q}\\): {dtex(l, best)}. Lower bound {l}: {lb_txt}. Upper bound {best}: {ub_txt}.'
                tds.append(f'<td class="{cls}" data-n="1" data-t="{html.escape(t)}">{iv(l, best)}</td>')
            trs.append(f'<tr><th>{n}</th>{"".join(tds)}</tr>')
        key = ''.join(f'<span class="{c}">{txt}</span>' for c, txt, cnt in (
            ('n', 'upper bound better than codetables.de', stat['better']),
            ('l', 'lower bound better than codetables.de', stat['lbetter']),
            ('c', 'upper bound taken from codetables.de, not yet reproduced', stat['weaker']),
            ('x', 'smaller upper bound of codetables.de based on a presumably wrong bound', stat['unproven']),
            ('e', 'exact', stat['exact'])) if cnt)
        if stat['unproven']:
            notes.append(f'For \\(q = {q}\\), codetables.de shows smaller upper bounds in {stat["unproven"]} entries. They follow '
                         f'from {root_txt}, which is presumably wrong (see the news below); the table shows the bounds proved here.')
        if stat['lbetter']:
            by = ['codes found here'] if any(why_l[x][1].startswith('CODE:') for x in lroots) else []
            for rk in sorted({why_l[x][1][4:] for x in lroots if why_l[x][1].startswith('REF:')}, key=lambda r: REFS[r]['num']):
                xs = sorted(x for x in lroots if why_l[x][1] == 'REF:' + rk)
                if len(xs) <= 2:
                    by.append('the ' + ' and '.join(f'\\([{m},{j},{L[(m, j)]}]_{q}\\)' for m, j in xs)
                              + f' code{"s" if len(xs) > 1 else ""} of {authors(rk)} {cite(rk)}')
                else:
                    by.append(f'{len(xs)} codes of {authors(rk)} {cite(rk)}')
            by = by[0] if len(by) == 1 else ', '.join(by[:-1]) + ' and ' + by[-1]
            notes.append(f'For \\(q = {q}\\), the lower bound is better than on codetables.de in {stat["lbetter"]} {"entry" if stat["lbetter"] == 1 else "entries"}, '
                         f'by {by}.')
        if stat['weaker']:
            notes.append(f'For \\(q = {q}\\), the upper bound of codetables.de is not yet reproduced in {stat["weaker"]} entries; '
                         'the table shows the bound of codetables.de there.')
        total_weaker += stat['weaker']
        status = '' if done >= nmax else f' The upper bounds are being recomputed; so far up to \\(n = {done}\\), beyond that the bounds of codetables.de are shown.'
        body = f'''<h1>Bounds on \\(d_{q}(n,k)\\)</h1>
<p>Rows: length \\(n\\), columns: dimension \\(k\\). An entry \\(a\\)&ndash;\\(b\\) means \\(a \\le d_{q}(n,k) \\le b\\). Move the mouse over an entry to see where the bounds come from; a click keeps the entry, a second click releases it.{status}</p>
<p class="key">{key}</p>
<p id="info">&nbsp;</p>
<div class="wrap"><table class="grid">
<thead><tr><th>n\\k</th>{head}</tr></thead>
<tbody>
{"".join(trs)}
</tbody>
</table></div>'''
        open(f'docs/q{q}.html', 'w').write(page(f'Bounds on d_{q}(n,k)', body, f'q{q}', SCRIPT))
        rows_overview.append(f'<tr><td><a target="_self" href="q{q}.html">\\({q}\\)</a></td><td>\\(n \\le {nmax}\\)</td><td>{stat["exact"]}</td><td>{stat["open"]}</td><td>{stat["better"]}</td></tr>')
    refs = ''.join(ref_item(r) for r in REFS.values())
    news = ''.join(f'<li>{d}: {t}' + (f' <a href="{u}">Certificates</a>.' if u else '') + '</li>' for d, t, u in NEWS)
    body = f'''<h1>Bounds on the minimum distance of linear codes</h1>
<p>A linear \\([n,k]_q\\) code is a \\(k\\)-dimensional subspace \\(C\\) of \\(\\mathbb{{F}}_q^n\\), where \\(\\mathbb{{F}}_q\\) is the field with \\(q\\) elements.
Its minimum distance \\(d\\) is the smallest Hamming distance between two distinct codewords, that is, the smallest number of coordinates
in which two distinct elements of \\(C\\) differ. Since \\(C\\) is linear, \\(d\\) is also the smallest number of nonzero coordinates of a nonzero codeword.
Such a code is called an \\([n,k,d]_q\\) code.
Let \\(d_q(n,k)\\) be the largest \\(d\\) such that an \\([n,k,d]_q\\) code exists. These tables give lower and
upper bounds for small parameters. {"Apart from the entries marked as not yet reproduced, every" if total_weaker else "Every"} upper bound is proved here:
by a published result, by linear programming with an exact certificate, or by an elementary construction from another entry.
The lower bounds are taken from <a href="https://codetables.de">codetables.de</a> for the time being, except for a few
entries with codes found here or in recent preprints; an open database of the corresponding codes is planned.</p>
<p>Other tables: <a href="https://codetables.de">codetables.de</a> by M. Grassl covers larger lengths, but many of its upper
bounds go back to Brouwer's tables of 2007 without a derivation on the entry pages.
<a href="http://mint.sbg.ac.at/table.php?i=c">MinT</a> covers fields of size up to 256.
<a href="http://mars39.lomo.jp/opu/griesmer.htm">Maruta's tables</a> give the exact values of \\(n_q(k,d)\\), the smallest \\(n\\) such that an \\([n,k,d]_q\\) code exists, for small \\(k\\).
Here {"almost " if total_weaker else ""}every upper bound can be traced back through the scripts and data in the <a href="{REPO}">repository</a>, and every
bound obtained by linear programming has a certificate that can be checked in exact arithmetic.</p>
<p>All content of these pages was produced by Claude Opus 5.5 (Anthropic).</p>
<table class="list">
<tr><th>\\(q\\)</th><th>range</th><th>exact</th><th>open</th><th>upper bound better than codetables.de</th></tr>
{"".join(rows_overview)}
</table>
{"".join(f"<p>{x}</p>" for x in notes)}
<h2>News</h2>
<ul>{news}</ul>
<h2>References</h2>
<ol>{refs}</ol>
<p style="font-size:13px">Maintained by <a href="https://sambale.be/">Benjamin Sambale</a>. Generated {datetime.date.today().isoformat()}.</p>'''
    open('docs/index.html', 'w').write(page('Bounds on linear codes', body, 'home'))

if __name__ == '__main__':
    build(sys.argv[1])
