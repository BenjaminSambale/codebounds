# Bounds on the minimum distance of linear codes

Web pages: https://sambale.be/codebounds/

A linear $[n,k]_q$ code is a $k$-dimensional subspace $C$ of $\mathbb{F}_q^n$, where $\mathbb{F}_q$ is the field with $q$ elements.
Its minimum distance $d$ is the smallest Hamming distance between two distinct codewords, that is, the smallest number of coordinates in which two distinct elements of $C$ differ.
Since $C$ is linear, $d$ is also the smallest number of nonzero coordinates of a nonzero codeword.
Such a code is called an $[n,k,d]_q$ code.
Let $d_q(n,k)$ be the largest $d$ such that an $[n,k,d]_q$ code exists.
This repository contains complete tables of lower and upper bounds on $d_q(n,k)$ for

| $q$ | 2 | 3, 4 | 5, 7, 8, 9 |
|---|---|---|---|
| $n$ | $\le 128$ | $\le 64$ | $\le 32$ |

The upper bounds are computed from scratch. They come from

* the Singleton bound,
* published nonexistence results (`data/facts_literature.txt`, references in `data/references.tsv`),
* the tables of T. Maruta on $n_q(k,d)$ for small $k$ (downloaded by `src/fetch_maruta.py`),
* for $q = 2$, the Johnson bound as sharpened by Brouwer and Tolhuizen (`src/johnson.py`),
* the Delsarte linear programming bound with additional restrictions (`src/lpbound.py`): weights excluded by the
  tables computed so far; bounds for constant weight codes ($A_w \le A_q(n,d,w)$, and likewise for the dual code
  with the known lower bound on its minimum distance), for $q = 2$ with the estimates (14)-(17) of Johnson
  (IEEE Trans. Inform. Theory 17 (1971), 466-478); for $q = 2$ the inequalities of Brouwer
  (IEEE Trans. Inform. Theory 39 (1993), 677-680) for words of large weight and for words of weight divisible by 4;
  for $q = 2$ the Johnson bounds of 1962 and 1971 as linear inequalities in the weight distribution, which is
  possible since in a linear code every codeword sees the weight distribution as its distance distribution.
  Every such bound has an exact certificate (`results/q*/certs/`, checked by `src/verify_lp.py`),
* the nonexistence of a $[24,8,12]_3$ code, which follows from the uniqueness of the $[23,7,12]_3$ code
  (Bouyukliev and Simonis 2002) and the covering radius 10 of that code (`src/no_24_8_12_ternary.py`,
  output in `results/no_24_8_12_ternary.out`),
* the nonexistence of $[15,8,7]_7$, $[16,10,6]_7$, $[21,16,5]_7$ and $[16,9,7]_8$ codes, by exhaustive computer searches (`paper/search15/`, `paper/search16/`, `paper/search21/`, `paper/search16q8/`), and hence of $[21,5,15]_7$ codes,
* every monomial automorphism of a $[23,18,5]_9$ code is a scalar multiple of the identity, by a search with prescribed automorphisms (`paper/search23q9/`),

propagated through elementary constructions (zero coordinate, subcode, shortening, puncturing, parity extension,
residual code, construction $Y_1$).
Upper bounds of [codetables.de](https://codetables.de) that are presumably wrong are listed in
`data/unproven_codetables.txt` (at present $d_3(33,18) \le 9$); in all entries whose displayed upper bound follows from
such a value, the web pages show the bound proved here and mark the entry.
Every other upper bound of codetables.de in the range of the tables is reproduced.
(Should an upper bound of codetables.de not be reproduced, the web pages show it and mark the entry.)
The lower bounds are taken from codetables.de for the time being, except for the codes found here (`paper/search*/codes.json`) and the codes from the literature (`data/codes_literature.json`, at present binary codes from the preprints arXiv:2612.18678, arXiv:2612.07889, arXiv:2612.30175 and the report GSI-R-0017, see `SOURCES.md`), whose lower bounds are propagated by the same elementary constructions. `python3 src/codes.py` checks all of them: codes stored with a parity check matrix via the MacWilliams identities, codes stored with a generator matrix by the Brouwer-Zimmermann program `src/mindist.c` (compile with `gcc -O3 -march=native -fopenmp -o src/mindist src/mindist.c`).

## Layout

| path | content |
|---|---|
| `data/facts_literature.txt` | `N q n k d key`: there is no $[n,k,d]_q$ code, proved in the reference `key` |
| `data/codes_literature.json` | codes from the literature that are better than codetables.de, with parity check matrix or generator matrix, the reference key `ref` and the origin of the matrix `source` |
| `data/references.tsv` | the references |
| `data/unproven_codetables.txt` | `q n k u`: the upper bound $d_q(n,k) \le u$ of codetables.de is presumably wrong |
| `results/q*/bounds.txt` | upper bounds, lines `q n k u` |
| `results/q*/facts_lp.txt` | bounds obtained by linear programming, `N q n k d LPb` with batch number $b$ |
| `results/q*/certs/*.json` | the corresponding certificates |
| `results/q*/log.txt` | log of the computation |
| `src/` | scripts |
| `docs/` | generated web pages |
| `paper/` | the note *Improved upper bounds in the tables of linear codes* (`codetables.tex`, `codetables.pdf`) and its data: the improved entries (`changes.csv`), the entries whose displayed upper bound is not justified on its entry page (`unjustified_cells.txt`, lines `q n k u` with the bound $u$ derived there; the three entries for $q = 3$ are proved in `lp_large/`), nonexistence results for lengths beyond the range of `results/` (`lp_large/`: the facts in `facts.txt`, their certificates in `certs/`, which use the plain Delsarte linear program without table lookups and are checked by `python3 src/verify_lp.py /dev/null paper/lp_large/certs/*.json`, and the entries of codetables.de they improve in `changes.csv`, where `previous_ub` is the upper bound before these results), solutions of the linear program for the nine unjustified entries not settled by `lp_large/` and for $[33,18,10]_3$, also with $B_j=0$ for $1\le j\le 11$ (`lp_feasible/`: exact rational points with the excluded weights obtained from the smaller of the bounds displayed by codetables.de and the bounds of this repository, checked by `python3 src/lp_feasible.py check paper/lp_feasible/*.json`; a weaker table excludes fewer weights, so the linear program has a solution for it as well), nonexistence results from a run of the linear program over a part of the open entries of codetables.de beyond the range of `results/` (`lp_sweep/`: the certificates in `certs/`, their order in the run in `order.txt`, and in `table.txt` the upper bounds they use, which are those displayed by codetables.de on 28.11.2026, lowered by `results/`, `lp_large/` and the published results, except for the unjustified entries and $\mathrm{ub}_3(33,18)=9$ with the bounds derived from it; `python3 src/verify_chain.py paper/lp_sweep/table.txt paper/lp_sweep/order.txt paper/lp_sweep/certs` checks every certificate against `table.txt` and the certificates before it; `changes.csv` lists the entries of codetables.de they improve, with `ct_mint_ub` the bound obtained from codetables.de and MinT, `beyond_mint` = 1 where the new bound is also smaller than that), nonexistence results from the linear program with a case distinction on the minimum distance of the dual code (`lp_dual/`: the certificates, their order in `order.txt`, and in `table.txt` the upper bounds they use, which are those displayed by codetables.de on 28.11.2026, except for $\mathrm{ub}_3(33,18)$ and bounds derived from it, where the larger bound that does not depend on $\mathrm{ub}_3(33,18)=9$ is used, and entries lowered by `results/`, `changes.csv` and `lp_sweep/changes.csv`; `python3 src/verify_dual.py paper/lp_dual/table.txt $(sed 's|^|paper/lp_dual/|' paper/lp_dual/order.txt)` checks every certificate against `table.txt` and the certificates before it; `changes.csv` lists the entries of codetables.de they improve, with `previous_ub` the bound before these results and `beyond_mint` = 1 where the new bound is also smaller than the bound of MinT; these entries are also contained in `paper/changes.csv`, except for 47 entries of `lp_sweep/changes.csv`), nonexistence results from linear programs for the split weight distributions with respect to a word of minimum weight of the dual code, for every admissible minimum distance of the dual code (`lp_anchored/`: one file per result with the linear programs, the Farkas multipliers and the upper bounds looked up while the linear programs were built; the linear programs are produced by `src/anch2.py` and the certificates by `src/anchored_certs.py`; `python3 src/verify_anchored.py paper/lp_anchored/*.json` checks the certificates against the stored linear programs, and `src/build_site.py` checks that the upper bounds looked up are proved here), the program `rigid.c` with the stored $[32,13,10]_2$ code (`gen32.txt`, `par32.txt`), and the programs of the search for a $[33,18,10]_3$ code (`search33/`: `t3.c` minimum distance and coset leader weights, `drv.py` subcodes of the $[36,18,12]_3$ code, `qcprep.py` and `qc3.c` quasi-cyclic and quasi-twisted codes; `drv.py` reads the entry pages of codetables.de for $[33,18]_3$ and $[23,7]_3$, which are not part of the repository), and the exhaustive search showing that there is no $[15,8,7]_7$ code (`search15/`: `cw15.py` writes the coset weights of the $[8,2,7]_7$ code to the current directory, `search15.py LO HI` searches over the orbit representatives `LO` to `HI`-1 in that directory, the logs of the run over all 20 orbits are in `logs/`, `search15dt.py` is the same search for the minimum distance given by the environment variable `DT` and served as a test with `DT=6`, `verify15.py` computes the weight distribution of a code found, and `result.json` records the result and the upper bound $d_7(15,7) \le 7$ it uses, which `src/build_site.py` checks), and the same kind of search showing that there is no $[16,10,6]_7$ code (`search16/`: `amds.py` is the search of `search15/` for general parameters, with the cases in `CASES`; `EXPORT=FILE python3 amds.py CASE 0 0` writes the coset weights, the orbit representatives and the candidates for the C program `amdsc.c` (`amdsc FILE LO HI`), which carries out the same search much faster; the logs of the cases with minimum distance $8$ and $9$ of the dual code are in `logs/`; `arc8.py` checks that every set of $8$ points of the projective plane over $\mathbb{F}_7$ without three collinear points lies on a conic; `result.json` as in `search15/`), and the search for $[n,n-5,5]_7$ codes (`search19/`: the codes found in `codes.json`; `amds.py` as in `search16/`, with cases given as JSON files and the symmetry group computed as the stabilizer of the point set; `arcs.py` classifies the arcs used as the MDS code $D$; `driver.py` treats $n = 20, 21, \ldots$ in turn and stops at the first $n$ without a code; `STATUS.txt` its progress; `mw.py` the independent check of a code found; the $[19,14,5]_7$ code was found with `amdsc` on the case $j = 13$ of $n = 19$, the $[20,15,5]_7$ code in `n20_j13_2.log`), and the search showing that there is no $[16,9,7]_8$ code (`search16q8/`: `amdsq.py`, `amdsc2.c` and `arcsq.py` are versions of `amds.py`, `amdsc.c` and `arcs.py` of `search19/` for arbitrary fields $\mathbb{F}_q$ with $q \le 9$, computing with addition and multiplication tables; the cases $j = 7$ (two classes of 9-arcs in $\mathrm{PG}(2,8)$) and $j = 8$ in the JSON files; `runq8.sh` runs all of them; `logs/` with the log of $j = 8$ compressed; `result.json` as in `search15/`), and the search showing that there is no $[21,16,5]_7$ code (`search21/`: `n21_j13.json` and `n21_j14.json` are the cases of a hyperplane with $8$ and $7$ of the points given by a parity check matrix for `amds.py` and `amdsc` of `search19/`, with the logs in `logs_j13_j14/`; for a hyperplane with $6$ points, `arc6.py` shows that the $6$-arcs of $\mathrm{PG}(3,7)$ are projectively equivalent, `prep15.py` writes `prep15.txt` (the arc and the generators of the group used), `j15c.c` and `j15f.c` search the remaining $15$ points (`j15f.c` with lookup tables and a split of a class at the root), `run21.sh` runs all $126$ jobs with `queue15b.sh`, the logs are in `logs/`, `hyp.py` lists the hyperplane intersection numbers of a set found, as in the test `logs/et20_c1.log`; `result.json` and `result_dual.json` record the results, the latter for $[21,5,15]_7$, whose dual would be a $[21,16,5]_7$ code), and the search with prescribed automorphisms that found the $[18,12,6]_9$ code (`search18q9/`: `presc5.c` searches for sets of points of $\mathrm{PG}(K-1,q)$, any $R$ of them linearly independent, that are unions of orbits of a given matrix; `mats9.txt` holds the matrices used for $\mathrm{PG}(5,9)$, one for each class of subgroups of order 2, 3 and 5; the code is in `codes.json`, found with the matrix `2_2` in `logs/n18_2_2.log`; `verify9.py` checks it independently), and the same search that found a $[22,17,5]_9$ code and four inequivalent $[21,16,5]_9$ codes not obtained by shortening it (`search22q9/`: `genmats.py q K R N` lists matrices of prime order of $\mathrm{GL}(K,q)$, here in `mats_q9_K5_R4_N21.txt` and `mats_q9_K5_R4_N22.txt`, run with `presc5.c` of `search18q9/` for 15 and 30 minutes each; the logs are in `logs/`, `verify_sol.py` computes the minimum distance of the code in a log; `codes.json` holds the $[22,17,5]_9$ code, found with the matrix `u3_32`), and the search showing that every monomial automorphism of a $[23,18,5]_9$ code is a scalar multiple of the identity (`search23q9/`: for the matrices `c5_1`, `c7_1`, `u3_221` and `u3_311` of `mats_q9_K5_R4_N23.txt` the search is `presc5.c` of `search18q9/`, with the logs `logs/q9_K5_R4_N23_*.log`; for the unipotent matrix with Jordan blocks of sizes 3 and 2 and for the involution with eigenspaces of dimensions 3 and 2, `prescg8.c` searches for unions of orbits of the group generated by given matrices that contain given points, uses the group generated by further given matrices for symmetry on `LEVELS` levels (default 2), as described after the proposition on $[23,18,5]_9$ codes in the note, and branches on sets of pairwise incompatible orbits below; `mkargs.py NAME [MAXSOL]` writes its arguments after `q K R N` for `u32_23`, `d2_23` and the tests `u32_22` and `u32_20`; the runs were `LEVELS=3 ./prescg8 9 5 4 23 $(python3 mkargs.py u32_23)` (`logs/u32_23_L3.log`, with `LEVELS=2` in `logs/u32_23_L2.log`) and `SPLIT=4 PART=P LEVELS=3 ./prescg8 9 5 4 23 $(python3 mkargs.py d2_23)` for `P` = 0, 1, 2, 3 (`logs/d2_23_p*.log`); the tests list all solutions (`MAXSOL` = 0) for 22 points (`logs/u32_22_all_L3.log`) and 20 points (`logs/u32_20_all_L3.log.gz`, and `logs/u32_20_all_L2.log.gz` with two levels, stopped after the first two second-level representatives); `wdset.py LOG` lists the distributions of hyperplane intersection numbers of the sets in a log (`logs/wd_*.txt`), and `splitr2.py LOG R2` extracts the sets found below the second-level representative `R2`) |
| `cache/` | downloaded tables (not part of the repository) |

## Reproducing

The scripts need Python 3 and, for the linear programs, the exact LP solver [SoPlex](https://soplex.zib.de).

```sh
python3 src/fetch_codetables.py        # codetables.de -> cache/codetables/
python3 src/fetch_maruta.py            # Maruta's tables -> cache/facts_maruta.txt
python3 src/verify_all.py 2 results/q2 128    # likewise for q = 3, 4 (n <= 64) and q = 5, 7, 8, 9 (n <= 32)
gcc -O3 -march=native -fopenmp -o src/mindist src/mindist.c    # checks the codes given by generator matrices
python3 src/build_site.py results
```

`verify_all.py` checks all certificates batch by batch in exact arithmetic against the bounds obtained from the
published results and the earlier batches, without SoPlex and without codetables.de, and compares the result with
`bounds.txt` (with `--write` it replaces `bounds.txt`).

The certificates in `results/` were found in several passes. `independent.py` works through the lengths
$n = 1, 2, \dots$ in turn; the certificates found for length $n$ form batch $n$ and only use bounds obtained before.
`extra_pass.py` goes through the lengths once more, using everything found so far and the linear program with the
additional inequalities; its certificates form the batches $1000p + n$ for pass $p$. Some passes only tested the
entries where codetables.de has a better upper bound, others all open entries (option `all`); the passes and their
ranges are recorded in `results/q*/log.txt`. The additional inequalities in `src/lpbound.py` were extended between
the passes, so the certificates of earlier passes use fewer of them. A new computation with the current code, for
instance

```sh
SOPLEX=/path/to/soplex python3 src/independent.py 2 results/q2 128 6
SOPLEX=/path/to/soplex python3 src/extra_pass.py 2 results/q2 128 2 6 all
python3 src/verify_all.py 2 results/q2 128 --write
```

may produce different certificates. codetables.de is only used to decide which bound the linear program should aim
for.

## Use of AI

All content of this repository was produced by Claude Opus 5.5 (Anthropic).

## Corrections

Please report errors, missing results or new bounds as an issue.

## License

The scripts in `src/` and the programs in `paper/` (`rigid.c` and `search33/`) are licensed under the MIT License,
see `LICENSE`.

The data in `data/`, `results/` and `paper/` and the generated web pages in `docs/` are dedicated to the public domain under
CC0 1.0, see `LICENSE-CC0`, with the following exceptions:

* The lower bounds shown on the web pages are taken from codetables.de and are not covered by this dedication. Please cite them as requested on
  [codetables.de](https://codetables.de/citation.php): M. Grassl, Bounds on the minimum distance of linear codes and
  quantum codes, online available at http://www.codetables.de.
* `docs/katex/` contains KaTeX 0.16.22, licensed under the MIT License, see `docs/katex/LICENSE`.
