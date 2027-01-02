# Sources

Collections and papers relevant to this project. Dates are the latest updates visible on the
respective pages, checked on 28 November 2026.

## Tables of bounds

| source | coverage | latest update | used here |
|---|---|---|---|
| M. Grassl, [codetables.de](https://codetables.de) | d_q(n,k) for q = 2,3,4,5,7,8,9, n up to 256, 243, 256, 130, 100, 130, 130 | new codes listed until 2025-12-11 on the [updates page](https://codetables.de/updates.html); binary upper bounds marked "from Brouwer's table (as of 2007-02-13)" | lower bounds (for the time being), comparison |
| T. Maruta, [Griesmer bound](http://mars39.lomo.jp/opu/griesmer.htm) | n_q(k,d) for q = 3,...,9 and small k (3 to 6) | 2026-09-08 | nonexistence and existence statements (`src/fetch_maruta.py`) |
| S. Ball, [Table of bounds on three dimensional linear codes](https://web.mat.upc.edu/simeon.michael.ball/codebounds.html) | (n,r)-arcs in PG(2,q), q ≤ 19, i.e. k = 3 | November 2019 | not used (k = 3 is settled for q ≤ 9, see Maruta) |
| R. Schürer, W. Ch. Schmid, [MinT](http://mint.sbg.ac.at/table.php?i=c) | linear codes over fields of size up to 256; maximal d, maximal k, or minimal n | database 2024-09-05 | compared for the whole range here: no upper bound is stronger than ours apart from the 43 ternary entries depending on [33,18]_3, where MinT shows the value of codetables.de; MinT derives some upper bounds itself (linear programming bound for orthogonal arrays, Plotkin bound, construction Y1) and contains the 9 entries for q = 7, 8 where we improve codetables.de; it lists 4 ternary lower bounds better than codetables.de ([56,19] and [57,20]: 20, [61,15]: 26, [62,11]: 32), based on "DaH" codes from Brouwer's database |
| T. Feulner, [Bayreuth bound tables](https://www.algorithm.uni-bayreuth.de/en/research/Coding_Theory/Bounds/q2.html) | copy of codetables.de with his improvements, q = 2,...,9 (for q = 2 up to n = 68) | 2012 | compared for the whole range here: no bound is stronger than ours or than codetables.de, apart from the ternary entries depending on [33,18]_3 |
| A. E. Brouwer, tables of bounds | binary and small q | 2007 (taken over by codetables.de) | indirectly |

## Databases of codes

| source | content | access |
|---|---|---|
| Magma, database of best known linear codes | about 127,000 codes for q = 2,...,9, maintained together with codetables.de | commercial; locally V2.25 with data from June 2017, current version V2.29 |
| M. Braun, A. Kohnert, A. Wassermann, [Best Linear Codes](https://www.algorithm.uni-bayreuth.de/en/research/Coding_Theory/Linear_Codes_BKW/) | generator matrices of codes with prescribed automorphism groups, q = 2,...,9, dimensions about 3 to 17 | open web pages, last addition 2013-03-11 |
| I. Bouyukliev, S. Bouyuklieva, S. Kurz, [Database with linear codes](https://zenodo.org/records/3957236) | generator matrices of all inequivalent codes for the parameters classified in "Computer classification of linear codes" (see below), format of Q-Extension | Zenodo, CC BY 4.0, 1.9 GB |
| E. Z. Chen, N. Aydin, A database of linear codes over F_13 with minimum distance bounds and new quasi-twisted codes from a heuristic search algorithm, J. Algebra Comb. Discrete Appl. 2 (2015), 1-16, [doi:10.13069/jacodesmath.36947](https://doi.org/10.13069/jacodesmath.36947) | q = 13, n ≤ 150, 3 ≤ k ≤ 6; polynomials of the new quasi-twisted codes in the paper, the other codes on request | paper |
| GUAVA (GAP package) | best known linear codes after older tables of Brouwer | open source; incomplete according to the Magma handbook |

## Software

| source | content |
|---|---|
| GitHub user filipion, [Optimal-linear-codes](https://github.com/filipion/Optimal-linear-codes) | Google Summer of Code 2018 for SageMath: juxtaposition, (u,u+v), product codes, construction X, Goppa codes in Sage, and a prototype of a code table; last commit 2018-08-14 |
| [SoPlex](https://soplex.zib.de) | exact rational LP solver, used for the linear programming bounds (`src/lpmp.py`) |

## Nonexistence results not contained in codetables.de

Used in `data/facts_literature.txt`.

* I. Bouyukliev, E. Jacobsson, Results on binary linear codes with minimum distance 8 and 10, IEEE Trans. Inform. Theory 57 (2011), 6089-6093, [doi:10.1109/TIT.2011.2162264](https://doi.org/10.1109/TIT.2011.2162264), [arXiv:1006.0109](https://arxiv.org/abs/1006.0109)
* C. J. Tjhai, M. Tomlinson, M. Grassl, There is no binary [35,10,13] code, IEEE Trans. Inform. Theory 57 (2011), 6094-6096, [doi:10.1109/TIT.2010.2100803](https://doi.org/10.1109/TIT.2010.2100803)
* T. Feulner, Classification and nonexistence results for linear codes with prescribed minimum distances, Des. Codes Cryptogr. 70 (2014), 127-138, [doi:10.1007/s10623-012-9700-8](https://doi.org/10.1007/s10623-012-9700-8)
* S. Bouyuklieva, I. Bouyukliev, Classification of linear codes by extending their residuals, ICMS 2020, Lecture Notes in Comput. Sci. 12097, 173-180, [doi:10.1007/978-3-030-52200-1_17](https://doi.org/10.1007/978-3-030-52200-1_17)
* S. Kurz, The [46,9,20]_2 code is unique, Adv. Math. Commun. 15 (2021), 415-422, [doi:10.3934/amc.2020074](https://doi.org/10.3934/amc.2020074)
* S. Kurz, I. Landjev, A. Rousseva, Classification of 3 mod 5 arcs in PG(3,5), Adv. Math. Commun. 17 (2023), 172-206, [arXiv:2108.04871](https://arxiv.org/abs/2108.04871) (nonexistence of [104,4,82]_5)
* Z. Tang, X. Fan, There is no binary linear [65,9,29] code, preprint, [arXiv:2611.24997v1](https://arxiv.org/abs/2611.24997v1)
* S. Kurz, Optimal self-orthogonal binary linear codes, preprint, [arXiv:2610.39870v2](https://arxiv.org/abs/2610.39870v2) (nonexistence of [93,9,44]_2)
* D. Thornburgh, A new upper bound for Sidon sets in F_2^{4k+3}, preprint, [arXiv:2609.27731v1](https://arxiv.org/abs/2609.27731v1) (nonexistence of [253,238,5]_2)
* V. Grauman, Sidon sets in F_2^{11} and the nonexistence of a binary [48,37,5] code, preprint, [doi:10.5281/zenodo.25024283](https://doi.org/10.5281/zenodo.25024283) (nonexistence of [48,37,5]_2 and [85,73,5]_2)
* V. Grauman, The maximum size of a Sidon set in F_2^{11}, preprint, [arXiv:2612.35052v1](https://arxiv.org/abs/2612.35052v1) (a Sidon set in F_2^{12} has at most 82 elements, Corollary 1.5, that is, nonexistence of [82,70,5]_2)

## Codes not contained in codetables.de

Used in `data/codes_literature.json`; the minimum distances of the codes given by generator matrices are checked by `src/mindist.c`.

* V. Grauman, I. Sobolev, Binary distance-five codes via affine-fiber extensions of quadratic APN graphs, preprint, [arXiv:2612.18678v1](https://arxiv.org/abs/2612.18678v1) ([85,72,5]_2, parity check matrix from the ancillary file `certificates/85_72/parity_check_85_72_5_rows.txt`)
* S. Duplichan, A database of binary cyclic codes of length up to 256, and 778 improved binary linear codes, preprint, [arXiv:2612.07889v2](https://arxiv.org/abs/2612.07889v2), data [doi:10.5281/zenodo.25472920](https://doi.org/10.5281/zenodo.25472920) ([109,46,22]_2 and [115,39,27]_2 by Construction Y1 from cyclic codes of length 127, generator matrices rebuilt from `construct.g`, results R849 and R847; his other codes with n <= 128 are derived from these two)
* Z. Zhang et al., Improved lower bounds on binary linear codes via graded Construction X, parity extensions, and shared-check puncturing, preprint, [arXiv:2612.30175v1](https://arxiv.org/abs/2612.30175v1) (102 improved entries with n <= 128; the generator matrices are not published; 11 codes with 72 <= n <= 81 from the project page [MathRSI ECC intervals](https://lisresearchgroup.github.io/math-rsi/ecc-intervals.html), which the preprint contains, in two cases with a larger distance)
* K. Kumar, Candidate binary linear codes, Generalised Superintelligence, report GSI-R-0017, [web page](https://generalised.si/research/candidate-binary-codes) ([111,37,27]_2, generator matrix `cert_111_37_u10.json`)

## Further results used

* I. Bouyukliev, J. Simonis, Some new results for optimal ternary linear codes, IEEE Trans. Inform. Theory 48 (2002), 981-985, [doi:10.1109/18.992814](https://doi.org/10.1109/18.992814) (uniqueness of the [23,7,12]_3 code, used in `src/no_24_8_12_ternary.py`)
* Y. Edel, J. Bierbrauer, 41 is the largest size of a cap in PG(4,4), Des. Codes Cryptogr. 16 (1999), 151-160, [doi:10.1023/A:1008389013117](https://doi.org/10.1023/A:1008389013117) (no [42,37,4]_4 code)
* J. W. P. Hirschfeld, L. Storme, The packing problem in statistics, coding theory and finite projective spaces: update 2001, in: Finite Geometries, Dev. Math. 3, Kluwer, 2001, 201-246, [doi:10.1007/978-1-4613-0283-4_13](https://doi.org/10.1007/978-1-4613-0283-4_13) (caps in PG(3,4): no [18,14,4]_4 code; arcs in PG(4,8) and PG(4,9): no [10,5,6]_8 and no [11,5,7]_9 code)
* A. E. Brouwer, L. M. G. M. Tolhuizen, A sharpening of the Johnson bound for binary linear codes and the nonexistence of linear codes with Preparata parameters, Des. Codes Cryptogr. 3 (1993), 95-98, [doi:10.1007/BF01388407](https://doi.org/10.1007/BF01388407) (`src/johnson.py`)
* S. M. Johnson, A new upper bound for error-correcting codes, IRE Trans. Inform. Theory 8 (1962), 203-207, [doi:10.1109/TIT.1962.1057714](https://doi.org/10.1109/TIT.1962.1057714) (Johnson bound, also as an inequality in the linear program)
* S. M. Johnson, On upper bounds for unrestricted binary-error-correcting codes, IEEE Trans. Inform. Theory 17 (1971), 466-478, [doi:10.1109/TIT.1971.1054656](https://doi.org/10.1109/TIT.1971.1054656) (bounds (14)-(17) for constant weight codes in `cwbound_strong`; the improved Johnson bound of Sec. IV and VI as linear inequalities in `johnson71_rows`, both in `src/lpbound.py`)

## Related papers on methods

* A. E. Brouwer, The linear programming bound for binary linear codes, IEEE Trans. Inform. Theory 39 (1993), 677-680, [doi:10.1109/18.212302](https://doi.org/10.1109/18.212302) (additional inequalities used in `src/lpbound.py`)
* M. Kiermaier, A. Wassermann, J. Zwanzger, New upper bounds on binary linear codes and a Z_4-code with a better-than-linear Gray image, IEEE Trans. Inform. Theory 62 (2016), 6768-6771, [doi:10.1109/TIT.2016.2612654](https://doi.org/10.1109/TIT.2016.2612654), [arXiv:1503.03394](https://arxiv.org/abs/1503.03394) (linear programming with table lookups)
* I. Bouyukliev, S. Bouyuklieva, S. Kurz, Computer classification of linear codes, IEEE Trans. Inform. Theory 67 (2021), 7807-7814, [doi:10.1109/TIT.2021.3114280](https://doi.org/10.1109/TIT.2021.3114280), [arXiv:2002.07826](https://arxiv.org/abs/2002.07826)
