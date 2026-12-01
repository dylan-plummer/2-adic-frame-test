# 2-adic-frame-test

Note, programs and data for

> D. Plummer and A. Kovaľ, *Distance-regular graphs and Q-polynomial schemes excluded by the 2-adic frame test*,
> 1 December 2026.

The characteristic-vector (2-adic frame) test of
[srg-krein-equality-nonexistence](https://github.com/dylan-plummer/srg-krein-equality-nonexistence) (Theorem 3.1 with
Lemma 3.2) applies to every rational sum of primitive idempotents of a symmetric association scheme. Applied to
distance-regular graphs and to Williford's tables of feasible Q-polynomial schemes, it excludes:

- the distance-regular graph `{50,42,9;1,2,42}` (1326 vertices, locally Hoffman–Singleton) and three feasible
  antipodal covers listed by Geertsema, Godsil and Guo;
- 101 antipodal distance-regular covers `{n-1,(r-1)c2,1;1,c2,n-1}` of K_n with n ≤ 1300. 38 of them were excluded
  earlier (17 by classical conditions, 25 by Dakessian's rank congruence, four by both), so 63 are new as far as we
  know. Two infinite families are included: δ = 2 (Dakessian's Corollary 5.3) and δ = −3 (new);
- six open entries of Williford's tables of Q-polynomial schemes.

## Contents

| path | contents |
|---|---|
| `paper/` | `frame_test_drg.tex` (with `covers_rows.tex`, the rows of Table 2) and the compiled PDF |
| `code/frame_check.py` | the criterion (Theorem 3.1 + Lemma 3.2), the same file as in srg-krein-equality-nonexistence |
| `code/reproduce.py` | the distance-regular arrays of Table 1 and the multiplicities quoted in Section 2.2 (`data/reproduce.out`) |
| `code/cover_scan.py` | the scan of antipodal covers of K_n: feasibility (integrality, counting, Krein, absolute bound) and the test on every rational idempotent sum; `cover_scan.py 2 1300` gives `data/covers_a.tsv` and `data/covers_b.tsv` |
| `code/cover_table.py` | Table 2 (`--tex` gives `paper/covers_rows.tex`) and the counts of earlier exclusions |
| `code/classical.py` | BCN Theorem 4.4.4 and the Godsil–Hensel conditions (a)–(i) on the 101 arrays |
| `code/gh_original.py` | the conditions of the original Godsil–Hensel paper as printed, with its nine examples as controls (`data/gh_original.out`) |
| `code/thm42.py` | Dakessian's rank congruence (Theorem 4.2) on every array of the scan (`data/thm42_out.tsv`) |
| `code/families.py` | the two infinite families beyond n ≤ 1300 (`data/famA_fixed.out`, `data/famB_fixed.out`) |
| `code/family_scan.py` | incidence graphs of symmetric designs and antipodal covers of K_{n,n} (`data/designs.tsv`, `data/knn.tsv`) |
| `code/qpoly_frame_exact.py`, `code/galois_sums_exact.py`, `code/list_projector_sums_exact.py` | Williford's tables (Table 3) and the further BCN arrays; outputs in `data/recheck/` |
| `code/fetch_tables.sh` | downloads the Internet Archive copies (29 April 2025) of Williford's tables into `tables/` and checks their SHA-256 sums; the tables are not redistributed here |

## Run

Python 3 with SymPy and NumPy.

```
cd code
python3 reproduce.py
python3 cover_table.py && python3 cover_table.py --tex > ../paper/covers_rows.tex
python3 classical.py; python3 gh_original.py ../data; python3 thm42.py ../data
sh fetch_tables.sh
for T in qprim3table tableqbip4 tableqbip5; do python3 qpoly_frame_exact.py ../tables/wb25_$T.html; done
python3 galois_sums_exact.py; python3 list_projector_sums_exact.py
python3 cover_scan.py 2 1300 > covers.tsv      # the full scan is long; the stored data/covers_*.tsv come from it
cd ../paper && pdflatex frame_test_drg && pdflatex frame_test_drg
```

## License

CC BY 4.0 (`LICENSE`, `LICENSE-CC-BY-4.0.txt`).
