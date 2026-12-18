# Distance-regular graphs and Q-polynomial schemes excluded by the 2-adic frame test

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25394238.svg)](https://doi.org/10.5281/zenodo.25394238)

Dylan Plummer and Anton Kovaľ. Version 1.0, 17 December 2026. Archived at [doi:10.5281/zenodo.25394238](https://doi.org/10.5281/zenodo.25394238). Preprint: [`note/note.pdf`](note/note.pdf).

## Results

- **There is no distance-regular graph with intersection array {50,42,9;1,2,42}** (1326 vertices; Theorem 1.1).
  It is one of the two arrays of the locally Hoffman–Singleton problem; Makhnev and Nirova excluded it only for
  Terwilliger graphs.
- **None of 101 feasible antipodal distance-regular covers {n−1,(r−1)c₂,1;1,c₂,n−1} of K_n with n ≤ 1300 exists**
  (Theorem 1.2, Table 2). This includes the three covers {21,20,1;1,4,21}, {40,39,1;1,3,40} and {42,39,1;1,1,42}
  that Geertsema, Godsil and Guo list as feasible. Of the 101, 38 were excluded before (17 by classical conditions,
  25 by Dakessian's rank congruence, four by both). Eight more give a fusion strongly regular graph excluded by
  Kovaľ's Theorem 1.1 on pseudo-generalized quadrangles. The remaining 55 lie outside these comparisons.
- **Three infinite families** (Section 4.5): the triple covers of K_{q²} with δ = 2 (Theorem 4.1, also Dakessian's
  Corollary 5.3), a new family of (4c+2)-fold covers of K_{4c²+2c−1} with δ = −3 (Theorem 4.2), and a new family of
  6-fold covers of K_{6q²−q} with c₂ = q², for q or q/2 odd with all prime factors ≡ 1 (mod 4) (Theorem 4.3; q = 2 is
  the Geertsema–Godsil–Guo cover {21,20,1;1,4,21}).
- **Six open entries of Williford's tables** of feasible Q-polynomial schemes do not exist (Theorem 1.3, Table 3);
  two of them (812 and 7372 points) need the scheme itself, not only a fusion strongly regular graph.

## Method

The characteristic-vector (2-adic frame) test of
[srg-krein-equality-nonexistence](https://github.com/dylan-plummer/srg-krein-equality-nonexistence)
([doi:10.5281/zenodo.24747905](https://doi.org/10.5281/zenodo.24747905), Theorem 3.1 with Lemma 3.2) applies to
every rational sum of primitive idempotents of a symmetric association scheme.

- Such a sum is, up to a scalar, the Gram matrix of an integral tight frame indexed by the points of the scheme.
- A characteristic vector of a maximal integral lattice containing the frame has a norm congruence. Comparing it with
  the 2-adic determinant of the frame space gives a condition mod 4 that the parameters must satisfy (Theorem 2.1).
- Every result is a single sum that fails this condition, read off from the intersection or Krein array alone. No
  local or automorphism assumption is made.

## Verify

```sh
./verify_all.sh            # about 4 minutes; Python 3.10+ with SymPy
./verify_all.sh --tables   # also Section 5: downloads the archived Williford tables and checks their SHA-256 sums
./verify_all.sh --scan     # also reruns the full scan of covers with n <= 1300 into a temporary directory
```

| path | contents |
|---|---|
| `note/` | `note.tex` (with `covers_rows.tex`, the rows of Table 2) and the compiled `note.pdf` |
| `note/figures/` | `mkfig.py` writes Figures 1–2 from `verify/cover_table.txt` (standard library): the scan as a flow of counts, and the 101 excluded covers in the (n, r) plane (data in `covers.tsv`) |
| `verify/frame_check.py` | the criterion (Theorem 2.1), the same file as in srg-krein-equality-nonexistence |
| `verify/reproduce.py` | Table 1, the further failing sums of Section 3 and the side results of Section 3.3 (`reproduce.txt`) |
| `verify/cover_scan.py` | the scan of antipodal covers of K_n: exact feasibility (integrality, counting, Krein, absolute bound) and the test on every rational idempotent sum; its output for n ≤ 1300 is `data/covers_a.tsv` (n ≤ 900) and `data/covers_b.tsv` |
| `verify/cover_table.py` | Table 2 (`--tex` gives `note/covers_rows.tex`), the earlier exclusions and the counts of Section 4.1 (`cover_table.txt`) |
| `verify/classical.py` | BCN Theorem 4.4.4 and the Godsil–Hensel conditions (a)–(i) of Coutinho–Godsil–Shirazi–Zhan on the 101 arrays (`classical.txt`); with `--kept`, plus the Taylor condition, on all 5,938 arrays that pass the filters: 1,212 fail (`classical_kept.txt`) |
| `verify/gh_original.py` | the conditions of the original Godsil–Hensel paper as printed, with its nine examples as controls (`gh_original.txt`) |
| `verify/thm42.py` | Dakessian's rank congruence (Theorem 4.2) on every array of the scan (`thm42.txt`) |
| `verify/families.py` | the full test on the three families beyond n ≤ 1300, q ≤ 80, c ≤ 64 and q ≤ 89 (`families_A.txt`, `families_B.txt`, `families_C.txt`) |
| `verify/family_scan.py` | incidence graphs of symmetric designs and antipodal covers of K_{n,n} (`data/designs.tsv`, `data/knn.tsv`; not used in the note) |
| `verify/fetch_tables.sh` | downloads the Internet Archive copies (29 April 2025) of Williford's tables into `tables/` and checks their SHA-256 sums; the tables are not redistributed here |
| `verify/qpoly_frame_exact.py`, `verify/galois_sums_exact.py`, `verify/list_projector_sums_exact.py` | Section 5: every rational idempotent sum of every entry of Williford's tables, and of the further BCN arrays (`qpoly_*.txt`, `galois_sums.txt`, `projector_sums.txt`) |
| `verify/verify_all.log` | the output of the last full run of `verify_all.sh` |

## Credit

Both authors computed every result with separate programs. On Dylan Plummer's side, Claude Opus 5.5 (Anthropic)
produced the scans, the programs in `verify/` and the drafts of the text. On Anton Kovaľ's side, Claude Opus 5.5 and
Claude Fable 5.2 (Anthropic) wrote independent programs for the scan, the classical conditions and the rank
congruence, and made the array-by-array comparison with Table 2. A JetBrains Junie session on GPT-6.2 Astra (OpenAI)
recounted the cover list blind and found the same 101 arrays. An independent review by GPT 6.3 Astra (OpenAI)
pointed out the overlap with Kovaľ's Theorem 1.1 and found the 300-vertex side result and the 784-vertex entry. A second review by Gemini Neon (Google) found the odd case of Theorem 4.3; the even case was found on Dylan Plummer's side.
Details are in the statement on the use of AI at the end of the note.

## License

[CC BY 4.0](LICENSE).
