"""Run the full test (cover_scan.analyse) on three parametric cover families beyond n <= 1300.
  A: delta = 2, r = 3, n = q^2 (3 does not divide q):  {q^2-1, 2(q^2-4)/3, 1; 1, (q^2-4)/3, q^2-1}
  B: delta = -3, r = 4c+2, n = 4c^2+2c-1:               {n-1, (4c+1)c, 1; 1, c, n-1}
  C: r = 6, n = 6q^2-q, c2 = q^2 (delta = -q-2):         {n-1, 5q^2, 1; 1, q^2, n-1}"""
import sys
from cover_scan import analyse
fam, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for t in range(lo, hi + 1):
    if fam == 'A':
        if t % 3 == 0: continue
        n, r, c2 = t * t, 3, (t * t - 4) // 3
    elif fam == 'B':
        n, r, c2 = 4 * t * t + 2 * t - 1, 4 * t + 2, t
    else:
        n, r, c2 = 6 * t * t - t, 6, t * t
    b, c = (n - 1, (r - 1) * c2, 1), (1, c2, n - 1)
    v, st, f = analyse(b, c)
    print(fam, t, n, r, c2, st, [(x[0], x[2], x[3], x[5]) for x in (f or [])], flush=True)
