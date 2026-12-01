"""Frame test on two further families (same feasibility filters and test as cover_scan.analyse).
  designs VMAX : incidence graphs of symmetric 2-(v,k,lambda) designs, {k,k-1,k-lambda; 1,lambda,k}, 2 < k < v-1,
                 v <= VMAX; column BRC = Bruck-Ryser-Chowla verdict.
  knn NMAX     : antipodal r-covers of K_{n,n}, {n,n-1,n-mu,1; 1,mu,n-1,n}, r = n/mu >= 2, n <= NMAX."""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cover_scan import analyse
from hilbert_symbol import hilbert, sqfree_int
from math import isqrt

def brc(v, k, lam):
    n = k - lam
    if v % 2 == 0: return isqrt(n) ** 2 == n
    a, b = sqfree_int(n), sqfree_int(lam) * (-1 if (v - 1) // 2 % 2 else 1)
    # x^2 = n y^2 + (-1)^((v-1)/2) lam z^2 solvable  <=>  (n, (-1)^((v-1)/2) lam)_p = 1 for all p
    ps = {2}
    for x in (abs(a), abs(b)):
        q = 2
        while x > 1:
            while x % q == 0: ps.add(q); x //= q
            q += 1
    return all(hilbert(a, b, p) == 1 for p in ps) and hilbert(a, b, 0) == 1

mode, M = sys.argv[1], int(sys.argv[2])
if mode == 'designs':
    print('v_graph\tarray\tv\tk\tlam\tBRC\tstatus\tfails', flush=True)
    for v in range(7, M + 1):
        for k in range(3, v - 1):
            if (k * (k - 1)) % (v - 1): continue
            lam = k * (k - 1) // (v - 1)
            if lam < 1 or 2 * k > v: continue     # complements: keep k <= v/2
            b, c = (k, k - 1, k - lam), (1, lam, k)
            n, st, f = analyse(b, c)
            print(f'{n}\t{{{k},{k-1},{k-lam};1,{lam},{k}}}\t{v}\t{k}\t{lam}\t{brc(v,k,lam)}\t{st}\t{f if f else ""}', flush=True)
else:
    print('v_graph\tarray\tn\tmu\tr\tstatus\tfails', flush=True)
    for n in range(2, M + 1):
        for mu in range(1, n):
            if n % mu or n // mu < 2: continue
            b, c = (n, n - 1, n - mu, 1), (1, mu, n - 1, n)
            vv, st, f = analyse(b, c)
            print(f'{vv}\t{{{n},{n-1},{n-mu},1;1,{mu},{n-1},{n}}}\t{n}\t{mu}\t{n//mu}\t{st}\t{f if f else ""}', flush=True)
