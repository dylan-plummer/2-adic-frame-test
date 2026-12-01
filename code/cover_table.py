"""LaTeX rows for the antipodal covers of K_n excluded by the frame test (from covers_*.tsv), with BCN Thm 4.4.4.
BCN 4.4.4: an eigenvalue theta_i (i != 0) of multiplicity f < k forces i in {1, d} and (theta_i + 1) | b_1.
For a cover {n-1,(r-1)c2,1;1,c2,n-1}: eigenvalues n-1 > theta > -1 > tau, m(-1) = n-1 = k,
m(theta) = n(r-1)(-tau)/(theta-tau), m(tau) = n(r-1)theta/(theta-tau); theta is theta_1, tau is theta_3 = theta_d."""
import ast, sys, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
from thm42 import thm42
from math import isqrt, gcd


def primes(x):
    out, d = set(), 2
    while d * d <= x:
        while x % d == 0: out.add(d); x //= d
        d += 1
    if x > 1: out.add(x)
    return out


def known(n, r, c2, th, tau, mth, mtau):
    """Earlier exclusions: BCN 4.4.4; Godsil-Hensel (f), (i) as in Coutinho-Godsil-Shirazi-Zhan Thm 3.1;
    Dakessian (Zenodo 10.5281/zenodo.24445836) Thm 5.2 and Table 2."""
    k, b1 = n - 1, (r - 1) * c2; out = []
    if (mth < k and b1 % (th + 1)) or (mtau < k and b1 % (tau + 1)): out.append('4.4.4')
    if c2 == 1 and ((n - 1) % (n - r) or (r * n * (n - 1)) % ((n - r) * (n - r + 1)) or (n - r) ** 2 > n - 1): out.append('GH(f)')
    if r > 2 and any(n > mb - r + 3 and c2 % (b + 1) for b, mb in ((th, mth), (tau, mtau))): out.append('GH(i)')
    s = isqrt(n)
    if (s * s == n and s >= 5 and all(p % 4 == 1 for p in primes(s)) and (s * s - 4) % r == 0 and c2 == (s * s - 4) // r
            and gcd(r, s - 2) % 4 == 3 and all(p % 4 == 1 for p in primes(r // gcd(r, s - 2)))) or (n, r, c2) == (73, 35, 2):
        out.append('Dak')
    elif thm42(n, r, c2):
        out.append('RC')   # Dakessian Thm 4.2 rejects it, but the array is not listed in his preprint
    return out
rows = []
for f in sorted(glob.glob(os.path.join(DATA, 'covers_*.tsv'))):
    for line in open(f):
        p = line.rstrip('\n').split('\t')
        if len(p) < 7 or p[5] != 'EXCLUDED': continue
        v, arr, n, r, c2 = int(p[0]), p[1], int(p[2]), int(p[3]), int(p[4])
        fails = ast.literal_eval(p[6])
        delta = n - 2 - r * c2; s = isqrt(delta * delta + 4 * (n - 1))
        th, tau = (delta + s) // 2, (delta - s) // 2
        mth = n * (r - 1) * (-tau) // (th - tau); mtau = n * (r - 1) * th // (th - tau)
        k, b1 = n - 1, (r - 1) * c2
        bad = known(n, r, c2, th, tau, mth, mtau)
        best = sorted(fails, key=lambda x: ('E' in x[0], x[0].count('+'), x[0].startswith(str(k))))[0]
        rows.append((v, arr, n, r, c2, th, tau, mth, mtau, bad, best, len(fails)))
rows.sort()
if '--tex' in sys.argv:
    for v, arr, n, r, c2, th, tau, mth, mtau, bad, best, nf in rows:
        lab = '+'.join('E_{%s}' % x for x in best[0].split('+'))
        print(f'{v} & $\\{{{arr[1:-1]}\\}}$ & {r} & ${th}^{{{mth}}},({tau})^{{{mtau}}}$ & ${lab}$ & ${best[2]}$ & ${best[3]}$ & {", ".join(bad)} \\\\')
else:
    for x in rows: print(*x[:10], x[10][:4], x[11], sep='\t')
    from collections import Counter
    cl = lambda x: any(m not in ('Dak', 'RC') for m in x[9]); rc = lambda x: any(m in ('Dak', 'RC') for m in x[9])
    print(len(rows), 'excluded;', sum(1 for x in rows if not cl(x)), 'not failing a classical condition;',
          sum(1 for x in rows if rc(x)), 'rank congruence (Dak listed + RC);', sum(1 for x in rows if cl(x) or rc(x)), 'either;',
          sum(1 for x in rows if not x[9]), 'neither;', sum(1 for x in rows if not cl(x) and 'Dak' not in x[9]), 'not listed earlier;',
          Counter(m for x in rows for m in x[9]))
