"""All feasibility conditions of the ORIGINAL Godsil-Hensel paper (JCTB 56 (1992) 205-238), as printed there,
applied to the antipodal covers in covers_*.tsv (status EXCLUDED = our 101; pass = the rest with integral eigenvalues).
 (F1) 1 <= (r-1)c2 <= n-2;  (F2) n even => c2 even;  (F3) multiplicities integral   [scope of the scan]
 L3.3  n <= c2(2r-1) (equality only for the icosahedron (6,2,2))   = CGSZ (a)
 T3.4  c2 = 1: n odd, (n-r)|(n-1), (n-r)(n-r+1) | rn(n-1), (n-r)^2 <= n-1   = CGSZ (f)
 Krein r > 2 => theta^3 >= n-1                                       = CGSZ (g)
 L3.5  integer eigenvalue beta not in {-1, n-1} with multiplicity m: n > m-r+3 => (beta+1) | c2
       (no hypothesis r > 2 in the original; CGSZ (i) adds it)
 T5.4  delta = 0 (Bose-Connor): (i) n = 2 mod 4, r even => every odd p | (n-1)* is 1 mod 4;
       (ii) n odd => (-1)^((r-1)/2) r is a square mod every odd p | (n-1)*   ((n-1)* = square-free part)
The absolute bound was applied in full (Krein parameters) by the scan itself."""
import glob, sys
from math import isqrt
from collections import Counter

def factor(x):
    out, d = {}, 2
    while d * d <= x:
        while x % d == 0: out[d] = out.get(d, 0) + 1; x //= d
        d += 1
    if x > 1: out[x] = out.get(x, 0) + 1
    return out

def sqfree(x): return [p for p, e in factor(x).items() if e % 2]

def is_sq_mod(a, p): a %= p; return a == 0 or pow(a, (p - 1) // 2, p) == 1

def conds(n, r, c2):
    out = []
    d = n - 2 - r * c2; D = d * d + 4 * (n - 1); s = isqrt(D)
    rat = s * s == D
    if not (1 <= (r - 1) * c2 <= n - 2): out.append('F1')
    if n % 2 == 0 and c2 % 2: out.append('F2')
    if n > c2 * (2 * r - 1) or (n == c2 * (2 * r - 1) and (n, r, c2) != (6, 2, 2)): out.append('L3.3')
    if c2 == 1 and (n % 2 == 0 or (n - 1) % (n - r) or (r * n * (n - 1)) % ((n - r) * (n - r + 1)) or (n - r) ** 2 > n - 1):
        out.append('T3.4')
    if rat:
        th, tau = (d + s) // 2, (d - s) // 2
        mth, mtau = n * (r - 1) * (-tau) // (th - tau), n * (r - 1) * th // (th - tau)
        if r > 2 and th ** 3 < n - 1: out.append('Krein')
        for b, m in ((th, mth), (tau, mtau)):
            if b not in (-1, n - 1) and n > m - r + 3 and c2 % (b + 1):
                out.append('L3.5' if r > 2 else 'L3.5(r=2)')
    if d == 0:
        ps = [p for p in sqfree(n - 1) if p > 2]
        if n % 4 == 2 and r % 2 == 0 and any(p % 4 != 1 for p in ps): out.append('T5.4(i)')
        if n % 2 and r % 2 and any(not is_sq_mod((-1) ** ((r - 1) // 2) * r, p) for p in ps): out.append('T5.4(ii)')
    return out

if __name__ == '__main__':
    # controls from the paper: (15,4,2),(69,7,5) by L3.3; (9,5,1),(21,11,1) by T3.4; (21,3,9) Krein; (16,3,4),(28,5,4) L3.5;
    # (7,5,1),(11,3,3) T5.4; icosahedron (6,2,2) passes
    for t, want in [((15, 4, 2), 'L3.3'), ((69, 7, 5), 'L3.3'), ((9, 5, 1), 'T3.4'), ((21, 11, 1), 'T3.4'), ((21, 3, 9), 'Krein'),
                    ((16, 3, 4), 'L3.5'), ((28, 5, 4), 'L3.5'), ((7, 5, 1), 'T5.4(ii)'), ((11, 3, 3), 'T5.4(ii)')]:
        assert want in conds(*t), (t, conds(*t))
    assert conds(6, 2, 2) == [], conds(6, 2, 2)
    print('paper controls: all 9 examples of the paper reproduced; icosahedron passes')
    tally = {'EXCLUDED': Counter(), 'pass': Counter()}; rows = []
    for f in sorted(glob.glob(sys.argv[1] + '/covers_*.tsv')):
        for line in open(f):
            p = line.rstrip('\n').split('\t')
            if len(p) < 6 or p[5] not in tally: continue
            v, n, r, c2 = int(p[0]), int(p[2]), int(p[3]), int(p[4])
            d = n - 2 - r * c2; D = d * d + 4 * (n - 1)
            if isqrt(D) ** 2 != D: continue
            cs = conds(n, r, c2)
            tally[p[5]]['arrays'] += 1
            tally[p[5]]['any'] += bool(cs)
            for c in cs: tally[p[5]][c] += 1
            if p[5] == 'EXCLUDED': rows.append((v, p[1], d, ','.join(cs)))
    for v, a, d, cs in sorted(rows):
        if cs or d == 0: print(v, a, 'delta', d, cs or '-')
    for k in tally: print(k, dict(tally[k]))
