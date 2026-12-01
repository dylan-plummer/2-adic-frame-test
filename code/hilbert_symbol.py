"""Square classes and Hilbert symbols over Q (used by family_scan.py for the Bruck-Ryser-Chowla column)."""
from fractions import Fraction as Fr


def sqfree_int(q):
    """square-free integer in the square class of positive rational q"""
    q = Fr(q); n = q.numerator * q.denominator
    out, d = 1, 2
    while d * d <= n:
        while n % (d * d) == 0: n //= d * d
        if n % d == 0: out *= d; n //= d
        d += 1
    return out * n

def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def hilbert(a, b, p):
    """Hilbert symbol (a,b)_p for nonzero integers a,b (square-free fine), p prime or 0 (= infinity)"""
    if p == 0: return -1 if (a < 0 and b < 0) else 1
    al, be = vp(a, p), vp(b, p)
    u, v = a // p ** al, b // p ** be
    if p != 2:
        leg = lambda x: 1 if pow(x % p, (p - 1) // 2, p) == 1 else -1
        e = (-1) ** (al * be * ((p - 1) // 2))
        return e * (leg(u) ** be) * (leg(v) ** al)
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)
