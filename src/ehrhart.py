"""Integer coefficient formulas for connected loopless rank-two matroids.

Coefficient lists run from the constant to the leading term. The two general
constructions respectively implement Fu (2.1) and Proposition 5.1.
"""
from functools import lru_cache
from math import comb, gcd


def choose(n, j):
    return comb(n, j) if 0 <= j <= n else 0


@lru_cache(maxsize=1600)
def _row(n):
    values = [1]
    for j in range(n):
        values.append(values[-1]*(n-j)//(j+1))
    return values


def _parts(parts):
    parts = tuple(parts)
    if len(parts) < 3 or any(type(p) is not int or p < 1 for p in parts):
        raise ValueError("at least three positive integer class sizes are required")
    return parts


def _trim(values):
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values)


@lru_cache(maxsize=512)
def correction(a, m):
    values = [0]*min(a, m//2)
    for k in range(1, a+1):
        left, right = _row(k), _row(m-k-1)
        for j in range(1, min(k,m-k)+1):
            values[j-1] += left[j]*right[j-1]
    return tuple(values)


def fjs(parts):
    parts = _parts(parts)
    m = sum(parts)
    h = [comb(m, 2*j) for j in range(m//2+1)]
    for a in parts:
        for j, value in enumerate(correction(a, m), 1):
            h[j] -= value
    return _trim(h)


def weighted(parts):
    parts = _parts(parts)
    m = sum(parts)
    h = [1] + [0] * (m//2)
    for k in range(1, m//2+1):
        left = sum(p >= k for p in parts)
        right = sum(p >= m-k for p in parts)
        w = m-k*left-(m-k)*right if 2*k < m else k*(1-left)
        assert w >= 0
        left, right = _row(k-1), _row(m-k-1)
        for j in range(1,k+1):
            h[j] += w * left[j-1] * right[j-1]
    for j in range(1, len(h)):
        h[j], remainder = divmod(h[j], j)
        assert remainder == 0
    return _trim(h)


def verified(parts):
    h = fjs(parts)
    assert h == weighted(parts)
    return h


def laguerre_at(h, num, den=1):
    """Return integer numerators of H,H',H'' and L at num/den.

    Denominators are den**d, den**(d-1), den**(d-2), den**(2*d-2).
    """
    if den <= 0 or len(h) < 3:
        raise ValueError("positive denominator and degree >= 2 required")
    value, first, second, power = h[-1], 0, 0, 1
    for coeff in reversed(h[:-1]):
        power *= den
        second = second*num + 2*first
        first = first*num + value
        value = value*num + power*coeff
    return value, first, second, first*first-value*second


def _primitive(h):
    divisor = 0
    for c in h:
        divisor = gcd(divisor, c)
    return tuple(c//divisor for c in h) if divisor else ()


def sturm_counts(h):
    """Return V(-infinity), V(0), degree of gcd(H,H') using a signed PRS."""
    if not h or h[-1] == 0 or h[0] == 0:
        raise ValueError("nonzero endpoints required")
    if len(h) == 1:
        return 0, 0, 0
    p, q = tuple(h), _primitive([j*c for j, c in enumerate(h) if j])
    signs_left, signs_zero = [], []

    def record(poly):
        signs_left.append((1 if poly[-1] > 0 else -1) * (-1)**(len(poly)-1))
        if poly[0]:
            signs_zero.append(1 if poly[0] > 0 else -1)

    record(p)
    while q:
        record(q)
        r = list(p)
        lc = q[-1]
        while r and len(r) >= len(q):
            offset = len(r)-len(q)
            lead = r[-1] if lc > 0 else -r[-1]
            r = [abs(lc)*v for v in r]
            for i, v in enumerate(q):
                r[i+offset] -= lead*v
            while r and not r[-1]:
                r.pop()
            r = list(_primitive(r))
        p, q = q, tuple(-v for v in r)
    def changes(s):
        return sum(a != b for a,b in zip(s,s[1:]))
    return changes(signs_left), changes(signs_zero), len(p)-1


def is_real_rooted(parts):
    """Exact decision for any connected partition, including repeated zeros."""
    h = verified(parts)
    left, at_zero, gcd_degree = sturm_counts(h)
    # H has no nonnegative zeros. Its number of distinct complex zeros is
    # degree(H)-degree(gcd(H,H')), with every distinct zero counted once.
    return left-at_zero == len(h)-1-gcd_degree
