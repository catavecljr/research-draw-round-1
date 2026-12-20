"""Independent feasibility test; run without -O."""
from math import gcd
from fractions import Fraction
assert __debug__

def feasible(n, r, w, s, d, strict=False):
    valid = [(Fraction(0), Fraction(1))]
    for v in [i for i in range(1, n + 1) if i != r] + [w]:
        next_valid = []
        for a, b in make_intervals(v, s, d):
            for x, y in valid:
                l, u = (max(a, x), min(b, y))
                if l < u or (not strict and l == u):
                    next_valid.append((l, u))
        valid = next_valid
        if not valid:
            return False
    return True

def make_intervals(v, s, d):
    res = []
    for j in range(v):
        a = Fraction(j, v) + Fraction(s, v * d)
        b = Fraction(j + 1, v) - Fraction(s, v * d)
        if a <= b:
            res.append((a, b))
    return res
table = [(3, 1, 5, 2, 7), (4, 2, 5, 2, 9), (4, 2, 7, 1, 5), (4, 2, 14, 4, 17), (5, 2, 7, 2, 11), (5, 2, 9, 1, 6), (5, 2, 11, 3, 16), (5, 2, 18, 2, 11), (5, 2, 27, 6, 31), (6, 2, 9, 2, 13), (7, 2, 11, 2, 15), (9, 4, 30, 4, 37), (13, 6, 69, 3, 40)]

def is_prime(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    i = 3
    while i * i <= x:
        if x % i == 0:
            return False
        i += 2
    return True

def next_coprime_above(start, r):
    x = start + 1
    while True:
        if gcd(x, r) == 1:
            return x
        x += 1

def first_integer_above_frac(num, den):
    return num // den + 1
cases = {(n, r, w): (a, b) for n, r, w, a, b in table}
seen = set()
count = 0
for n in range(3, 37):
    for r in range(1, n // 2 + 1):
        p = next_coprime_above(n - r, r)
        for w in range(n + 1, 4 * r * p + 1):
            if w <= (n - 2) * r or w * (2 * (n - r) - p) >= 4 * r * p:
                continue
            count += 1
            key = (n, r, w)
            if key in cases:
                a, b = cases[key]
                assert feasible(*key, a, b) and (not feasible(*key, a, b, True))
                assert b - n * a == 1 and gcd(a, b) == 1
                seen.add(key)
            else:
                assert feasible(*key, 1, n)
assert seen == set(cases) and count == 133
print(count, 'checked;', len(seen), 'exact exceptions')
from collections import defaultdict
from math import prod
dims = defaultdict(set)
limit = 10000
for n in range(3, limit + 1):
    for h in range(1, (n + 1) // 2):
        p = next_coprime_above(h, n - h)
        if p <= 2 * h:
            continue
        for q in range(max(2, first_integer_above_frac(p, h + 1)), (p - 1) // h + 1):
            k = (p - h * q) // gcd(p, q)
            if k >= 2:
                dims[k].add(n)
for k in range(2, max(dims) + 2):
    m = prod((i for i in range(2, 2 * k + 1) if is_prime(i)))
    baseline = set(range(m + 1, limit + 1, m))
    assert baseline <= dims[k]
    assert not dims[k] or min(dims[k]) == m + 1
    print(k, len(dims[k]), len(baseline), len(dims[k] - baseline))
