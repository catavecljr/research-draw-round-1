from fractions import Fraction
from math import gcd

def smallest_coprime(m, r):
    x = m + 1
    while gcd(x, r) != 1:
        x += 1
    return x

def ml_value(speeds):
    num, den = (0, 1)
    best_t = None
    for d in sorted({u + v for u in speeds for v in speeds if u < v}):
        for a in range(1, d // 2 + 1):
            m = d
            for v in speeds:
                b = a * v % d
                m = min(m, b, d - b)
                if m * den <= num * d:
                    break
            if m * den > num * d:
                num, den = (m, d)
                best_t = Fraction(a, d)
    return (Fraction(num, den), best_t)

def main():
    triples = 0
    pairs = 0
    exceptions = []
    for n in range(3, 37):
        for r in range(1, n // 2 + 1):
            p = smallest_coprime(n - r, r)
            denom = 2 * (n - r) - p
            assert denom > 0
            upper_num = 4 * r * p
            w_min = max(n + 1, (n - 2) * r + 1)
            w_max = (upper_num - 1) // denom
            if w_max < w_min:
                continue
            pairs += 1
            for w in range(w_min, w_max + 1):
                triples += 1
                speeds = list(range(1, n + 1))
                speeds.remove(r)
                speeds.append(w)
                ml, t = ml_value(speeds)
                if ml < Fraction(1, n):
                    exceptions.append((n, r, w, ml, t))
    assert (triples, pairs, len(exceptions)) == (133, 13, 13)
    print(triples, pairs)
    for n, r, w, ml, t in exceptions:
        print(n, r, w, ml, t)
    count2 = 0
    discrepancies = []
    for n in range(2, 21):
        for r in range(1, n + 1):
            if 2 * r <= n:
                continue
            for w in range(n + 1, 4 * n + 1):
                count2 += 1
                speeds = list(range(1, n + 1))
                speeds.remove(r)
                speeds.append(w)
                ml, t = ml_value(speeds)
                if w % r != 0:
                    pred = Fraction(1, r)
                else:
                    q = w // r
                    p = smallest_coprime(n - r, r)
                    pred = max(Fraction(1, n + 1), Fraction(q, w + p))
                if ml != pred:
                    discrepancies.append((n, r, w, ml, pred))
    assert count2 == 4452 and (not discrepancies)
    print(count2)
    for n, r, w, ml, pred in discrepancies:
        print(n, r, w, ml, pred)
main()
