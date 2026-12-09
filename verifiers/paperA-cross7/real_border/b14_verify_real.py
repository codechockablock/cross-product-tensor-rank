"""Exact verifier for a REAL border rank decomposition of the 7-dimensional cross product, in the octonion basis.

Pure Python (integers and Fractions); imports nothing from the project; rebuilds the tensor from its definition.

What is proved when the last line starts with VERIFIED:
  The certificate gives r triples of vectors a_i(t), b_i(t), c_i(t) whose coordinates are polynomials in t with RATIONAL
  coefficients, in the basis e_1, ..., e_7 of imaginary octonion units.  This program expands
  S(t) = sum_i a_i(t) (x) b_i(t) (x) c_i(t) exactly and checks that the coefficients of t^0, ..., t^(m-1) vanish and that the
  coefficient of t^m equals T, entry by entry, where T[i][j][k] is the coefficient of e_k in the octonion product e_i e_j
  (i, j, k = 1..7), computed here from the Cayley-Dickson construction.  Then t^(-m) S(t) is a sum of r real rank-one
  tensors for every real t != 0 and tends to T, so the real (and complex) border rank of the cross product is at most r.

Certificate format (JSON): {"r": r, "m": m, "terms": [[A, B, C], ...]}, where A = [[coeff_0, coeff_1, ...] for u in 0..6]
gives a_i(t)[u] = sum_e coeff_e t^e, and each coeff is a string "p/q".

usage: python3 -I border14/b14_verify_real.py <certificate .json>
"""
import json
import sys
from fractions import Fraction


def cayley_dickson(n):
    """structure constants of the 2^k-dimensional Cayley-Dickson algebra: e_i e_j = sum_k table[i][j][k] e_k,
    with (a, b)(c, d) = (ac - conj(d) b, da + b conj(c))"""
    if n == 1:
        return [[[1]]]
    h = n // 2
    low = cayley_dickson(h)

    def mul(x, y):
        return [sum(x[i] * y[j] * low[i][j][k] for i in range(h) for j in range(h)) for k in range(h)]

    def conj(x):
        return [x[0]] + [-t for t in x[1:]]

    table = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            ei = [int(t == i) for t in range(n)]
            ej = [int(t == j) for t in range(n)]
            a, b, c, d = ei[:h], ei[h:], ej[:h], ej[h:]
            table[i][j] = [s - t for s, t in zip(mul(a, c), mul(conj(d), b))] + [s + t for s, t in zip(mul(d, a), mul(b, conj(c)))]
    return table


def cross_product_tensor():
    octo = cayley_dickson(8)
    # sanity: the octonion norm is multiplicative on two integer pairs, and the units behave as expected
    def omul(x, y):
        return [sum(x[i] * y[j] * octo[i][j][k] for i in range(8) for j in range(8)) for k in range(8)]
    for x, y in (([1, 2, -1, 3, 0, 2, -2, 1], [2, -1, 1, 1, 3, -2, 0, 1]), ([0, 1, 4, -1, 2, 2, -3, 1], [1, 1, -2, 0, 3, 1, 1, -1])):
        assert sum(t * t for t in omul(x, y)) == sum(t * t for t in x) * sum(t * t for t in y)
    assert all(octo[i][i] == [-1] + [0] * 7 for i in range(1, 8))
    T = [[[octo[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)]
    assert all(T[i][j][k] == -T[j][i][k] == -T[i][k][j] for i in range(7) for j in range(7) for k in range(7))
    assert sum(1 for i in range(7) for j in range(7) for k in range(7) if T[i][j][k]) == 42
    return T


def main():
    cert = json.load(open(sys.argv[1]))
    r, m = cert['r'], cert['m']
    T = cross_product_tensor()
    print('cross product rebuilt from the Cayley-Dickson octonions: 42 nonzero entries, alternating')
    terms = [[[[Fraction(c) for c in poly][:m + 1] for poly in fac] for fac in term] for term in cert['terms']]
    assert len(terms) == r and all(len(fac) == 7 for term in terms for fac in term)

    def pmul(p, q):
        out = [Fraction(0)] * min(len(p) + len(q) - 1, m + 1)
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q):
                    if i + j > m:
                        break
                    if y:
                        out[i + j] += x * y
        return out

    total = {}
    for A, B, C in terms:
        for u in range(7):
            if not any(A[u]):
                continue
            for v in range(7):
                if not any(B[v]):
                    continue
                ab = pmul(A[u], B[v])
                for w in range(7):
                    if not any(C[w]):
                        continue
                    prod = pmul(ab, C[w])
                    acc = total.setdefault((u, v, w), [Fraction(0)] * (m + 1))
                    for e, c in enumerate(prod):
                        acc[e] += c
    low = top = 0
    for u in range(7):
        for v in range(7):
            for w in range(7):
                acc = total.get((u, v, w), [Fraction(0)] * (m + 1))
                acc = acc + [Fraction(0)] * (m + 1 - len(acc))
                low += sum(1 for e in range(m) if acc[e] != 0)
                top += acc[m] != T[u][v][w]
    if low == 0 and top == 0:
        print('VERIFIED: sum_i a_i(t) (x) b_i(t) (x) c_i(t) = t^%d T + O(t^%d) exactly over Q, with %d terms; '
              'hence the real border rank of the 7-dimensional cross product is at most %d.' % (m, m + 1, r, r))
    else:
        print('FAILED: %d coefficients of t^0..t^%d are nonzero; %d entries of the t^%d coefficient differ from T' % (low, m - 1, top, m))


if __name__ == '__main__':
    main()
