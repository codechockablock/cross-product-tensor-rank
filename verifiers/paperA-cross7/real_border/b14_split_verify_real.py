"""Exact verifier for a REAL border rank decomposition of the SPLIT 7-dimensional cross product, in the split-octonion basis.

Pure Python (integers and Fractions); imports nothing from the project; rebuilds the tensor from its definition.

The tensor.  The split octonions O' are built by Cayley-Dickson doubling R -> C -> H -> O' with
    (a, b)(c, d) = (ac - conj(d) b, da + b conj(c))   for the first two doublings (C and the quaternions H),
    (a, b)(c, d) = (ac + conj(d) b, da + b conj(c))   for the last one (so l = (0, 1) has l^2 = +1).
The norm N(x) = x0^2 + x1^2 + x2^2 + x3^2 - x4^2 - x5^2 - x6^2 - x7^2 is checked to be multiplicative on test pairs (a
composition algebra with a split norm of signature (4, 4): the split octonions).  For the imaginary units e_1..e_7,
    P[i][j][k] = coefficient of e_k in e_i e_j      (structure tensor of the split cross product u x v = Im(uv)),
    S[i][j][k] = n_k P[i][j][k] = <e_i e_j, e_k>     (the split 3-form; n = (1, 1, 1, -1, -1, -1, -1), e_k^2 = -n_k).
S is checked to be alternating with 42 entries +-1.  P = S with the third slot multiplied by diag(n), a real invertible map,
so P and S have the same real border rank.

What is proved when the last line starts with VERIFIED:
  The certificate gives a polynomial f(x) in Q[x], rationals a < b with f(a) f(b) < 0, and r triples of vectors
  a_i(t), b_i(t), c_i(t) whose coordinates (in the basis e_1..e_7) are polynomials in t with coefficients in
  R = Q[x]/(f), each written as d rationals (coefficients of 1, x, ..., x^(d-1)).  This program expands
  S(t) = sum_i a_i(t) (x) b_i(t) (x) c_i(t) in R[t] exactly and checks that the coefficients of t^0, ..., t^(m-1) vanish and
  that the coefficient of t^m equals S, entry by entry.  By the intermediate value theorem f has a REAL root theta in (a, b);
  x -> theta is a ring homomorphism R -> R (the reals), so the same identity holds with real coefficients:
  sum_i a_i(t) (x) b_i(t) (x) c_i(t) = t^m S + O(t^(m+1)) with real vectors.  For real t != 0, t^(-m) times the sum is a sum of
  r real rank-one tensors (scale one factor of each term by t^(-m)), and it tends to S as t -> 0.  Hence the real border
  rank of S (and of P) is at most r.  (f need not be irreducible.)

Certificate format (JSON): {"r": r, "m": m, "modulus": [f_0, ..., f_d], "real_root_interval": ["a", "b"],
"terms": [[A, B, C], ...]}, with A = [[coeff_0, coeff_1, ...] for u in 0..6] giving a_i(t)[u] = sum_e coeff_e t^e and each
coeff a list of d strings "p/q".

usage: python3 -I border14/b14_split_verify_real.py <certificate .json>
"""
import json
import sys
from fractions import Fraction


def cayley_dickson(n, gammas):
    """structure constants e_i e_j = sum_k table[i][j][k] e_k of the Cayley-Dickson algebra with
    (a, b)(c, d) = (ac + gamma conj(d) b, da + b conj(c)), one gamma per doubling (the last one for the top level)"""
    if n == 1:
        return [[[1]]]
    h = n // 2
    low = cayley_dickson(h, gammas[:-1])
    gam = gammas[-1]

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
            table[i][j] = [s + gam * t for s, t in zip(mul(a, c), mul(conj(d), b))] + [s + t for s, t in zip(mul(d, a), mul(b, conj(c)))]
    return table


def split_cross_product_tensors():
    octo = cayley_dickson(8, (-1, -1, 1))
    nrm = [1, 1, 1, 1, -1, -1, -1, -1]

    def omul(x, y):
        return [sum(x[i] * y[j] * octo[i][j][k] for i in range(8) for j in range(8)) for k in range(8)]

    def N(x):
        return sum(s * t * t for s, t in zip(nrm, x))
    assert all(octo[0][j] == [int(t == j) for t in range(8)] == octo[j][0] for j in range(8)), 'e_0 is not the identity'
    assert all(octo[i][i] == [-nrm[i]] + [0] * 7 for i in range(1, 8)), 'e_i^2 != -N(e_i)'
    pairs = [([1, 2, -1, 3, 0, 2, -2, 1], [2, -1, 1, 1, 3, -2, 0, 1]), ([0, 1, 4, -1, 2, 2, -3, 1], [1, 1, -2, 0, 3, 1, 1, -1]),
             ([3, -2, 0, 1, 1, -1, 2, 5], [-1, 4, 2, 0, -3, 1, 1, 2]), ([1, 1, 1, 1, 1, 1, 1, 1], [1, -1, 2, -2, 3, -3, 4, -4])]
    assert all(N(omul(x, y)) == N(x) * N(y) for x, y in pairs), 'the split norm is not multiplicative'
    P =[[[octo[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)]
    n = nrm[1:]
    S = [[[n[k] * P[i][j][k] for k in range(7)] for j in range(7)] for i in range(7)]
    assert all(S[i][j][k] == -S[j][i][k] == -S[i][k][j] for i in range(7) for j in range(7) for k in range(7)), 'S is not alternating'
    assert sum(1 for i in range(7) for j in range(7) for k in range(7) if S[i][j][k]) == 42
    assert all(S[i][j][k] in (0, 1, -1) for i in range(7) for j in range(7) for k in range(7))
    return S, P, n


class Ring:
    """Q[x]/(f): elements are tuples of d Fractions; products reduced with the monic version of f"""

    def __init__(self, modulus):
        f = [Fraction(c) for c in modulus]
        while f and f[-1] == 0:
            f.pop()
        assert len(f) >= 2, 'the modulus must have degree >= 1'
        self.raw = list(f)
        lead = f[-1]
        self.f = [c / lead for c in f]
        self.d = len(f) - 1
        self.zero = tuple([Fraction(0)] * self.d)
        self.red = []
        cur = [-c for c in self.f[:-1]]
        for _ in range(self.d - 1):
            self.red.append(cur)
            nxt = [Fraction(0)] + cur[:-1]
            top = cur[-1]
            cur = [a - top * c for a, c in zip(nxt, self.f[:-1])]

    def value(self, x):
        return sum(c * x ** k for k, c in enumerate(self.raw))

    def const(self, q):
        return tuple([Fraction(q)] + [Fraction(0)] * (self.d - 1))

    def add(self, p, q):
        return tuple(a + b for a, b in zip(p, q))

    def mul(self, p, q):
        d = self.d
        prod = [Fraction(0)] * (2 * d - 1)
        for i, a in enumerate(p):
            if a:
                for j, b in enumerate(q):
                    if b:
                        prod[i + j] += a * b
        out = prod[:d]
        for k in range(d, 2 * d - 1):
            c = prod[k]
            if c:
                for t, rv in enumerate(self.red[k - d]):
                    out[t] += c * rv
        return tuple(out)


def main():
    cert = json.load(open(sys.argv[1]))
    r, m = cert['r'], cert['m']
    S, P, n = split_cross_product_tensors()
    print('split cross product rebuilt from the split Cayley-Dickson octonions: norm of signature (4, 4) multiplicative on test '
          'pairs; S = <e_i e_j, e_k> alternating with 42 entries +-1; n = %s' % n)
    R = Ring(cert['modulus'])
    a, b = (Fraction(s) for s in cert['real_root_interval'])
    fa, fb = R.value(a), R.value(b)
    assert a < b and fa * fb < 0, 'no sign change of f on the given interval'
    print('coefficient ring Q[x]/(f), f = %s (degree %d); f(%s) = %s and f(%s) = %s have opposite signs, so f has a real root in (%s, %s)'
          % ([str(c) for c in R.raw], R.d, a, fa, b, fb, a, b))

    def parse(c):
        assert len(c) == R.d
        return tuple(Fraction(s) for s in c)

    terms = [[[[parse(c) for c in poly][:m + 1] for poly in fac] for fac in term] for term in cert['terms']]
    assert len(terms) == r and all(len(term) == 3 and all(len(fac) == 7 for fac in term) for term in terms)

    def pmul(p, q):
        out = [R.zero] * min(len(p) + len(q) - 1, m + 1)
        for i, x in enumerate(p):
            if x == R.zero:
                continue
            for j, y in enumerate(q):
                if i + j > m:
                    break
                if y != R.zero:
                    out[i + j] = R.add(out[i + j], R.mul(x, y))
        return out

    total = {}
    for A, B, C in terms:
        for u in range(7):
            if all(c == R.zero for c in A[u]):
                continue
            for v in range(7):
                if all(c == R.zero for c in B[v]):
                    continue
                ab = pmul(A[u], B[v])
                for w in range(7):
                    if all(c == R.zero for c in C[w]):
                        continue
                    prod = pmul(ab, C[w])
                    acc = total.setdefault((u, v, w), [R.zero] * (m + 1))
                    for e, c in enumerate(prod):
                        acc[e] = R.add(acc[e], c)
    low = top = 0
    for u in range(7):
        for v in range(7):
            for w in range(7):
                acc = total.get((u, v, w), [R.zero] * (m + 1))
                acc = acc + [R.zero] * (m + 1 - len(acc))
                low += sum(1 for e in range(m) if acc[e] != R.zero)
                top += acc[m] != R.const(S[u][v][w])
    if low == 0 and top == 0:
        print('VERIFIED: sum_i a_i(t) (x) b_i(t) (x) c_i(t) = t^%d S + O(t^%d) exactly in Q[x]/(f), with %d terms and a real root of f; '
              'hence the real border rank of the split 7-dimensional cross product (3-form S, and structure tensor P = S diag(n) '
              'on the third slot) is at most %d.' % (m, m + 1, r, r))
    else:
        print('FAILED: %d coefficients of t^0..t^%d are nonzero; %d entries of the t^%d coefficient differ from S' % (low, m - 1, top, m))


if __name__ == '__main__':
    main()
