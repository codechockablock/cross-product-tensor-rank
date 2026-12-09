"""Exact verifier for a REAL RANK decomposition (not a border decomposition) of the SPLIT 7-dimensional cross product.

Pure Python (integers and Fractions); imports nothing from the project; rebuilds the tensors from their definitions.

The tensors.  The split octonions O' are built by Cayley-Dickson doubling R -> C -> H -> O' with
    (a, b)(c, d) = (ac + gamma conj(d) b, da + b conj(c)),   gamma = -1, -1 for C and H, and gamma = +1 for the last doubling.
The norm N(x) = x0^2 + x1^2 + x2^2 + x3^2 - x4^2 - x5^2 - x6^2 - x7^2 is checked to be multiplicative on test pairs.  For the
imaginary units e_1..e_7,
    S[i][j][k] = <e_i e_j, e_k> = n_k * (coefficient of e_k in e_i e_j),   n = (1, 1, 1, -1, -1, -1, -1),
the split 3-form (alternating, 42 entries +-1).  The same doubling with gamma = -1 throughout gives the octonions and the
compact cross product tensor X[i][j][k] = coefficient of e_k in e_i e_j (x7).  The program checks
    S[i][j][k] = J_i J_j J_k X[i][j][k]  over Q(i),  J = (1, 1, 1, i, i, i, i),
entry by entry, so S and x7 are equivalent under the complex linear map diag(J): they have the same complex rank.

What is proved when the last line starts with VERIFIED:
  The certificate gives f(x) in Q[x], rationals a < b with f(a) f(b) < 0, and r triples of vectors a_i, b_i, c_i (basis
  e_1..e_7) with coordinates in R = Q[x]/(f), each written as d rationals (coefficients of 1, x, ..., x^(d-1)).  The program
  expands sum_i a_i (x) b_i (x) c_i in R exactly and checks that it equals S in all 343 entries.  By the intermediate value
  theorem f has a real root theta in (a, b); x -> theta is a ring homomorphism R -> R, so the same identity holds with real
  vectors.  Hence the real tensor rank of the split cross product (3-form S, and structure tensor S diag(n)) is at most r,
  and the complex tensor rank of x7 is at most r.  (f need not be irreducible.  For a rational certificate f = x.)

Certificate format (JSON): {"r": r, "modulus": [f_0, ..., f_d], "real_root_interval": ["a", "b"],
"terms": [[A, B, C], ...]}, A = [coeffs for u in 0..6], coeffs = list of d strings "p/q".

usage: python3 -I border14/b14_s17_verify.py <certificate .json>
"""
import json
import sys
from fractions import Fraction


def cayley_dickson(n, gammas):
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


def tensors():
    split = cayley_dickson(8, (-1, -1, 1))
    comp = cayley_dickson(8, (-1, -1, -1))
    nrm = [1, 1, 1, 1, -1, -1, -1, -1]

    def omul(x, y):
        return [sum(x[i] * y[j] * split[i][j][k] for i in range(8) for j in range(8)) for k in range(8)]

    def N(x):
        return sum(s * t * t for s, t in zip(nrm, x))
    assert all(split[0][j] == [int(t == j) for t in range(8)] == split[j][0] for j in range(8)), 'e_0 is not the identity'
    assert all(split[i][i] == [-nrm[i]] + [0] * 7 for i in range(1, 8)), 'e_i^2 != -N(e_i)'
    pairs = [([1, 2, -1, 3, 0, 2, -2, 1], [2, -1, 1, 1, 3, -2, 0, 1]), ([0, 1, 4, -1, 2, 2, -3, 1], [1, 1, -2, 0, 3, 1, 1, -1]),
             ([3, -2, 0, 1, 1, -1, 2, 5], [-1, 4, 2, 0, -3, 1, 1, 2]), ([1, 1, 1, 1, 1, 1, 1, 1], [1, -1, 2, -2, 3, -3, 4, -4])]
    assert all(N(omul(x, y)) == N(x) * N(y) for x, y in pairs), 'the split norm is not multiplicative'
    n = nrm[1:]
    S = [[[n[k] * split[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)]
    X = [[[comp[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)]
    R7 = range(7)
    assert all(S[i][j][k] == -S[j][i][k] == -S[i][k][j] for i in R7 for j in R7 for k in R7), 'S is not alternating'
    assert sum(1 for i in R7 for j in R7 for k in R7 if S[i][j][k]) == 42
    assert all(X[i][j][k] == -X[j][i][k] == -X[i][k][j] for i in R7 for j in R7 for k in R7), 'X is not alternating'
    # S = (J (x) J (x) J) X with J = (1,1,1,i,i,i,i): i^m with m = number of indices in 3..6; X vanishes unless m is even
    for i in R7:
        for j in R7:
            for k in R7:
                m = sum(1 for t in (i, j, k) if t >= 3)
                if X[i][j][k] == 0:
                    assert S[i][j][k] == 0
                    continue
                assert m % 2 == 0, 'odd count of i-scaled indices on the support'
                assert S[i][j][k] == X[i][j][k] * (-1) ** (m // 2), 'S != (J x J x J) X'
    return S, X, n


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
    r = cert['r']
    S, X, n = tensors()
    print('split cross product rebuilt from the split Cayley-Dickson octonions (norm of signature (4, 4) multiplicative on test '
          'pairs); S = <e_i e_j, e_k> alternating with 42 entries +-1; S = (J x J x J) x7 with J = (1, 1, 1, i, i, i, i) checked')
    R = Ring(cert['modulus'])
    a, b = (Fraction(s) for s in cert['real_root_interval'])
    fa, fb = R.value(a), R.value(b)
    assert a < b and fa * fb < 0, 'no sign change of f on the given interval'
    print('coefficient ring Q[x]/(f), f = %s (degree %d); f(%s) = %s and f(%s) = %s have opposite signs: f has a real root in (%s, %s)'
          % ([str(c) for c in R.raw], R.d, a, fa, b, fb, a, b))

    def parse(c):
        assert len(c) == R.d
        return tuple(Fraction(s) for s in c)

    terms = [[[parse(c) for c in fac] for fac in term] for term in cert['terms']]
    assert len(terms) == r and all(len(term) == 3 and all(len(fac) == 7 for fac in term) for term in terms)
    total = {}
    for A, B, C in terms:
        for u in range(7):
            if A[u] == R.zero:
                continue
            for v in range(7):
                if B[v] == R.zero:
                    continue
                ab = R.mul(A[u], B[v])
                for w in range(7):
                    if C[w] == R.zero:
                        continue
                    key = (u, v, w)
                    total[key] = R.add(total.get(key, R.zero), R.mul(ab, C[w]))
    wrong = sum(1 for u in range(7) for v in range(7) for w in range(7) if total.get((u, v, w), R.zero) != R.const(S[u][v][w]))
    zero_terms = sum(1 for A, B, C in terms if all(t == R.zero for t in A) or all(t == R.zero for t in B) or all(t == R.zero for t in C))
    if wrong == 0:
        print('VERIFIED: sum_i a_i (x) b_i (x) c_i = S exactly in Q[x]/(f), with %d terms (%d of them zero) and a real root of f; hence '
              'the real tensor rank of the split 7-dimensional cross product is at most %d, and the complex tensor rank of x7 is at '
              'most %d.' % (r, zero_terms, r, r))
    else:
        print('FAILED: %d of the 343 entries of sum_i a_i (x) b_i (x) c_i differ from S' % wrong)


if __name__ == '__main__':
    main()
