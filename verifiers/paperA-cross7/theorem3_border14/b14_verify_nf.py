"""Exact verifier for a border rank decomposition of the 7-dimensional cross product with coefficients in a number field.

Pure Python (integers and Fractions); imports nothing from the project; rebuilds the tensor from its definition.

What is proved when the last line starts with VERIFIED:
  The certificate gives a polynomial f(x) in Q[x] of degree d >= 1 and r triples of vectors a_i(t), b_i(t), c_i(t) whose
  coordinates are polynomials in t with coefficients in the ring R = Q[x]/(f), each written as d rationals (the coefficients of
  1, x, ..., x^(d-1)).  This program expands  S(t) = sum_i a_i(t) (x) b_i(t) (x) c_i(t)  in R[t] exactly and checks that every
  coefficient of t^0, ..., t^(m-1) is zero and that the coefficient of t^m equals T, entry by entry.  Let theta be any complex
  root of f (one exists, d >= 1).  Substituting x = theta is a ring homomorphism R -> C, so the same identity holds over C:
  sum_i a_i(t) (x) b_i(t) (x) c_i(t) = t^m T + O(t^(m+1)) with complex coefficients; hence T = lim_{t -> 0} t^(-m) S(t) is a limit
  of tensors of rank <= r, and the border rank of T over C is at most r.  (f need not be irreducible.)
  T is the 7-dimensional cross product written in a basis of torus weight vectors over Q(i): phi(e_i, e_j, e_k) = <e_i x e_j, e_k>
  is computed from the Cayley-Dickson octonions and T[u][v][w] = phi(g_u, g_v, g_w) for seven vectors g_u with Gaussian rational
  coordinates (the same construction as b14_verify_exact.py).  The g_u are linearly independent (exact determinant) and T turns
  out integral, so T has the same border rank as the cross product.

Certificate format (JSON): {"r": r, "m": m, "modulus": [f_0, ..., f_d], "terms": [[A, B, C], ...]}, where f(x) = sum_k f_k x^k,
A = [[coeff_0, coeff_1, ...] for u in 0..6] gives a_i(t)[u] = sum_e coeff_e t^e, and each coeff is a list of d strings "p/q"
(its coordinates in the basis 1, x, ..., x^(d-1) of R).

usage: python3 -I border14/b14_verify_nf.py <certificate .json>
"""
import json
import sys
from fractions import Fraction


def cayley_dickson(n):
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


def gmul(p, q):
    return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])


def gadd(p, q):
    return (p[0] + q[0], p[1] + q[1])


def ginv(p):
    n = p[0] * p[0] + p[1] * p[1]
    return (p[0] / n, -p[1] / n)


GZERO = (Fraction(0), Fraction(0))
GONE = (Fraction(1), Fraction(0))


def build_cross7_weight():
    octo = cayley_dickson(8)
    assert all(octo[0][j] == [int(t == j) for t in range(8)] and octo[j][0] == [int(t == j) for t in range(8)] for j in range(8))
    assert all(octo[i][i] == [-1] + [0] * 7 for i in range(1, 8))

    def omul(x, y):
        return [sum(x[i] * y[j] * octo[i][j][k] for i in range(8) for j in range(8)) for k in range(8)]

    for x, y in (([1, 2, -1, 3, 0, 2, -2, 1], [2, -1, 1, 1, 3, -2, 0, 1]), ([0, 1, 4, -1, 2, 2, -3, 1], [1, 1, -2, 0, 3, 1, 1, -1])):
        assert sum(t * t for t in omul(x, y)) == sum(t * t for t in x) * sum(t * t for t in y)
    phi = [[[octo[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)]
    assert all(phi[i][j][k] == -phi[j][i][k] == -phi[i][k][j] for i in range(7) for j in range(7) for k in range(7))
    assert sum(1 for i in range(7) for j in range(7) for k in range(7) if phi[i][j][k]) == 42

    def cross(i, j):
        return next((k, phi[i][j][k]) for k in range(7) if phi[i][j][k])

    z, a1 = 0, 1
    b1, s1 = cross(z, a1)
    a2 = next(t for t in range(7) if t not in (z, a1, b1))
    b2, s2 = cross(z, a2)
    a3, _ = cross(a1, a2)
    b3, s3 = cross(z, a3)
    assert sorted([z, a1, b1, a2, b2, a3, b3]) == list(range(7))

    def vec(pairs):
        v = [GZERO] * 7
        for t, c in pairs:
            v[t] = gadd(v[t], c)
        return v

    F0, F1 = Fraction(0), Fraction(1)
    basis = [vec([(z, (F1, F0))])]
    basis += [vec([(a, (F1, F0)), (b, (F0, Fraction(-s)))]) for a, b, s in ((a1, b1, s1), (a2, b2, s2), (a3, b3, s3))]
    basis += [vec([(a, (F1, F0)), (b, (F0, Fraction(s)))]) for a, b, s in ((a1, b1, s1), (a2, b2, s2), (a3, b3, s3))]
    nz = [(i, j, k, phi[i][j][k]) for i in range(7) for j in range(7) for k in range(7) if phi[i][j][k]]

    def form(B):
        out = {}
        for u in range(7):
            for v in range(7):
                for w in range(7):
                    tot = GZERO
                    for i, j, k, val in nz:
                        t = gmul(gmul(B[u][i], B[v][j]), B[w][k])
                        tot = gadd(tot, (t[0] * val, t[1] * val))
                    if tot != GZERO:
                        out[(u, v, w)] = tot
        return out

    def scale(v, c):
        return [gmul(c, t) for t in v]

    F = form(basis)
    cz, dx = F[(0, 1, 4)], F[(1, 2, 3)]
    assert all(F[(0, 1 + m, 4 + m)] == cz for m in range(3))
    basis[0] = scale(basis[0], gmul(ginv(cz), (Fraction(2), F0)))
    basis[1] = scale(basis[1], ginv(dx))
    basis[4] = scale(basis[4], dx)
    for m in (4, 5, 6):
        basis[m] = scale(basis[m], (Fraction(1, 2), F0))
    F = form(basis)
    assert all(v[1] == 0 and v[0].denominator == 1 for v in F.values()), 'the weight-basis tensor is not integral'
    M = [[basis[u][row] for u in range(7)] for row in range(7)]
    det = GONE
    for c in range(7):
        p = next(rw for rw in range(c, 7) if M[rw][c] != GZERO)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = (-det[0], -det[1])
        det = gmul(det, M[c][c])
        inv = ginv(M[c][c])
        for rw in range(c + 1, 7):
            f = gmul(M[rw][c], inv)
            if f != GZERO:
                M[rw] = [gadd(x, (-gmul(f, y)[0], -gmul(f, y)[1])) for x, y in zip(M[rw], M[c])]
    assert det != GZERO, 'the weight vectors are dependent'
    return {key: int(v[0]) for key, v in F.items()}


class Ring:
    """Q[x]/(f): elements are tuples of d Fractions; products reduced with the monic version of f"""

    def __init__(self, modulus):
        f = [Fraction(c) for c in modulus]
        while f and f[-1] == 0:
            f.pop()
        assert len(f) >= 2, 'the modulus must have degree >= 1'
        lead = f[-1]
        self.f = [c / lead for c in f]
        self.d = len(f) - 1
        self.zero = tuple([Fraction(0)] * self.d)
        # x^k mod f for k = d .. 2d - 2, as coordinate vectors
        self.red = []
        cur = [-c for c in self.f[:-1]]
        for _ in range(self.d - 1):
            self.red.append(cur)
            nxt = [Fraction(0)] + cur[:-1]
            top = cur[-1]
            cur = [a - top * c for a, c in zip(nxt, self.f[:-1])]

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
    R = Ring(cert['modulus'])
    T = build_cross7_weight()
    print('tensor rebuilt from the Cayley-Dickson octonions: %d nonzero entries in the weight basis' % len(T))
    print('coefficient ring Q[x]/(f), f of degree %d' % R.d)

    def parse(c):
        assert len(c) == R.d
        return tuple(Fraction(s) for s in c)

    terms = [[[[parse(c) for c in poly][:m + 1] for poly in fac] for fac in term] for term in cert['terms']]
    assert len(terms) == r and all(len(fac) == 7 for term in terms for fac in term)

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

    nonzero_low = 0
    bad_top = 0
    total = {}
    for A, B, C in terms:
        BC = {(v, w): pmul(B[v], C[w]) for v in range(7) for w in range(7)}
        for u in range(7):
            if all(c == R.zero for c in A[u]):
                continue
            for v in range(7):
                for w in range(7):
                    prod = pmul(A[u], BC[(v, w)])
                    acc = total.setdefault((u, v, w), [R.zero] * (m + 1))
                    for e, c in enumerate(prod):
                        acc[e] = R.add(acc[e], c)
    for u in range(7):
        for v in range(7):
            for w in range(7):
                acc = total.get((u, v, w), [R.zero] * (m + 1))
                acc = acc + [R.zero] * (m + 1 - len(acc))
                nonzero_low += sum(1 for e in range(m) if acc[e] != R.zero)
                if acc[m] != R.const(T.get((u, v, w), 0)):
                    bad_top += 1
    if nonzero_low == 0 and bad_top == 0:
        print('VERIFIED: sum_i a_i(t) (x) b_i(t) (x) c_i(t) = t^%d T + O(t^%d) exactly in Q[x]/(f), with %d terms; '
              'hence the border rank of the 7-dimensional cross product over C is at most %d.' % (m, m + 1, r, r))
    else:
        print('FAILED: %d coefficients of t^0..t^%d are nonzero; %d entries of the t^%d coefficient differ from T'
              % (nonzero_low, m - 1, bad_top, m))


if __name__ == '__main__':
    main()
