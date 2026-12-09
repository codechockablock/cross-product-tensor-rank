# tensors.py -- the tensors known to the degeneration toolkit, each as an integer array in a basis of torus weight vectors.
#   triality()  : 8 x 8 x 8, Clifford multiplication V (x) S+ -> S- for D4 (= octonion multiplication over C), 32 entries +-1.
#   mm(n)       : n^2 x n^2 x n^2 matrix multiplication, T[n i + j][n j + k][n k + i] = 1.
#   cross7()    : 7 x 7 x 7, the 7-dimensional cross product over C, written in a basis of weight vectors of a maximal torus of G2.
#                 Basis (z, x1, x2, x3, y1, y2, y3); phi(z, x_m, y_m) = 1, phi(x1, x2, x3) = 1, phi(y1, y2, y3) = 2.
#                 Returns (Tw, g): Tw integer array, g a 7 x 7 matrix of Gaussian rationals with  Tw[u, v, w] = phi(g_u, g_v, g_w),
#                 where phi(e_i, e_j, e_k) = <e_i x e_j, e_k> is the cross product of the Cayley-Dickson octonions and g_u = column u of g.
# Everything here is exact (Python integers and Fractions). Self-test: python tensors.py
import itertools
from fractions import Fraction
import numpy as np

def triality():
    sub = lambda par: [frozenset(s) for k in range(5) for s in itertools.combinations(range(4), k) if k % 2 == par]
    Sp, Sm = sub(0), sub(1); T = np.zeros((8, 8, 8), dtype=np.int64)
    for v in range(8):
        i = v % 4
        for j, J in enumerate(Sp):
            if (v < 4) == (i in J): continue
            K = (J | {i}) if v < 4 else (J - {i}); T[v, j, Sm.index(K)] += (-1) ** sum(1 for x in J if x < i)
    return T

def mm(n):
    T = np.zeros((n * n,) * 3, dtype=np.int64)
    for i, j, k in itertools.product(range(n), repeat=3): T[n * i + j, n * j + k, n * k + i] = 1
    return T

def cayley_dickson(n):
    """structure constants of the Cayley-Dickson algebra of dimension n = 1, 2, 4, 8: e_i e_j = sum_k M[i][j][k] e_k (integers)"""
    if n == 1: return [[[1]]]
    h = n // 2; A = cayley_dickson(h)
    mul = lambda x, y: [sum(x[i] * y[j] * A[i][j][k] for i in range(h) for j in range(h)) for k in range(h)]
    conj = lambda x: [x[0]] + [-t for t in x[1:]]; add = lambda x, y: [s + t for s, t in zip(x, y)]; neg = lambda x: [-t for t in x]
    M = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            ei = [int(t == i) for t in range(n)]; ej = [int(t == j) for t in range(n)]; a, b, c, d = ei[:h], ei[h:], ej[:h], ej[h:]
            M[i][j] = add(mul(a, c), neg(mul(conj(d), b))) + add(mul(d, a), mul(b, conj(c)))      # (a, b)(c, d) = (ac - d*b, da + bc*)
    return M

def cross7_compact():
    """phi[i][j][k] = <e_i x e_j, e_k> for the imaginary octonion units e_1..e_7 (indices 0..6): totally antisymmetric, 42 entries +-1"""
    M = cayley_dickson(8); phi = np.array([[[M[i + 1][j + 1][k + 1] for k in range(7)] for j in range(7)] for i in range(7)], dtype=np.int64)
    assert (np.abs(phi) == 1).sum() == 42 and all(np.array_equal(phi, s * np.transpose(phi, p)) for p, s in (((1, 0, 2), -1), ((0, 2, 1), -1), ((1, 2, 0), 1)))
    return phi

class G:                                                          # Gaussian rationals, just enough arithmetic
    def __init__(s, re=0, im=0): s.re, s.im = Fraction(re), Fraction(im)
    def __add__(s, o): o = o if isinstance(o, G) else G(o); return G(s.re + o.re, s.im + o.im)
    __radd__ = __add__
    def __mul__(s, o): o = o if isinstance(o, G) else G(o); return G(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, G) else G(o); return s.re == o.re and s.im == o.im
    def inv(s): n = s.re * s.re + s.im * s.im; return G(s.re / n, -s.im / n)
    def __repr__(s): return '%s%+si' % (s.re, s.im)

def cross7():
    phi = cross7_compact(); cross = lambda i, j: next((k, int(phi[i, j, k])) for k in range(7) if phi[i, j, k])   # e_i x e_j = sign e_k
    z = 0; a1 = 1; b1, s1 = cross(z, a1)                                                    # J v = z x v is a complex structure on z-perp
    a2 = next(t for t in range(7) if t not in (z, a1, b1)); b2, s2 = cross(z, a2)
    a3, s3a = cross(a1, a2); b3, s3 = cross(z, a3)
    assert sorted([z, a1, b1, a2, b2, a3, b3]) == list(range(7))
    I = G(0, 1); col = lambda pairs: [sum((c for t, c in pairs if t == row), G(0)) for row in range(7)]
    # x_m = a_m - i J a_m  (J-eigenvalue +i),  y_m = a_m + i J a_m,  with J a_m = s_m e_{b_m}
    X = [col([(a, G(1)), (b, G(0, -s))]) for a, b, s in ((a1, b1, s1), (a2, b2, s2), (a3, b3, s3))]
    Y = [col([(a, G(1)), (b, G(0, s))]) for a, b, s in ((a1, b1, s1), (a2, b2, s2), (a3, b3, s3))]
    Z = col([(z, G(1))]); basis = [Z] + X + Y
    def form(B): return [[[sum((int(phi[i, j, k]) * B[u][i] * B[v][j] * B[w][k] for i in range(7) for j in range(7) for k in range(7) if phi[i, j, k]), G(0))
                           for w in range(7)] for v in range(7)] for u in range(7)]
    F = form(basis)
    # rescale: z by 1 / F[z, x1, y1] so that those entries become 1; x1 by 1 / F[x1, x2, x3] and y1 by its inverse, then y's stay paired
    cz = F[0][1][4]; assert all(F[0][1 + m][4 + m] == cz for m in range(3)) and not cz == 0
    basis[0] = [cz.inv() * t for t in basis[0]]
    d = F[1][2][3]; assert not d == 0
    basis[1] = [d.inv() * t for t in basis[1]]; basis[4] = [d * t for t in basis[4]]
    # now phi(z, x_m, y_m) = 1, phi(x1, x2, x3) = 1 and phi(y1, y2, y3) = 16. Balance: z -> 2 z, y_m -> y_m / 2 gives 1, 1 and 2.
    basis[0] = [2 * t for t in basis[0]]
    for m in (4, 5, 6): basis[m] = [G(Fraction(1, 2)) * t for t in basis[m]]
    F = form(basis); assert all(t.im == 0 and t.re.denominator == 1 for A_ in F for B_ in A_ for t in B_), 'not an integer tensor'
    Tw = np.array([[[int(t.re) for t in B_] for B_ in A_] for A_ in F], dtype=np.int64)
    g = [[basis[u][row] for u in range(7)] for row in range(7)]                              # columns = new basis vectors
    return Tw, g

def torus_lattice(T):
    """integer basis (rows; each a triple of weight vectors hA, hB, hC flattened) of the diagonal one-parameter subgroups fixing T,
    modulo the slot-constant ones (s, t, u) with s + t + u = 0. Computed with sympy over Q."""
    import sympy
    dA, dB, dC = T.shape; sup = np.argwhere(T != 0); M = sympy.zeros(len(sup), dA + dB + dC)
    for n_, (i, j, k) in enumerate(sup): M[n_, i] = M[n_, dA + j] = M[n_, dA + dB + k] = 1
    null = M.nullspace(); U = [[1] * dA + [-1] * dB + [0] * dC, [0] * dA + [1] * dB + [-1] * dC]
    rows = []; span = sympy.Matrix(U)
    for v in null:
        v = v.T; cand = span.col_join(v)
        if cand.rank() > span.rank():
            den = sympy.ilcm(*[sympy.Rational(t).q for t in v]); w = [int(t * den) for t in v]; gcd = int(sympy.igcd(*w)) or 1
            rows.append([t // gcd for t in w]); span = cand
    return np.array(rows, dtype=np.int64).reshape(len(rows), sum(T.shape))     # explicit width: the lattice can be empty (no diagonal torus)

if __name__ == '__main__':
    T8 = triality(); print('triality: %s, %d nonzero entries, torus rank %d' % (T8.shape, (T8 != 0).sum(), len(torus_lattice(T8))))
    T9 = mm(3); print('mm(3): %s, %d nonzero entries, torus rank %d' % (T9.shape, (T9 != 0).sum(), len(torus_lattice(T9))))
    Tw, g = cross7(); L = torus_lattice(Tw)
    print('cross7 in a weight basis: %s, %d nonzero entries, values %s, torus rank %d' % (Tw.shape, (Tw != 0).sum(), sorted(set(Tw[Tw != 0].tolist())), len(L)))
    print('   antisymmetric: %s' % all(np.array_equal(Tw, s * np.transpose(Tw, p)) for p, s in (((1, 0, 2), -1), ((0, 2, 1), -1))))
    print('   nonzero entries (u <= v <= w up to order):', sorted({tuple(sorted(t)) for t in map(tuple, np.argwhere(Tw != 0))}))
    print('   torus lattice basis (hA | hB | hC):'); [print('     ', row[:7], row[7:14], row[14:]) for row in L]
    print('   change of basis g (columns z, x1, x2, x3, y1, y2, y3 in terms of e_1..e_7):'); [print('     ', row) for row in g]
