# Independent verifier for a border-rank certificate of the triality (octonion) tensor. Pure Python integers and Fractions;
# no floating point is trusted, and nothing is imported from the project.
#
# Claim checked: there are r real rank-one tensors a_q (x) b_q (x) c_q whose sum S agrees with T on every coordinate
# (i, j, k) with hA[i] + hB[j] + hC[k] <= 0, where hA, hB, hC are integer weights for which every term of T has weight 0.
# Consequence: lam(t) = (t^hA, t^hB, t^hC) fixes T, and S - T is supported on positive weights, so lam(t).S -> T as t -> 0+.
# Each lam(t).S has rank <= r. Hence the border rank of T over the reals (and so over the complex numbers) is at most r.
#
# Method (Newton-Kantorovich, as in verify_certificate.py): with the non-free coordinates fixed at dyadic rationals, the
# remaining square polynomial system F(y) = 0 has a real root within 2*eta of the dyadic point, because h = beta*L*eta <= 1/2.
# usage: python3 rv_border_verify.py certificate.json
import json, sys, itertools
from fractions import Fraction
c = json.load(open(sys.argv[1])); r, K, KY, X, free, Y = c['r'], c['K'], c['KY'], c['X'], c['free'], c['Y']; hA, hB, hC = c['hA'], c['hB'], c['hC']
# --- the tensor: Clifford multiplication V (x) S+ -> S- for D4, spinors = exterior algebra of a 4-dimensional space ---
def subsets(par): return [frozenset(s) for k in range(5) for s in itertools.combinations(range(4), k) if k % 2 == par]
Sp, Sm = subsets(0), subsets(1); T = [[[0] * 8 for _ in range(8)] for _ in range(8)]
for vi in range(8):
    i = vi % 4
    for sj, Jset in enumerate(Sp):
        if vi < 4:                                   # e_i acts by wedge
            if i in Jset: continue
            Kset = Jset | {i}
        else:                                        # f_i acts by contraction
            if i not in Jset: continue
            Kset = Jset - {i}
        T[vi][sj][Sm.index(Kset)] += (-1) ** sum(1 for j in Jset if j < i)
terms = [(i, j, k) for i, j, k in itertools.product(range(8), repeat=3) if T[i][j][k]]
assert len(terms) == 32 and all(abs(T[i][j][k]) == 1 for i, j, k in terms)
# --- the one-parameter subgroup fixes T; the constrained coordinates ---
assert len(hA) == len(hB) == len(hC) == 8 and all(isinstance(v, int) for v in hA + hB + hC)
assert all(hA[i] + hB[j] + hC[k] == 0 for i, j, k in terms)
rows = [(i, j, k) for i, j, k in itertools.product(range(8), repeat=3) if hA[i] + hB[j] + hC[k] <= 0]; m = len(rows)
n = 24 * r; assert len(X) == n and len(free) == m == len(set(free)) and all(0 <= v < n for v in free) and len(Y) == m and all(len(row) == m for row in Y)
idx = lambda s, q, i: s * 8 * r + q * 8 + i
A = [[X[idx(0, q, i)] for i in range(8)] for q in range(r)]; B = [[X[idx(1, q, i)] for i in range(8)] for q in range(r)]; C = [[X[idx(2, q, i)] for i in range(8)] for q in range(r)]
S3 = 2 ** (3 * K)
Fmax = max(abs(sum(A[q][i] * B[q][j] * C[q][k] for q in range(r)) - T[i][j][k] * S3) for i, j, k in rows)
col = {v: q for q, v in enumerate(free)}; J0 = [[0] * m for _ in range(m)]
for row, (i, j, k) in enumerate(rows):
    for q in range(r):
        for v, val in ((idx(0, q, i), B[q][j] * C[q][k]), (idx(1, q, j), A[q][i] * C[q][k]), (idx(2, q, k), A[q][i] * B[q][j])):
            if v in col: J0[row][col[v]] += val
SC = 2 ** (KY + 2 * K); J0T = list(zip(*J0))
delta_num = max(sum(abs((SC if a == b else 0) - sum(ya * jb for ya, jb in zip(Y[a], J0T[b]))) for b in range(m)) for a in range(m))
delta = Fraction(delta_num, SC); assert delta < 1
beta = Fraction(max(sum(abs(v) for v in row) for row in Y), 2 ** KY) / (1 - delta)          # >= ||J0^-1||_inf
eta = beta * Fraction(Fmax, S3)                                                              # >= ||J0^-1 F(x0)||_inf
M = Fraction(max(abs(v) for v in X), 2 ** K); rho = Fraction(1, 10 ** 6); L = 3 * r * 2 * (M + rho)   # Lipschitz bound of F' on B(x0, rho)
h = beta * L * eta
print('r = %d: %d constrained coordinates, %d unknowns of which %d free' % (r, m, n, m))
print('delta %.3e  beta %.3e  ||F(x0)|| %.3e  eta %.3e  L %.2f  h %.3e' % (float(delta), float(beta), Fmax / S3, float(eta), float(L), float(h)))
assert h <= Fraction(1, 2) and 2 * eta <= rho
print('VERIFIED: a real tensor of rank <= %d agrees with T on all coordinates of weight <= 0 (within %.1e of the certificate point),' % (r, float(2 * eta)))
print('          so the triality tensor has border rank <= %d.' % r)
