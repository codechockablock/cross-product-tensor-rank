# Independent verifier for certificate_tau3_r20.json (pure Python integers / Fractions; no floating point trusted).
# Claim: the 3 x 12 x 12 tensor of left multiplication span{1,i,j} x H^3 -> H^3 has a real decomposition with
# 20 rank-one terms, so R_R(tau (+)_A tau (+)_A tau) <= 20 < 21.
import json, itertools, sys
from fractions import Fraction
c = json.load(open(sys.argv[1])); r, q, K, X, free, KY, Y = c['r'], c['q'], c['K'], c['X'], c['free'], c['KY'], c['Y']
# quaternion multiplication table (basis 1, i, j, k), built from Hamilton's rules
mult = {(0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3), (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
        (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1), (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0)}
n = 4 * q; T = [[[0] * n for _ in range(n)] for _ in range(3)]
for a in range(3):                       # a in {1, i, j}
    for blk in range(q):
        for xb in range(4):
            s, kb = mult[(a, xb)]; T[a][4 * blk + xb][4 * blk + kb] = s
I, J, Kd = 3, n, n; neq = I * J * Kd; nv = r * (I + J + Kd); assert len(X) == nv and len(free) == neq == len(set(free))
A = lambda a, t: X[a * r + t]; B = lambda j, t: X[I * r + j * r + t]; C = lambda k, t: X[(I + J) * r + k * r + t]
S3 = 2 ** (3 * K)
Fmax = max(abs(sum(A(a, t) * B(j, t) * C(k, t) for t in range(r)) - T[a][j][k] * S3) for a in range(I) for j in range(J) for k in range(Kd))
col = {v: p for p, v in enumerate(free)}; J0 = [[0] * neq for _ in range(neq)]
for a, j, k in itertools.product(range(I), range(J), range(Kd)):
    row = (a * J + j) * Kd + k
    for t in range(r):
        for v, val in ((a * r + t, B(j, t) * C(k, t)), (I * r + j * r + t, A(a, t) * C(k, t)), ((I + J) * r + k * r + t, A(a, t) * B(j, t))):
            if v in col: J0[row][col[v]] += val
SC = 2 ** (KY + 2 * K); J0T = list(zip(*J0))
delta_num = max(sum(abs((SC if a == b else 0) - sum(ya * jb for ya, jb in zip(Y[a], J0T[b]))) for b in range(neq)) for a in range(neq))
delta = Fraction(delta_num, SC); assert delta < 1
beta = Fraction(max(sum(abs(v) for v in row) for row in Y), 2 ** KY) / (1 - delta)
eta = beta * Fraction(Fmax, S3); M = Fraction(max(abs(v) for v in X), 2 ** K); rho = Fraction(1, 10 ** 6); L = 6 * r * (M + rho)
h = beta * L * eta
print('delta %.3e beta %.3e ||F(x0)|| %.3e eta %.3e L %.2f h %.3e' % (float(delta), float(beta), Fmax / S3, float(eta), float(L), float(h)))
assert h <= Fraction(1, 2) and 2 * eta <= rho
print('VERIFIED: a real rank-%d decomposition of %d cop%s of tau sharing A exists within %.1e of the certificate point.' % (r, q, 'y' if q == 1 else 'ies', float(2 * eta)))
