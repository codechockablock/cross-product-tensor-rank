# Independent verifier for certificate_cross7_r19.json. Pure Python integers/Fractions; no floating point is trusted.
# Claim: the 7D cross product tensor T has a real decomposition with 19 rank-one terms (so R_R(T) <= 19).
# Method (Newton-Kantorovich): with 56 coordinates fixed at dyadic rationals, the remaining square polynomial system
# F(y) = 0 (343 x 343) has a real root within 2*eta of the dyadic point y0, because h = beta*L*eta <= 1/2.
import json, itertools, random
from fractions import Fraction
c = json.load(open('certificate_cross7_r19.json')); r, K, X, free, KY, Y = c['r'], c['K'], c['X'], c['free'], c['KY'], c['Y']
# --- the tensor: octonions by Cayley-Dickson doubling (exact integers), cross product = imaginary part on Im O ---
def cd(n):
    if n == 1: return {(0, 0): {0: 1}}
    h = n // 2; Asub = cd(h)
    def mul(x, y):
        out = {}
        for (i, j), v in Asub.items():
            for k, w in v.items():
                out[k] = out.get(k, 0) + x.get(i, 0) * y.get(j, 0) * w
        return out
    conj = lambda x: {k: (v if k == 0 else -v) for k, v in x.items()}
    tab = {}
    for i in range(n):
        for j in range(n):
            a = {i: 1} if i < h else {}; b = {i - h: 1} if i >= h else {}
            cc = {j: 1} if j < h else {}; dd = {j - h: 1} if j >= h else {}
            left = {k: mul(a, cc).get(k, 0) - mul(conj(dd), b).get(k, 0) for k in range(h)}
            right = {k: mul(dd, a).get(k, 0) + mul(b, conj(cc)).get(k, 0) for k in range(h)}
            tab[(i, j)] = {k: v for k, v in list(left.items()) + [(k + h, v) for k, v in right.items()] if v}
    return tab
O = cd(8); T = [[[O[(i + 1, j + 1)].get(k + 1, 0) for k in range(7)] for j in range(7)] for i in range(7)]
# sanity: T is a genuine 7D cross product (bilinear, antisymmetric, orthogonal, |u x v|^2 = |u|^2|v|^2 - (u.v)^2)
cross = lambda u, v: [sum(u[i] * v[j] * T[i][j][k] for i in range(7) for j in range(7)) for k in range(7)]
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
rnd = random.Random(1)
for _ in range(200):
    u = [rnd.randint(-5, 5) for _ in range(7)]; v = [rnd.randint(-5, 5) for _ in range(7)]; w = cross(u, v)
    assert dot(w, u) == 0 and dot(w, v) == 0 and dot(w, w) == dot(u, u) * dot(v, v) - dot(u, v) ** 2 and cross(v, u) == [-z for z in w]
# --- exact quantities ---
n = 21 * r; assert len(X) == n and len(free) == 343 == len(set(free))
A = lambda i, t: X[i * r + t]; B = lambda j, t: X[7 * r + j * r + t]; C = lambda k, t: X[14 * r + k * r + t]
S3 = 2 ** (3 * K)
Fmax = max(abs(sum(A(i, t) * B(j, t) * C(k, t) for t in range(r)) - T[i][j][k] * S3) for i in range(7) for j in range(7) for k in range(7))
col = {v: q for q, v in enumerate(free)}; J0 = [[0] * 343 for _ in range(343)]
for i, j, k in itertools.product(range(7), repeat=3):
    row = i * 49 + j * 7 + k
    for t in range(r):
        for v, val in ((i * r + t, B(j, t) * C(k, t)), (7 * r + j * r + t, A(i, t) * C(k, t)), (14 * r + k * r + t, A(i, t) * B(j, t))):
            if v in col: J0[row][col[v]] += val
SC = 2 ** (KY + 2 * K)
J0T = list(zip(*J0))
delta_num = max(sum(abs((SC if a == b else 0) - sum(ya * jb for ya, jb in zip(Y[a], J0T[b]))) for b in range(343)) for a in range(343))
delta = Fraction(delta_num, SC); assert delta < 1
beta = Fraction(max(sum(abs(v) for v in row) for row in Y), 2 ** KY) / (1 - delta)
eta = beta * Fraction(Fmax, S3)
M = Fraction(max(abs(v) for v in X), 2 ** K); rho = Fraction(1, 10 ** 6); L = 3 * r * 2 * (M + rho)
h = beta * L * eta
print('delta %.3e  beta %.3e  ||F(x0)|| %.3e  eta %.3e  L %.2f  h %.3e' % (float(delta), float(beta), Fmax / S3, float(eta), float(L), float(h)))
assert h <= Fraction(1, 2) and 2 * eta <= rho
print('VERIFIED: a real rank-19 decomposition of the 7D cross product exists within %.1e (sup norm) of the certificate point.' % float(2 * eta))
