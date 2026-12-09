# Exact setup over QQ (no Groebner bases, no bapolar): stabilizer Lie algebra of the triality tensor, its diagonal torus,
# root spaces, and a Borel (positive system from a fixed generic functional). Saves everything with save().
import os, sys, itertools
sys.path.insert(0, '.')
from clifford_tensor import clifford_tensor
P, dims = clifford_tensor(); R = P.parent(); g = R.gens()
T = [[[0] * 8 for _ in range(8)] for _ in range(8)]
for m, c in P.dict().items():
    e = list(m); i = e[:8].index(1); j = e[8:16].index(1); k = e[16:].index(1); T[i][j][k] = c
# unknowns: X (A block), Y (B block), Z (C block), each 8x8, index ((blk, row, col))
unk = [(b, p, q) for b in range(3) for p in range(8) for q in range(8)]; ui = {u: n for n, u in enumerate(unk)}
eqs = matrix(QQ, 512, 192, sparse=True)
for i, j, k in itertools.product(range(8), repeat=3):
    row = 64 * i + 8 * j + k
    for ip in range(8):
        if T[ip][j][k]: eqs[row, ui[(0, i, ip)]] += T[ip][j][k]
    for jp in range(8):
        if T[i][jp][k]: eqs[row, ui[(1, j, jp)]] += T[i][jp][k]
    for kp in range(8):
        if T[i][j][kp]: eqs[row, ui[(2, k, kp)]] += T[i][j][kp]
K = eqs.right_kernel_matrix(); print('stabilizer Lie algebra dim', K.nrows())
diag = [ui[(b, p, p)] for b in range(3) for p in range(8)]
Kt = eqs.matrix_from_columns(diag).right_kernel_matrix(); print('diagonal torus dim', Kt.nrows())
wt = {(b, p): tuple(Kt[s, b * 8 + p] for s in range(Kt.nrows())) for b in range(3) for p in range(8)}
groups = {}
for (b, p, q) in unk:
    if p != q:
        d = tuple(wt[(b, p)][s] - wt[(b, q)][s] for s in range(Kt.nrows())); groups.setdefault(d, []).append(ui[(b, p, q)])
roots = {}
for d, cols in groups.items():
    if all(x == 0 for x in d): continue
    Kd = eqs.matrix_from_columns(cols).right_kernel_matrix()
    if Kd.nrows():
        vecs = []
        for rrow in Kd.rows():
            M = [matrix(QQ, 8, 8) for _ in range(3)]
            for c, val in zip(cols, rrow):
                b, p, q = unk[c]; M[b][p, q] = val
            vecs.append(M)
        roots[d] = vecs
print('root spaces: %d, dims %s' % (len(roots), sorted(set(len(v) for v in roots.values()))))
set_random_seed(20261129); ell = vector(ZZ, [ZZ.random_element(-1000, 1000) for _ in range(Kt.nrows())])
assert all(vector(QQ, d) * ell != 0 for d in roots)
pos = [(d, M) for d, Ms in roots.items() for M in Ms if vector(QQ, d) * ell > 0]
print('positive root vectors: %d' % len(pos))
# sanity: each positive root vector annihilates T; torus acts diagonally
for d, (X, Y, Z) in pos:
    for i, j, k in itertools.product(range(8), repeat=3):
        s = sum(X[i, ip] * T[ip][j][k] for ip in range(8)) + sum(Y[j, jp] * T[i][jp][k] for jp in range(8)) + sum(Z[k, kp] * T[i][j][kp] for kp in range(8))
        assert s == 0
print('all positive root vectors annihilate T: OK')
save({'T': T, 'wt': wt, 'pos': pos, 'ell': ell}, 'ex_setup.sobj'); print('saved')
