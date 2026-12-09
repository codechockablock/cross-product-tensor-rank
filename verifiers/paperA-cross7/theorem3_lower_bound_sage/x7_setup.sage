# x7_setup.sage -- exact setup over QQ for border apolarity of the 7-dimensional cross product.
#   Tensor: the alternating form phi on C^7 in a basis z, x1, x2, x3, y1, y2, y3 of weight vectors of a maximal torus of G2:
#       phi(z, x_m, y_m) = 1 (m = 1, 2, 3),  phi(x1, x2, x3) = 1,  phi(y1, y2, y3) = 2,   extended antisymmetrically.
#   (This is degen/tensors.cross7()[0]; over C it is equivalent to the cross product x7. Checked below against that function.)
#   Computes: the stabilizer Lie algebra in gl_7 x gl_7 x gl_7, its diagonal torus, the root spaces, and a Borel subalgebra
#   (positive roots chosen by a fixed generic functional). Every positive root vector is checked to annihilate T. Saves x7_setup.sobj.
import os, sys, itertools
N = 7
T = [[[0] * N for _ in range(N)] for _ in range(N)]
def put(i, j, k, v):
    for (a, b, c), s in (((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((j, i, k), -1), ((i, k, j), -1), ((k, j, i), -1)): T[a][b][c] = s * v
for m in (1, 2, 3): put(0, m, m + 3, 1)
put(1, 2, 3, 1); put(4, 5, 6, 2)
sys.path.insert(0, '.')
import tensors
Tw = tensors.cross7()[0]; assert all(int(Tw[i, j, k]) == T[i][j][k] for i in range(N) for j in range(N) for k in range(N)); print('tensor equals degen/tensors.cross7()[0]: True')
unk = [(b, p, q) for b in range(3) for p in range(N) for q in range(N)]; ui = {u: n for n, u in enumerate(unk)}
eqs = matrix(QQ, N ** 3, 3 * N * N, sparse=True)
for i, j, k in itertools.product(range(N), repeat=3):
    row = N * N * i + N * j + k
    for ip in range(N):
        if T[ip][j][k]: eqs[row, ui[(0, i, ip)]] += T[ip][j][k]
    for jp in range(N):
        if T[i][jp][k]: eqs[row, ui[(1, j, jp)]] += T[i][jp][k]
    for kp in range(N):
        if T[i][j][kp]: eqs[row, ui[(2, k, kp)]] += T[i][j][kp]
K = eqs.right_kernel_matrix(); print('stabilizer Lie algebra dim', K.nrows())
diag = [ui[(b, p, p)] for b in range(3) for p in range(N)]
Kt = eqs.matrix_from_columns(diag).right_kernel_matrix(); print('diagonal torus dim', Kt.nrows())
wt = {(b, p): tuple(Kt[s, b * N + p] for s in range(Kt.nrows())) for b in range(3) for p in range(N)}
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
            M = [matrix(QQ, N, N) for _ in range(3)]
            for c, val in zip(cols, rrow):
                b, p, q = unk[c]; M[b][p, q] = val
            vecs.append(M)
        roots[d] = vecs
print('root spaces: %d, dims %s' % (len(roots), sorted(set(len(v) for v in roots.values()))))
# off-diagonal elements with zero torus weight (should be none: the torus is maximal)
zero_cols = [c for d, cols in groups.items() if all(x == 0 for x in d) for c in cols]
print('stabilizer elements of weight zero off the diagonal: %d' % (eqs.matrix_from_columns(zero_cols).right_kernel_matrix().nrows() if zero_cols else 0))
set_random_seed(20261201); ell = vector(ZZ, [ZZ.random_element(-1000, 1000) for _ in range(Kt.nrows())])
assert all(vector(QQ, d) * ell != 0 for d in roots)
pos = [(d, M) for d, Ms in roots.items() for M in Ms if vector(QQ, d) * ell > 0]
print('positive root vectors: %d' % len(pos))
for d, (X, Y, Z) in pos:
    for i, j, k in itertools.product(range(N), repeat=3):
        s = sum(X[i, ip] * T[ip][j][k] for ip in range(N)) + sum(Y[j, jp] * T[i][jp][k] for jp in range(N)) + sum(Z[k, kp] * T[i][j][kp] for kp in range(N))
        assert s == 0
print('all positive root vectors annihilate T: OK')
print('the three blocks of every root vector agree (diagonal G2):', all(M[0] == M[1] == M[2] for d, M in pos))
print('weights of the basis of slot 0 (in torus coordinates):', [wt[(0, p)] for p in range(N)])
save({'T': T, 'wt': wt, 'pos': pos, 'ell': ell, 'N': N, 'rk': Kt.nrows()}, 'x7_setup.sobj'); print('saved x7_setup.sobj')
