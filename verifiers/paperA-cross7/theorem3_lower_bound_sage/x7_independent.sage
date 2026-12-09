# x7_independent.sage -- a second, separately written enumeration over F_p, working in the full 49-dimensional space V (x) V
#   (no quotient module, none of the code of x7_lib.sage or x7_engine.sage). It uses only x7_setup.sobj: the tensor, the weights of the
#   basis vectors and the six positive root matrices.
#   Enumerates every r-dimensional subspace E of V (x) V over F_p that contains the 7 slices T(V*), is a sum of weight spaces, and is
#   mapped into itself by the six raising operators X (x) 1 + 1 (x) X. Counts them and counts those passing both prolongation tests,
#   with the tests written directly from their definition:
#       (210):  dim { tensors in E (x) V  that are symmetric in the two slots (first of E, new one) } >= r,
#       (120):  the same with the second slot of E.
# usage: run_sage.sh x7_independent.sage <r> <p>
import itertools, time, os
D = load('x7_setup.sobj'); T, WT, POS, ELL, N = D['T'], D['wt'], D['pos'], D['ell'], D['N']
r = int(sys.argv[1]); p = int(sys.argv[2]); F = GF(p); NN = N * N
wt2 = [tuple(a + b for a, b in zip(WT[(0, i)], WT[(1, j)])) for i in range(N) for j in range(N)]            # weight of e_i (x) e_j
ops = [(M[0].tensor_product(identity_matrix(QQ, N)) + identity_matrix(QQ, N).tensor_product(M[1])).change_ring(F) for d, M in POS]   # act on column vectors
slices = [vector(F, [T[i][j][k] for i in range(N) for j in range(N)]) for k in range(N)]
weights = sorted(set(wt2), key=lambda w: -(vector(QQ, w) * ELL)); idx = {w: [n for n in range(NN) if wt2[n] == w] for w in weights}
Tpart = {w: [s for s in slices if any(s[n] != 0 for n in idx[w])] for w in weights}
for w in weights: assert all(all(s[n] == 0 for n in range(NN) if n not in idx[w]) for s in Tpart[w])
assert sum(len(v) for v in Tpart.values()) == N
def subspaces(d, kap):
    for piv in itertools.combinations(range(kap), d):
        free = [(row, c) for row, pc in enumerate(piv) for c in range(pc + 1, kap) if c not in piv]
        for vals in itertools.product(F, repeat=len(free)):
            Cm = matrix(F, d, kap)
            for row, pc in enumerate(piv): Cm[row, pc] = 1
            for (row, c), v in zip(free, vals): Cm[row, c] = v
            yield Cm
VS = VectorSpace(F, NN)
def symmetric_dim(E, slot):
    """dim of { X in E (x) V : X symmetric in (slot of E, new slot) }, by solving for the coefficients directly"""
    rows = E.rows(); unknowns = [(a, l) for a in range(len(rows)) for l in range(N)]; eqs = []
    # X[i][j][l] = sum_a x_{a,l} e_a[i][j];  slot 0: X[i][j][l] = X[l][j][i];  slot 1: X[i][j][l] = X[i][l][j]
    for i in range(N):
        for j in range(N):
            for l in range(N):
                i2, j2, l2 = (l, j, i) if slot == 0 else (i, l, j)
                if (i, j, l) >= (i2, j2, l2): continue
                eq = [0] * len(unknowns)
                for a, e in enumerate(rows):
                    eq[a * N + l] += e[N * i + j]; eq[a * N + l2] -= e[N * i2 + j2]
                eqs.append(eq)
    return len(unknowns) - matrix(F, eqs).rank()
count = 0; passing = 0; t0 = time.time()
def dfs(n, comps, dim):
    """comps: weight -> subspace of the full weight space (as a subspace of F^49) already chosen"""
    global count, passing
    if n == len(weights):
        if dim != r: return
        E = matrix(F, [v for w in weights for v in comps[w].basis()])
        for X in ops:                                                # stability, checked again on the finished subspace
            assert all((X * v) in E.row_space() for v in E.rows())
        count += 1; passing += (symmetric_dim(E, 0) >= r and symmetric_dim(E, 1) >= r); return
    w = weights[n]; Wsp = VS.subspace([VS.gen(i) for i in idx[w]])
    # allowed: vectors of weight w whose images under all raising operators lie in the chosen components of higher weight
    Esofar = VS.subspace([v for w2 in weights[:n] for v in comps[w2].basis()])
    A = Wsp
    for X in ops:
        B = matrix(F, [X * v for v in A.basis()]) if A.dimension() else matrix(F, 0, NN)
        if A.dimension() == 0: break
        Q = VS.quotient(Esofar); img = matrix(F, [Q.quotient_map()(vector(F, b)) for b in B.rows()]) if Esofar.dimension() < NN else matrix(F, A.dimension(), 0)
        K = img.left_kernel(); A = VS.subspace([sum(c * b for c, b in zip(kv, A.basis())) for kv in K.basis()])
    Tw = VS.subspace(Tpart[w])
    if not Tw.is_subspace(A): return                                # the slices of this weight must lie in E
    comp_basis = [b for b in A.basis()]                             # choose a complement of Tw in A
    Cq = A.quotient(Tw); lift = [Cq.lift(g) for g in Cq.gens()]
    maxd = min(len(lift), r - dim - Tw.dimension() - sum(len(Tpart[w2]) for w2 in weights[n + 1:]))
    for d in range(maxd, -1, -1):
        for Cm in subspaces(d, len(lift)):
            comps[w] = VS.subspace(list(Tw.basis()) + [sum(Cm[row, c] * lift[c] for c in range(len(lift))) for row in range(d)])
            dfs(n + 1, comps, dim + comps[w].dimension()); del comps[w]
dfs(0, {}, 0)
print('independent enumeration over F_%d, r = %d: %d Borel-stable subspaces E of dimension %d containing T(V*); %d pass both prolongation tests  (%.0f s)' % (p, r, count, r, passing, time.time() - t0))
