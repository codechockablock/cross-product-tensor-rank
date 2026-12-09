# x7_bruteforce.sage -- validation of the exact enumeration by brute force over a finite field F_p.
#   1. Enumerate EVERY Borel-stable subspace of dimension k = r - 7 of the pair module over F_p (top-down, all subspaces of each allowed
#      space), and count those that pass both prolongation tests (ranks computed over F_p).
#   2. Compare with the pieces written by x7_run.sage: the number of F_p-points of all pieces must equal the number of subspaces,
#      and the number of F_p-points of the surviving pieces must equal the number of passing subspaces.
# usage: run_sage.sh x7_bruteforce.sage <r> <p> [s t]
load('x7_lib.sage')
import itertools, time
r = int(sys.argv[1]); p = int(sys.argv[2]); s, t = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1); k = r - N; F = GF(p)
pr = Pair(s, t); W = pr.weights; mult = {w: len(pr.info[w]['comp']) for w in W}
maps = {key: [M.change_ring(F) for M in Ms] for key, Ms in pr.maps.items()}
slices = [vector(F, v) for v in pr.slices]
def allowed_p(w, Usub):
    a = mult[w]; blocks = []
    for (w1, w2), Ms in maps.items():
        if w1 != w: continue
        U2 = Usub.get(w2); n2 = mult[w2]
        Ann = U2.right_kernel_matrix().transpose() if U2 is not None and U2.nrows() else identity_matrix(F, n2)
        for M in Ms: blocks.append(M * Ann)
    if not blocks: return identity_matrix(F, a)
    return block_matrix([blocks], subdivide=False).left_kernel_matrix()
def subspaces(d, kap):
    """all d-dimensional subspaces of F^kap as reduced echelon matrices"""
    for piv in itertools.combinations(range(kap), d):
        free = [(row, c) for row, pc in enumerate(piv) for c in range(pc + 1, kap) if c not in piv]
        for vals in itertools.product(F, repeat=len(free)):
            Cm = matrix(F, d, kap)
            for row, pc in enumerate(piv): Cm[row, pc] = 1
            for (row, c), v in zip(free, vals): Cm[row, c] = v
            yield Cm
def tests(Usub):
    rows = list(slices)
    for w, M in Usub.items():
        comp = pr.info[w]['comp']
        for rw in M.rows():
            v = vector(F, N * N)
            for c, val in zip(comp, rw): v[c] = val
            rows.append(v)
    out = []
    for kind in (210, 120):
        mat = []
        for l in range(N):
            for u in rows:
                v = []
                if kind == 210:
                    for i, l2 in PAIRS2:
                        for j in range(N): v.append((u[N * l2 + j] if l == i else 0) - (u[N * i + j] if l == l2 else 0))
                else:
                    for i in range(N):
                        for j, m2 in PAIRS2: v.append((u[N * i + m2] if l == j else 0) - (u[N * i + j] if l == m2 else 0))
                mat.append(v)
        out.append(N * len(rows) - matrix(F, mat).rank())
    return out
count = 0; passing = 0; best = 0; t0 = time.time()
def dfs(n, Usub, budget):
    global count, passing, best
    if budget == 0:
        count += 1; a, b = tests(Usub); best = max(best, min(a, b)); passing += (a >= r and b >= r); return
    if n == len(W): return
    w = W[n]; A = allowed_p(w, Usub); kap = A.nrows()
    for d in range(min(kap, budget), -1, -1):
        if d == 0: dfs(n + 1, Usub, budget); continue
        for Cm in subspaces(d, kap):
            Usub[w] = Cm * A; dfs(n + 1, Usub, budget - d); del Usub[w]
dfs(0, {}, k)
print('brute force over F_%d, r = %d, pair (%d,%d): %d Borel-stable subspaces of dimension %d; %d pass both tests; best min(t210, t120) = %d  (%.0f s)' % (p, r, s, t, count, k, passing, best, time.time() - t0))
D = load('x7_r%d_pair%d%d.sobj' % (r, s, t))
def npoints(gb, neq, m):
    if m == 0: return 0 if (any(f != 0 for f in gb) or any(h == 0 for h in neq)) else 1
    Rp = PolynomialRing(F, ['p%d' % i for i in range(m)] + ['zz']); n = 0                  # one spare variable, so that the ring is multivariate also for m = 1
    conv = lambda f: Rp({tuple(e[:m]) + (0,): F(c) for e, c in f.dict().items()})
    for f in list(gb) + list(neq): assert all(x == 0 for e in f.dict() for x in e[m:]), 'a region uses a parameter beyond its count'
    G = [conv(f) for f in gb]; H = [conv(h) for h in neq]
    for pt in itertools.product(F, repeat=m):
        if all(f(*pt, 0) == 0 for f in G) and all(h(*pt, 0) != 0 for h in H): n += 1
    return n
tot = sum(npoints(gb, neq, m) for gb, neq, m, path in D['leaves']); sv = sum(npoints(gb, neq, m) for U, gb, neq, m, path in D['survivors'])
print('exact enumeration, counted over F_%d: %d points in %d pieces; %d points in %d surviving pieces' % (p, tot, len(D['leaves']), sv, len(D['survivors'])))
print('MATCH' if (tot, sv) == (count, passing) else 'MISMATCH')
