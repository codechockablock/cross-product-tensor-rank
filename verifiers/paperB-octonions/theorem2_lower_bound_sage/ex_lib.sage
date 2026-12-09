# Exact pair-space machinery: weights, quotient by T(C*), induced raising maps, Borel-stable subspace enumeration, tests.
import itertools
D = load('ex_setup.sobj')
T, WT, POS, ELL = D['T'], D['wt'], D['pos'], D['ell']
def Tent(s, t, a, b, c):          # entry of T with slot s index a, slot t index b, third slot index c
    idx = [0, 0, 0]; idx[s] = a; idx[t] = b; idx[3 - s - t] = c; return T[idx[0]][idx[1]][idx[2]]
class Pair:
    def __init__(self, s, t):
        self.s, self.t = s, t; u = 3 - s - t
        self.wt = [tuple(WT[(s, i)][q] + WT[(t, j)][q] for q in range(6)) for i in range(8) for j in range(8)]
        self.slices = [vector(QQ, [Tent(s, t, i, j, k) for i in range(8) for j in range(8)]) for k in range(8)]
        self.R = []
        for d, M in POS:
            X, Y = M[s], M[t]; self.R.append(X.tensor_product(identity_matrix(QQ, 8)) + identity_matrix(QQ, 8).tensor_product(Y))
        ws = sorted(set(self.wt), key=lambda w: -(vector(QQ, w) * ELL)); self.weights = []; self.info = {}
        for w in ws:
            I = [n for n in range(64) if self.wt[n] == w]
            Sl = [v for v in self.slices if any(v[n] for n in range(64)) and self.wt[next(n for n in range(64) if v[n])] == w]
            Sm = matrix(QQ, [[v[n] for n in I] for v in Sl]) if Sl else matrix(QQ, 0, len(I))
            piv = Sm.echelon_form().pivots() if Sl else ()
            comp = [I[c] for c in range(len(I)) if c not in piv]
            if not comp: continue
            Bfull = matrix(QQ, [list(r) for r in Sm.rows()] + [[1 if I[c] == cc else 0 for c in range(len(I))] for cc in comp])
            self.weights.append(w); self.info[w] = dict(I=I, comp=comp, Binv=Bfull.inverse(), nT=len(Sl))
        self.maps = {}                                  # (w, w2) -> list of matrices Q_w -> Q_w2 (row convention)
        for w in self.weights:
            for Rm in self.R:
                img = [Rm * vector(QQ, [1 if n == c else 0 for n in range(64)]) for c in self.info[w]['comp']]
                tgt = {self.wt[n] for v in img for n in range(64) if v[n]}
                for w2 in tgt:
                    if w2 not in self.info: continue            # lands entirely in T(C*) weight with no quotient
                    M = matrix(QQ, [self.red(w2, v) for v in img])
                    if M != 0: self.maps.setdefault((w, w2), []).append(M)
    def red(self, w, v):
        inf = self.info[w]; coeffs = vector(QQ, [v[n] for n in inf['I']]) * inf['Binv']; return list(coeffs[inf['nT']:])
    def lift(self, w, rows):
        inf = self.info[w]; out = []
        for r_ in rows:
            v = vector(QQ, 64)
            for c, val in zip(inf['comp'], r_): v[c] = val
            out.append(v)
        return out
    def full_U(self, Usub):
        rows = list(self.slices) + [v for w, M in Usub.items() for v in self.lift(w, M.rows())]
        return matrix(QQ, rows).row_space().basis_matrix()
def allowed(pr, w, Usub):
    a = len(pr.info[w]['comp']); blocks = []
    for (w1, w2), Ms in pr.maps.items():
        if w1 != w: continue
        U2 = Usub.get(w2); n2 = len(pr.info[w2]['comp'])
        Ann = (U2.right_kernel_matrix().transpose() if U2 is not None and U2.nrows() else identity_matrix(QQ, n2))
        for M in Ms: blocks.append(M * Ann)
    if not blocks: return identity_matrix(QQ, a)
    big = block_matrix([blocks], subdivide=False)
    return big.left_kernel_matrix()
def enumerate_stable(pr, k, rng_seed=1, special=None):
    """All Borel-stable U' (dim k) top-down; continuous choices get a random member (or special(...) hook). Returns list of (Usub, path)."""
    set_random_seed(rng_seed); out = []; W = pr.weights
    def dfs(n, Usub, budget, path):
        if budget == 0: out.append((dict(Usub), tuple(path))); return
        if n == len(W): return
        w = W[n]; A = allowed(pr, w, Usub); a = A.nrows()
        for d in range(min(a, budget), -1, -1):
            if d == 0: dfs(n + 1, Usub, budget, path); continue
            if d == a: Usub[w] = A; dfs(n + 1, Usub, budget - d, path + [(n, d, a, 'full')]); del Usub[w]; continue
            choices = special(n, d, A) if special else [random_matrix(QQ, d, a, num_bound=50, den_bound=7) * A]
            for C in choices:
                Usub[w] = C.row_space().basis_matrix(); dfs(n + 1, Usub, budget - d, path + [(n, d, a, 'fam')]); del Usub[w]
    dfs(0, {}, k, []); return out
def t210(U):                       # dim [(A_s (x) U) cap (S^2 A_s (x) A_t)]
    r = U.nrows(); rows = []
    for l in range(8):
        for u in U.rows():
            v = vector(QQ, 224); n = 0
            for i, l2 in itertools.combinations(range(8), 2):
                for j in range(8):
                    val = (u[8 * l2 + j] if l == i else 0) - (u[8 * i + j] if l == l2 else 0); v[n] = val; n += 1
            rows.append(v)
    return 8 * r - matrix(QQ, rows).rank()
def t120(U):                       # dim [(U (x) A_t) cap (A_s (x) S^2 A_t)]
    r = U.nrows(); rows = []
    for m in range(8):
        for u in U.rows():
            v = vector(QQ, 224); n = 0
            for i in range(8):
                for j, m2 in itertools.combinations(range(8), 2):
                    val = (u[8 * i + m2] if m == j else 0) - (u[8 * i + j] if m == m2 else 0); v[n] = val; n += 1
            rows.append(v)
    return 8 * r - matrix(QQ, rows).rank()
