# x7_engine.sage -- complete, exact enumeration of the Borel-stable subspaces U' of dimension k = r - 7 in a pair module, with parameters,
#   and the exact locus where the two prolongation tests (210) and (120) pass.
#
# Why parameters. Where a weight space has multiplicity > 1 the Borel-stable subspaces come in continuous families. They are handled
# exactly: every family is parametrised by Schubert cells of Grassmannians (affine coordinates p0, p1, ...), and every statement that
# depends on the parameters ("this matrix has rank <= b", "this vector lies in that space") is decided by Gaussian elimination with
# case distinctions: at a pivot e that is not a constant the parameter set is split into {e != 0} and {e = 0}. A parameter set
# ("region") is given by polynomial equations and inequations; empty regions are discarded with a Groebner basis computation
# (Rabinowitsch trick), so the surviving pieces cover every point over the algebraic closure of Q exactly once.
#
# (library; the driver is x7_run.sage)
load('x7_lib.sage')
import time, itertools
NPAR = 10
R = PolynomialRing(QQ, ['p%d' % i for i in range(NPAR)] + ['yy'], order='degrevlex'); PV = R.gens()[:NPAR]; YY = R.gens()[NPAR]
STATS = dict(splits=0, empties=0)
class Region:
    """{ points where all of gb vanish and none of neq vanishes }"""
    def __init__(self, gb=(), neq=()): self.gb = list(gb); self.neq = list(neq)
    def red(self, f):
        f = R(f); return f.reduce(self.gb) if self.gb and f != 0 else f
    def is_empty(self):
        if any(self.red(h) == 0 for h in self.neq): return True
        if not self.gb: return False
        if R(1) in self.gb: return True
        if not self.neq: return False
        return R.ideal(self.gb + [1 - YY * prod(self.neq)]).groebner_basis() == [R(1)]
    def zero(self, f):
        gb = list(R.ideal(self.gb + [f]).groebner_basis()); return Region(gb, [h for h in self.neq])
    def nonzero(self, f):
        return Region(self.gb, self.neq + [f]) if f not in self.neq else Region(self.gb, self.neq)
    def __repr__(self): return 'eqs %s, neqs %s' % (self.gb, self.neq)
def is_const(f): return R(f).is_constant()
def pick(entries):
    """entries: list of (position, polynomial), all nonzero. Constants first, then fewest terms, then lowest degree."""
    return min(entries, key=lambda t: (0 if is_const(t[1]) else 1, len(t[1].monomials()), t[1].degree()))
def kernel_cases(B, region):
    """B: a x c matrix over R. Yields (region', K) where the regions partition `region` and the rows of K (kappa x a, over R) are a
    basis of { v : v B = 0 } at every point of region'."""
    a = B.nrows()
    B = B.apply_map(region.red)
    nz = [((i, j), B[i, j]) for i in range(a) for j in range(B.ncols()) if B[i, j] != 0]
    if not nz: yield region, identity_matrix(R, a); return
    (i, j), e = pick(nz)
    def pivot(reg):
        rows = [x for x in range(a) if x != i]; cols = [c for c in range(B.ncols()) if c != j]
        B2 = matrix(R, len(rows), len(cols), [[e * B[x, c] - B[x, j] * B[i, c] for c in cols] for x in rows]) if rows else matrix(R, 0, len(cols))
        if not rows: yield reg, matrix(R, 0, a); return
        for reg2, K2 in kernel_cases(B2, reg):
            K = matrix(R, K2.nrows(), a)
            for n in range(K2.nrows()):
                for pos, x in enumerate(rows): K[n, x] = e * K2[n, pos]
                K[n, i] = -sum(K2[n, pos] * B[x, j] for pos, x in enumerate(rows))
            yield reg2, K
    if is_const(e): yield from pivot(region); return
    STATS['splits'] += 1
    ra = region.nonzero(e)
    if not ra.is_empty(): yield from pivot(ra)
    else: STATS['empties'] += 1
    rb = region.zero(e)
    if not rb.is_empty(): yield from kernel_cases(B, rb)
    else: STATS['empties'] += 1
def rank_le(L, region, bound):
    """yields regions (a partition of the part of `region`) on which rank(L) <= bound"""
    if bound < 0: return
    L = L.apply_map(region.red)
    rows = [i for i in range(L.nrows()) if any(L[i, j] != 0 for j in range(L.ncols()))]
    cols = [j for j in range(L.ncols()) if any(L[i, j] != 0 for i in rows)]
    if min(len(rows), len(cols)) <= bound: yield region; return
    (i, j), e = pick([((x, c), L[x, c]) for x in rows for c in cols if L[x, c] != 0])
    r2 = [x for x in rows if x != i]; c2 = [c for c in cols if c != j]
    L2 = matrix(R, len(r2), len(c2), [[e * L[x, c] - L[x, j] * L[i, c] for c in c2] for x in r2])
    if is_const(e): yield from rank_le(L2, region, bound - 1); return
    STATS['splits'] += 1
    ra = region.nonzero(e)
    if not ra.is_empty(): yield from rank_le(L2, ra, bound - 1)
    rb = region.zero(e)
    if not rb.is_empty(): yield from rank_le(L, rb, bound)
def schubert_cells(d, kap, nxt):
    """the Schubert cells of Gr(d, kap): d x kap matrices in reduced echelon form, free entries = new parameters starting at index nxt"""
    for piv in itertools.combinations(range(kap), d):
        Cm = matrix(R, d, kap); n = nxt
        for row, pc in enumerate(piv):
            Cm[row, pc] = 1
            for c in range(pc + 1, kap):
                if c not in piv: Cm[row, c] = PV[n]; n += 1
        yield Cm, n
def minors_conditions(pr, w, Usub):
    """matrix B over R with: v B = 0  <=>  every raising image of v lies in the components already chosen"""
    a = len(pr.info[w]['comp']); cols = []
    for (w1, w2), Ms in pr.maps.items():
        if w1 != w: continue
        U2 = Usub.get(w2); n2 = len(pr.info[w2]['comp']); d2 = U2.nrows() if U2 is not None else 0
        if d2 == n2: continue
        for M in Ms:
            M = M.change_ring(R)
            if d2 == 0:
                for c in range(n2): cols.append([M[i, c] for i in range(a)])
            else:
                for J in itertools.combinations(range(n2), d2 + 1):
                    cof = [(-1) ** pos * U2.matrix_from_columns([x for x in J if x != c]).det() for pos, c in enumerate(J)]
                    cols.append([sum(M[i, c] * cof[pos] for pos, c in enumerate(J)) for i in range(a)])
    return matrix(R, cols).transpose() if cols else matrix(R, a, 0)
def leaves(pr, k):
    """all Borel-stable U' of dimension k: yields (Usub, region, nparams, path)"""
    W = pr.weights
    def dfs(n, Usub, budget, region, nxt, path):
        if budget == 0: yield dict(Usub), region, nxt, tuple(path); return
        if n == len(W): return
        w = W[n]; B = minors_conditions(pr, w, Usub)
        for reg, Kb in kernel_cases(B, region):
            kap = Kb.nrows()
            for d in range(min(kap, budget), -1, -1):
                if d == 0: yield from dfs(n + 1, Usub, budget, reg, nxt, path); continue
                for Cm, nxt2 in schubert_cells(d, kap, nxt):
                    Usub[w] = (Cm * Kb).apply_map(reg.red); yield from dfs(n + 1, Usub, budget - d, reg, nxt2, path + [(n, d, kap)]); del Usub[w]
    yield from dfs(0, {}, k, Region(), 0, [])
def lift_rows(pr, Usub):
    out = []
    for w, M in Usub.items():
        comp = pr.info[w]['comp']
        for row in M.rows():
            v = [R(0)] * (N * N)
            for c, val in zip(comp, row): v[c] = val
            out.append(v)
    return out
def skew_rows(vecs, kind):
    """rows of the map  U (x) A -> Lambda^2 A (x) A'  (kind 210: the two A_s slots; kind 120: the two A_t slots)"""
    rows = []
    for l in range(N):
        for u in vecs:
            v = []
            if kind == 210:
                for i, l2 in PAIRS2:
                    for j in range(N): v.append((u[N * l2 + j] if l == i else 0) - (u[N * i + j] if l == l2 else 0))
            else:
                for i in range(N):
                    for j, m2 in PAIRS2: v.append((u[N * i + m2] if l == j else 0) - (u[N * i + j] if l == m2 else 0))
            rows.append(v)
    return rows
def test_regions(pr, Usub, region, r, kind):
    """regions (partition of part of `region`) where the prolongation dimension is >= r"""
    vecs = [[R(x) for x in s] for s in pr.slices] + lift_rows(pr, Usub)
    const = [v for v in vecs if all(is_const(x) for x in v)]; par = [v for v in vecs if not all(is_const(x) for x in v)]
    Cm = matrix(QQ, skew_rows(const, kind)).echelon_form(); piv = Cm.pivots(); rho = len(piv)
    bound = (N - 1) * r - rho                                        # need rank of the whole matrix <= (N - 1) r
    if not par:
        if bound >= 0: yield region
        return
    Lrows = []
    for row in skew_rows(par, kind):
        row = list(row)
        for pr_, pc in enumerate(piv):
            c = row[pc]
            if c != 0:
                for x in range(len(row)): row[x] -= c * Cm[pr_, x]
        Lrows.append([row[x] for x in range(len(row)) if x not in piv])
    yield from rank_le(matrix(R, Lrows), region, bound)
