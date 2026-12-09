# Machine check of the hand proof of the forcing lemma (FORCING.md).  Every claim of the hand proof is recomputed here:
#  1. the raising operators E1, E2 used by hand agree with the library's root vectors;
#  2. the 14 families of the hand classification (with their parameters) consist of B-stable U' of dimension 6 containing
#     t(x)t and not x1(x)t; over F_11 and F_13 they give exactly the Borel-stable U' of that kind found by brute force;
#  3. for each family, the (210) prolongation weight by weight: the generic profile, and every special parameter value (or
#     curve) where some weight jumps, found from the minors and then computed exactly; compared with the hand table.
# usage: run_sage.sh x7_forcing_check.sage
import os, itertools
from collections import defaultdict, Counter
load('x7_lib.sage')
pr = Pair(0, 1)
names = ['z', 'x1', 'x2', 'x3', 'y1', 'y2', 'y3']
G = {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (-2, -1), 4: (-1, 0), 5: (-1, -1), 6: (2, 1)}
NN = N * N
Z, X1, X2, X3, Y1, Y2, T = range(7)
set_random_seed(20261207)

# ---------- 1. raising operators -------------------------------------------------------------------------------------------
E1h = {X2: [(T, 1)], Z: [(X1, 1)], Y1: [(Z, 1)], X3: [(Y2, -1)]}
E2h = {X1: [(X2, 1)], Y2: [(Y1, -1)]}
def mat_of(Eh):
    M = matrix(QQ, N, N)
    for q_, lst in Eh.items():
        for p_, c in lst: M[p_, q_] = c
    return M
ok = {}
for d, Ms in POS:
    Xm = Ms[0]; ents = [(p_, q_) for p_ in range(N) for q_ in range(N) if Xm[p_, q_]]
    p_, q_ = ents[0]; gw = (G[p_][0] - G[q_][0], G[p_][1] - G[q_][1])
    for key, Eh in (((1, 0), E1h), ((0, 1), E2h)):
        if gw == key:
            Mh = mat_of(Eh); c = Xm[p_, q_] / Mh[p_, q_]; ok[key] = (Xm == c * Mh)
print('1. hand raising operators equal the library root vectors (up to scale):', ok)
assert ok == {(1, 0): True, (0, 1): True}

# ---------- vectors of V (x) V ---------------------------------------------------------------------------------------------
def V2(R, terms):
    v = vector(R, NN)
    for c, (i, j) in terms: v[N * i + j] += c
    return v
def raise_(Eh, v):
    R = v.base_ring(); out = vector(R, NN)
    for n in range(NN):
        if v[n] == 0: continue
        i, j = n // N, n % N
        for p_, c in Eh.get(i, []): out[N * p_ + j] += c * v[n]
        for p_, c in Eh.get(j, []): out[N * i + p_] += c * v[n]
    return out
def named(R):
    e = lambda i, j: V2(R, [(1, (i, j))])
    D = dict(tt=e(T, T), A=e(T, X2), Ab=e(X2, T), Q=e(X2, X2), B=e(X1, T), Bb=e(T, X1),
             p=e(X1, X2), q=e(X2, X1), r=e(T, Z), s=e(Z, T), a=e(X2, Z), b=e(Z, X2), c=e(T, Y1), d=e(Y1, T),
             P=e(X1, X1), F=e(X2, Y1), Fb=e(Y1, X2), k=e(X1, Z), kb=e(Z, X1), m=e(T, Y2), mb=e(Y2, T))
    D['g'] = e(Z, Z) - 2 * e(Y1, X1) - 2 * e(Y2, X2) - 2 * e(T, X3)
    return D

# ---------- 2. the families of the hand classification ---------------------------------------------------------------------
# each returns the 6 vectors of U' (representatives in V (x) V); parameters are elements of R
def fam(n, R, lam=None, mu=None, chart=1, wexplicit=None):
    v = named(R); half = R(1) / 2
    if wexplicit is not None:   # family 14 with W21 spanned by an explicit vector a0 p + a1 q + a2 r
        a0, a1, a2 = wexplicit
        return [v['tt'], v['A'], v['Ab'], v['Q'], v['Bb'] + lam * v['B'], a0 * v['p'] + a1 * v['q'] + a2 * v['r']]
    w = lambda l: l * v['p'] - l * v['q'] + (1 + l) * v['r']                          # E1^-1(l31) cap ker E2 in M_21
    u = lambda l: -l * half * v['a'] + l * half * v['b'] + (1 + l) * v['c']           # E1^-1(w_l) in M_11
    vv = lambda l: l * half * (v['kb'] - v['k']) - (1 + l) * v['m']                   # E2^-1(u_l) cap ker E1 in M_10
    e1inv = lambda al, be, ga: (be + al * half) * v['a'] + al * half * v['b'] + (ga - be - al) * v['c']
    def plane1():   # a line of {alpha = beta + gamma}
        return ((1 + mu) * v['p'] + v['q'] + mu * v['r'], (1 + mu, 1, mu)) if chart == 1 else (v['p'] + v['r'], (1, 0, 1))
    if n == 1: return [v['tt'], v['A'] + lam * v['Ab'], v['Bb'] + lam * v['B'], w(lam), u(lam), v['g']]
    if n == 2: return [v['tt'], v['A'] + lam * v['Ab'], v['Bb'] + lam * v['B'], w(lam), u(lam), vv(lam)]
    if n == 3: return [v['tt'], v['A'] - v['Ab'], v['Bb'] - v['B'], w(R(-1)), u(R(-1)), v['F'] - v['Fb']]
    if n == 4: return [v['tt'], v['A'] + v['Ab'], v['Q'], v['q'] - v['r'], v['a'] - 2 * v['c'], v['g']]
    if n == 5: return [v['tt'], v['A'] + v['Ab'], v['Q'], v['Bb'] + v['B'], plane1()[0], v['g']]
    if n == 6: return [v['tt'], v['A'] + v['Ab'], v['Q'], v['Bb'] + v['B'], v['p'] + v['q'], v['P']]
    if n == 7:
        wv, (al, be, ga) = plane1(); return [v['tt'], v['A'] + v['Ab'], v['Q'], v['Bb'] + v['B'], wv, e1inv(al, be, ga)]
    if n == 8: return [v['tt'], v['A'] + v['Ab'], v['Q'], v['Bb'] + v['B'], v['p'] + v['q'], v['p'] + v['r']]
    if n == 9: return [v['tt'], v['A'], v['Ab'], v['Bb'] + lam * v['B'], w(lam), v['g']]
    if n == 10: return [v['tt'], v['A'], v['Ab'], v['Bb'] + lam * v['B'], w(lam), u(lam)]
    if n == 11: return [v['tt'], v['A'], v['Ab'], v['Q'], v['q'] - v['r'], v['g']]
    if n == 12: return [v['tt'], v['A'], v['Ab'], v['Q'], v['q'] - v['r'], v['a'] - 2 * v['c']]
    if n == 13: return [v['tt'], v['A'], v['Ab'], v['Q'], v['Bb'] + lam * v['B'], v['g']]
    if n == 14:   # a line of {alpha = lam (beta + gamma)}
        wv = lam * (1 + mu) * v['p'] + v['q'] + mu * v['r'] if chart == 1 else lam * v['p'] + v['r']
        return [v['tt'], v['A'], v['Ab'], v['Q'], v['Bb'] + lam * v['B'], wv]
# parameters of each family: (uses lam, uses mu with two charts)
PARAMS = {1: (1, 0), 2: (1, 0), 3: (0, 0), 4: (0, 0), 5: (0, 1), 6: (0, 0), 7: (0, 1), 8: (0, 0), 9: (1, 0), 10: (1, 0),
          11: (0, 0), 12: (0, 0), 13: (1, 0), 14: (1, 1)}
def members(n, R, lamv=None, muv=None):
    """all charts of family n over the ring R, with lam/mu given (or None if unused)"""
    hl, hm = PARAMS[n]
    if not hm: return [fam(n, R, lam=lamv)]
    return [fam(n, R, lam=lamv, mu=muv, chart=1), fam(n, R, lam=lamv, chart=0)]

def span_check(Uvecs):
    K = Uvecs[0].base_ring()
    if not K.is_field(): K = K.fraction_field()
    S = [vector(K, s) for s in pr.slices]; Um = matrix(K, S + [vector(K, x) for x in Uvecs]); rk = Um.rank()
    stable = all(matrix(K, Um.rows() + [raise_(Eh, vector(K, x))]).rank() == rk for x in Uvecs for Eh in (E1h, E2h))
    nv = named(K); has = lambda x: matrix(K, Um.rows() + [nv[x]]).rank() == rk
    return rk, stable, has('tt'), has('B')

# ---------- the (210) prolongation weight by weight -------------------------------------------------------------------------
def wt_of(u):
    ws = {(G[n // N][0] + G[n % N][0], G[n // N][1] + G[n % N][1]) for n in range(NN) if u[n] != 0}
    assert len(ws) == 1, ws; return ws.pop()
def skew_row(l, u):
    row = []
    for i, l2 in PAIRS2:
        for j in range(N): row.append((u[N * l2 + j] if l == i else 0) - (u[N * i + j] if l == l2 else 0))
    return row
def groups(Uvecs, R):
    basis = [vector(R, s) for s in pr.slices] + [vector(R, x) for x in Uvecs]
    gr = defaultdict(list)
    for l in range(N):
        for u in basis:
            wu = wt_of(u); gr[(G[l][0] + wu[0], G[l][1] + wu[1])].append(skew_row(l, u))
    return {mu: matrix(R, rows) for mu, rows in gr.items()}
def profile(Uvecs):
    R = Uvecs[0].base_ring(); K = R if R.is_field() else R.fraction_field(); prof = {}
    for mu, M in groups(Uvecs, R).items():
        dd = M.nrows() - M.change_ring(K).rank()
        if dd: prof[mu] = dd
    return prof
def fmt(prof):
    return '%2d: ' % sum(prof.values()) + ' '.join('(%d,%d):%d' % (m[0], m[1], d) for m, d in sorted(prof.items(), key=lambda t: (-(t[0][0] + t[0][1]), t[0])))
def drop_poly(M):
    """a polynomial vanishing wherever the rank of M (over the polynomial ring R) drops below its generic rank"""
    R = M.base_ring(); K = R.fraction_field(); rho = M.change_ring(K).rank()
    if rho == 0: return R(1)
    cols = [j for j in range(M.ncols()) if M.column(j) != 0]; M = M.matrix_from_columns(cols)
    h = R(0)
    for _ in range(5):
        L = random_matrix(ZZ, rho, M.nrows(), x=-4, y=5).change_ring(R); C = random_matrix(ZZ, M.ncols(), rho, x=-4, y=5).change_ring(R)
        h = gcd(h, (L * M * C).det())
    return h

# ---------- 3. run the families --------------------------------------------------------------------------------------------
EXPECTED = {   # the hand table (FORCING.md): generic profile, and the special loci with their profiles
    1: ({(6,3):1, (5,3):1, (5,2):1, (4,2):1, (3,2):1}, {'lam=0': {(6,3):1, (5,3):1, (5,2):1, (4,2):2, (3,2):2, (3,1):1, (2,1):1}}),
    2: ({(6,3):1, (5,3):1, (5,2):1, (4,2):1, (3,2):1, (3,1):1}, {'lam=0': {(6,3):1, (5,3):1, (5,2):1, (4,2):2, (3,2):2, (3,1):2, (2,1):1}}),
    3: ({(6,3):1, (5,3):1, (5,2):1, (4,2):1, (3,2):1}, {}),
    4: ({(6,3):1, (5,3):1, (4,3):1, (3,3):1, (3,2):2}, {}),
    5: ({(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):1}, {'w=p+q': {(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):2, (3,1):1}}),
    6: ({(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):2, (4,1):1, (3,1):2, (3,0):1}, {}),
    7: ({(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):2}, {'w=p+q': {(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):2, (3,1):1},
                                                                         'w=p+r': {(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):1, (3,2):2, (2,2):1}}),
    8: ({(6,3):1, (5,3):1, (5,2):1, (4,3):1, (3,3):1, (4,2):2, (3,2):2, (3,1):1}, {}),
    9: ({(6,3):1, (5,3):2, (5,2):1, (4,3):1, (4,2):2, (3,2):1}, {'lam=0': {(6,3):1, (5,3):2, (5,2):1, (4,3):1, (4,2):2, (3,2):1, (3,1):1, (2,1):1}}),
    10: ({(6,3):1, (5,3):2, (5,2):1, (4,3):1, (4,2):2, (3,2):2}, {'lam=0': {(6,3):1, (5,3):2, (5,2):1, (4,3):1, (4,2):2, (3,2):2, (3,1):1}}),
    11: ({(6,3):1, (5,3):2, (4,3):2, (3,3):1, (4,2):1, (3,2):2}, {}),
    12: ({(6,3):1, (5,3):2, (4,3):2, (3,3):1, (4,2):1, (3,2):3, (2,2):1}, {}),
    13: ({(6,3):1, (5,3):2, (5,2):1, (4,3):2, (3,3):1, (4,2):1, (3,2):1}, {}),
    14: ({(6,3):1, (5,3):2, (5,2):1, (4,3):2, (3,3):1, (4,2):2, (3,2):2}, {'w=L_lam': {(6,3):1, (5,3):2, (5,2):1, (4,3):2, (3,3):1, (4,2):2, (3,2):2, (3,1):1}}),
}
print('\n3. the (210) prolongation of each family, weight by weight')
Rl = PolynomialRing(QQ, 'lam'); lam = Rl.gen()
Rm = PolynomialRing(QQ, 'mu'); mu1 = Rm.gen()
Rlm = PolynomialRing(QQ, ['lam', 'mu']); lam2, mu2 = Rlm.gens()
best = 0; mism = []
def special_points_univariate(build, R):
    """build(x) -> U' vectors for x in an extension of QQ; R = QQ[x]; returns list of (label, profile) at every root where a weight jumps"""
    gens = build(R.gen()); polys = [drop_poly(M) for M in groups(gens, R).values()]
    cands = set()
    for h in polys:
        if h != 0 and h.degree() > 0:
            for f, _ in h.factor(): cands.add(f.monic())
    out = []
    for f in sorted(cands, key=str):
        if f.degree() == 1: x0 = -f[0]; out.append(('%s=%s' % (R.variable_name(), x0), profile(build(QQ(x0)))))
        else:
            Kf = NumberField(f, 'th'); out.append(('%s root of %s' % (R.variable_name(), f), profile(build(Kf.gen()))))
    return out
for n in range(1, 15):
    hl, hm = PARAMS[n]
    print('\nfamily %d' % n)
    found = []
    if not hl and not hm:
        U = fam(n, QQ); rk, st, htt, hB = span_check(U); gen = profile(U)
        print('   dim U = %d, B-stable %s, t(x)t in U %s, x1(x)t in U %s' % (rk, st, htt, hB)); print('   profile', fmt(gen))
    elif hl and not hm:
        U = fam(n, Rl, lam=lam); rk, st, htt, hB = span_check(U); gen = profile(U)
        print('   over Q(lam): dim U = %d, B-stable %s, t(x)t in U %s, x1(x)t in U %s' % (rk, st, htt, hB)); print('   generic profile', fmt(gen))
        found = special_points_univariate(lambda x: fam(n, x.parent(), lam=x), Rl)
    elif hm and not hl:   # families 5, 7: chart 1 (parameter mu), chart 0 (one point)
        U = fam(n, Rm, mu=mu1, chart=1); rk, st, htt, hB = span_check(U); gen = profile(U)
        print('   chart beta=1 over Q(mu): dim U = %d, B-stable %s, t(x)t %s, x1(x)t %s' % (rk, st, htt, hB)); print('   generic profile', fmt(gen))
        for lab, prof in special_points_univariate(lambda x: fam(n, x.parent(), mu=x, chart=1), Rm):
            found.append(('w=p+q' if lab == 'mu=0' else lab, prof))
        U0 = fam(n, QQ, chart=0); rk, st, htt, hB = span_check(U0); p0 = profile(U0)
        print('   chart beta=0 (w = p + r): dim U = %d, B-stable %s, t(x)t %s, x1(x)t %s' % (rk, st, htt, hB))
        if p0 != gen: found.append(('w=p+r', p0))
    else:                 # family 14: chart 1 over Q(lam, mu), chart 0 over Q(lam)
        U = fam(n, Rlm, lam=lam2, mu=mu2, chart=1); rk, st, htt, hB = span_check(U); gen = profile(U)
        print('   chart beta=1 over Q(lam, mu): dim U = %d, B-stable %s, t(x)t %s, x1(x)t %s' % (rk, st, htt, hB)); print('   generic profile', fmt(gen))
        curves = set()
        for M in groups(U, Rlm).values():
            h = drop_poly(M)
            if h != 0 and h.total_degree() > 0:
                for f, _ in h.factor(): curves.add(f)
        phi = Rlm.hom([Rl.gen(), Rl(0)], Rl); psi = Rlm.hom([Rm(0), Rm.gen()], Rm)
        for f in curves:
            print('   jump curve:', f)
            if f.degree(mu2) == 1:     # mu = -f0/f1 on the curve (f0, f1 polynomials in lam): a family over Q(lam)
                f1 = f.coefficient({mu2: 1}); f0 = f - f1 * mu2
                Fl = Rl.fraction_field(); muv = -Fl(phi(f0)) / Fl(phi(f1))
                Uc = fam(n, Fl, lam=Fl(lam), mu=muv, chart=1); pc = profile(Uc)
                print('      on the curve (generic point):', fmt(pc)); found.append(('w=L_lam', pc))
                # special points along the curve: w = lam(1+mu) p + q + mu r with mu = -f0/f1, times f1 (polynomial in lam)
                P0, P1 = phi(f0), phi(f1)
                wpol = lambda x: (x * (P1(x) - P0(x)), P1(x), -P0(x))
                for lab, prof in special_points_univariate(lambda x: fam(n, x.parent(), lam=x, wexplicit=wpol(x)), Rl):
                    if prof != pc: found.append(('on curve, ' + lab, prof))
            elif f.degree(mu2) == 0:   # a line lam = lam0: a family over Q(mu)
                for g_, _ in phi(f).factor():
                    if g_.degree() != 1: print('      (irrational lam not followed)'); continue
                    l0 = -g_[0] / g_[1]
                    Ul = fam(n, Rm, lam=Rm(l0), mu=mu1, chart=1); pl = profile(Ul)
                    print('      on lam = %s (generic mu):' % l0, fmt(pl)); found.append(('lam=%s' % l0, pl))
                    for lab, prof in special_points_univariate(lambda x: fam(n, x.parent(), lam=x.parent()(l0), mu=x, chart=1), Rm):
                        if prof != pl: found.append(('lam=%s, %s' % (l0, lab), prof))
            else: print('      (curve not linear in mu: not followed)')
        U0 = fam(n, Rl, lam=lam, chart=0); rk, st, htt, hB = span_check(U0); p0 = profile(U0)
        print('   chart beta=0 over Q(lam): dim U = %d, B-stable %s, t(x)t %s, x1(x)t %s; profile %s' % (rk, st, htt, hB, fmt(p0)))
        for lab, prof in special_points_univariate(lambda x: fam(n, x.parent(), lam=x, chart=0), Rl):
            found.append(('chart0 ' + lab, prof))
    for lab, prof in found: print('   special %-28s profile %s' % (lab, fmt(prof)))
    allp = [gen] + [pf for _, pf in found]; best = max(best, max(sum(pf.values()) for pf in allp))
    eg, es = EXPECTED[n]
    if gen != eg: mism.append((n, 'generic', gen, eg))
    for lab, prof in found:
        if prof == gen: continue
        if not any(prof == ep for ep in es.values()): mism.append((n, lab, prof))
    for lab, ep in es.items():
        if not any(prof == ep for _, prof in found): mism.append((n, 'expected special not found', lab))
print('\nlargest t210 over all families and all special loci: %d' % best)
print('mismatches with the hand table:', mism if mism else 'none')

# ---------- 2b. the classification over F_p ---------------------------------------------------------------------------------
print('\n2. classification over F_p: the 14 families versus brute force')
W = pr.weights; mult = {w: len(pr.info[w]['comp']) for w in W}
for p in (11, 13):
    F = GF(p)
    def canon(rows):
        M = matrix(F, rows).echelon_form(); M = M.matrix_from_rows(range(M.rank())); M.set_immutable(); return M
    Sp = [vector(F, s) for s in pr.slices]
    fams = {}; percount = Counter()
    for n in range(1, 15):
        hl, hm = PARAMS[n]
        lams = list(F) if hl else [None]
        for lv in lams:
            mus = list(F) if hm else [None]
            outs = []
            if hm:
                for mv in mus: outs.append(fam(n, F, lam=lv, mu=mv, chart=1))
                outs.append(fam(n, F, lam=lv, chart=0))
            else: outs.append(fam(n, F, lam=lv))
            for Uv in outs:
                key = canon(Sp + Uv)
                if key.nrows() != 13: print('   family %d degenerate at lam=%s' % (n, lv)); continue
                fams.setdefault(key, set()).add(n); percount[n] += 1
    maps = {key: [M.change_ring(F) for M in Ms] for key, Ms in pr.maps.items()}
    def allowed_p(w, Usub):
        a = mult[w]; blocks = []
        for (w1, w2), Ms in maps.items():
            if w1 != w: continue
            U2 = Usub.get(w2); n2 = mult[w2]
            Ann = U2.right_kernel_matrix().transpose() if U2 is not None and U2.nrows() else identity_matrix(F, n2)
            for M in Ms: blocks.append(M * Ann)
        if not blocks: return identity_matrix(F, a)
        return block_matrix([blocks], subdivide=False).left_kernel_matrix()
    def subspaces(dd, kap):
        for piv in itertools.combinations(range(kap), dd):
            free = [(row, c) for row, pc in enumerate(piv) for c in range(pc + 1, kap) if c not in piv]
            for vals in itertools.product(F, repeat=len(free)):
                Cm = matrix(F, dd, kap)
                for row, pc in enumerate(piv): Cm[row, pc] = 1
                for (row, c), val in zip(free, vals): Cm[row, c] = val
                yield Cm
    nv = named(F); brute = set()
    def dfs(i, Usub, budget):
        if budget == 0:
            rows = list(Sp)
            for w, M in Usub.items():
                for rw in M.rows():
                    vv = vector(F, NN)
                    for c, val in zip(pr.info[w]['comp'], rw): vv[c] = val
                    rows.append(vv)
            Um = matrix(F, rows); rk = Um.rank()
            if matrix(F, rows + [nv['tt']]).rank() == rk and matrix(F, rows + [nv['B']]).rank() > rk: brute.add(canon(rows))
            return
        if i == len(W): return
        w = W[i]; Aw = allowed_p(w, Usub); kap = Aw.nrows()
        for dd in range(min(kap, budget), -1, -1):
            if dd == 0: dfs(i + 1, Usub, budget); continue
            for Cm in subspaces(dd, kap):
                Usub[w] = Cm * Aw; dfs(i + 1, Usub, budget - dd); del Usub[w]
    dfs(0, {}, 6)
    fset = set(fams)
    print('   F_%d: brute force %d subspaces (t(x)t in, x1(x)t out); families give %d distinct, members per family %s; overlaps %d'
          % (p, len(brute), len(fset), dict(sorted(percount.items())), sum(1 for k in fams if len(fams[k]) > 1)))
    print('   equal sets:', fset == brute, '  missing from families:', len(brute - fset), '  extra in families:', len(fset - brute))
