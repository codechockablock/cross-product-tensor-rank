# Lemma D, the one continuous case, exactly.  U' = base5 + one line of the 2-dimensional admissible space at the
# highest-short-root weight w0 = (-1,1,1,1), spanned by a0 = x1(x)x2 - x2(x)x1 and a1 = y3(x)z (comp coordinates).
# Lines: [1 : s] (s in Qbar) and [0 : 1].  Each test matrix is a pencil M0 + s*M1 over Q.  We split off the rows
# without s, project the s-rows modulo their row space, and read the values of s where the rank drops from the
# elementary divisors of the small projected pencil over Q[s].  Every root found is then checked exactly in its
# number field, so the list of special lines is complete and each value printed is exact.
import os, itertools
load('x7_lib.sage')
pr = Pair(0, 1)
names = ['z', 'x1', 'x2', 'x3', 'y1', 'y2', 'y3']
order = sorted(pr.weights, key=lambda w: -(vector(QQ, w) * ELL))
top = order[:6]
mults = {w: len(pr.info[w]['comp']) for w in pr.weights}
cname = lambda c: names[c // N] + '(x)' + names[c % N]
B5 = {w: identity_matrix(QQ, mults[w]) for w in top
      if mults[w] <= 2 and [cname(c) for c in pr.info[w]['comp']] != ['x2(x)x2']}
w0 = (-1, 1, 1, 1)
A = allowed(pr, w0, B5)
print('base5:', sorted(cname(c) for w in B5 for c in pr.info[w]['comp']))
print('admissible basis at', w0, ':', [' + '.join('%s*%s' % (v, cname(c)) for c, v in zip(pr.info[w0]['comp'], rw) if v) for rw in A.rows()])
R = PolynomialRing(QQ, 's'); s = R.gen()

def lift(ww, rw, K):
    v = vector(K, N * N)
    for c, val in zip(pr.info[ww]['comp'], rw): v[c] = val
    return v

def build(coords, K):
    rows = [vector(K, v) for v in pr.slices]
    for ww, M in B5.items():
        for rw in M.rows(): rows.append(lift(ww, rw, K))
    rows.append(lift(w0, vector(K, coords) * A.change_ring(K), K))
    return rows

def test_rows(U, which):
    rows = []
    for l in range(N):
        for u in U:
            v = [0] * (len(PAIRS2) * N); n = 0
            if which == 210:
                for i, l2 in PAIRS2:
                    for j in range(N):
                        v[n] = (u[N * l2 + j] if l == i else 0) - (u[N * i + j] if l == l2 else 0); n += 1
            else:
                for i in range(N):
                    for j, m2 in PAIRS2:
                        v[n] = (u[N * i + m2] if l == j else 0) - (u[N * i + j] if l == m2 else 0); n += 1
            rows.append(v)
    return rows

def test_value(U, which, K):
    return N * len(U) - matrix(K, test_rows(U, which)).rank()

def analyse(which):
    U = build([R(1), s], R)
    M = matrix(R, test_rows(U, which))
    M0 = M.apply_map(lambda f: R(f)[0]).change_ring(QQ)
    M1 = M.apply_map(lambda f: R(f)[1]).change_ring(QQ)
    assert M == M0.change_ring(R) + s * M1.change_ring(R)
    srows = [i for i in range(M.nrows()) if M1.row(i) != 0]
    frows = [i for i in range(M.nrows()) if M1.row(i) == 0]
    E = M0.matrix_from_rows(frows).echelon_form(); piv = E.pivots(); E = E.matrix_from_rows(range(len(piv)))
    def red(v):
        v = copy(v)
        for k, p in enumerate(piv):
            if v[p]: v -= v[p] * E.row(k)
        return v
    P0 = matrix(QQ, [red(M0.row(i)) for i in srows]); P1 = matrix(QQ, [red(M1.row(i)) for i in srows])
    cols = [j for j in range(P0.ncols()) if P0.column(j) != 0 or P1.column(j) != 0]
    P = P0.matrix_from_columns(cols).change_ring(R) + s * P1.matrix_from_columns(cols).change_ring(R)
    rho = P.change_ring(R.fraction_field()).rank()
    generic = N * len(U) - len(piv) - rho
    try:
        ed = [d for d in P.elementary_divisors() if d != 0]
        last = ed[-1] if ed else R(1)
        how = 'elementary divisors'
    except Exception as e:
        # fallback: gcd of determinants of random rho x rho compressions (each contains the drop locus)
        how = 'random compressions (%s)' % type(e).__name__
        last = R(0)
        for _ in range(6):
            Lm = random_matrix(ZZ, rho, P.nrows(), x=-5, y=6).change_ring(R)
            Cm = random_matrix(ZZ, P.ncols(), rho, x=-5, y=6).change_ring(R)
            last = gcd(last, (Lm * P * Cm).det())
    print('\n(%d): fixed rows %d of rank %d, s-rows %d, projected pencil %d x %d of generic rank %d -> generic value %d'
          % (which, len(frows), len(piv), len(srows), P.nrows(), P.ncols(), rho, generic))
    print('   rank can drop only at roots of', last.factor() if last != 0 else 0, '(%s)' % how)
    return generic, last

res = {}
for which in (210, 120):
    res[which] = analyse(which)
# every candidate root, checked exactly, both tests at the same line
cands = set()
for which in (210, 120):
    f = res[which][1]
    if f.degree() > 0:
        for g, _ in f.factor(): cands.add(g.monic())
print('\nspecial values of s (both tests computed exactly at each):')
for g in sorted(cands, key=lambda g: (g.degree(), str(g))):
    if g.degree() == 1:
        K = QQ; r0 = -g[0]
    else:
        K = NumberField(g, 'a'); r0 = K.gen()
    U = build([K(1), K(r0)], K)
    print('   s root of %s: t210 = %d, t120 = %d' % (g, test_value(U, 210, K), test_value(U, 120, K)))
U = build([QQ(0), QQ(1)], QQ)
print('   line [0 : 1] (y3(x)z): t210 = %d, t120 = %d' % (test_value(U, 210, QQ), test_value(U, 120, QQ)))
print('generic line [1 : s]: t210 = %d, t120 = %d' % (res[210][0], res[120][0]))
