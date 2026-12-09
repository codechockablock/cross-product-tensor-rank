# Complete exact classification of Borel-stable pair pieces at r (k = r-8 = 7) with exact (210)/(120) verdicts.
# Node types: discrete; P^1 line family (last choice); P^2 line family (last choice, a=3); line family with budget left
# (completed exactly by one more line x at a later weight nu: either E x = 0 (l free) or l = span(E x)).
load('ex_famsolve.sage')
import time
r = int(sys.argv[1]); k = r - 8; PASSLIST = {}
def passes(U): return t210(U) >= r and t120(U) >= r
def P2_all_fail(res, trials=6):
    """Necessary condition for a member to pass: det(H L(p) G) = 0 for random H,G of size (rho+1). Common zeros of several
    such determinants in P^2 (commutative Groebner basis); empty => every member fails. Returns (all_fail, info)."""
    set_random_seed(20261129)        # fixed seed: the random compressions H, G below are reproducible
    R3 = PolynomialRing(QQ, 'p0,p1,p2'); p = R3.gens(); polys = {}
    for kind in (210, 120):
        base, Ls, rho = res[kind]
        if rho < 0: return True, '%d impossible' % kind
        if rho >= 8: polys[kind] = []; continue
        L = sum(pi * Li.change_ring(R3) for pi, Li in zip(p, Ls)); dets = []
        for _ in range(trials):
            H = random_matrix(ZZ, rho + 1, 8, x=-9, y=10); G = random_matrix(ZZ, L.ncols(), rho + 1, x=-9, y=10)
            dets.append((H.change_ring(R3) * L * G.change_ring(R3)).det())
        polys[kind] = dets
    I = R3.ideal(polys[210] + polys[120])
    if I.is_zero(): return False, 'no constraint'
    dimI = I.dimension()        # affine dimension of the cone; 0 => only the origin => empty in P^2
    return dimI == 0, 'cone dim %d' % dimI
for (s, t) in [(0, 1), (0, 2), (1, 2)]:
    t0 = time.time(); pr = Pair(s, t); W = pr.weights; tally = {'discrete': [0, 0], 'P1': [0, 0], 'P2': [0, 0], 'completed': [0, 0]}; cands = []
    def record(kind, ok, U=None, desc=''):
        tally[kind][0] += 1; tally[kind][1] += ok
        if ok: cands.append((kind, desc, U))
    def dfs(n, Usub, budget, path):
        if budget == 0:
            U = pr.full_U(Usub); fam = [x for x in path if x[3] == 'fam']
            if not fam: record('discrete', passes(U), U, str(path)); return
            return                                   # family members are handled at the family node itself
        if n == len(W): return
        w = W[n]; A = allowed(pr, w, Usub); a = A.nrows()
        for d in range(min(a, budget), -1, -1):
            if d == 0: dfs(n + 1, Usub, budget, path); continue
            if d == a: Usub[w] = A; dfs(n + 1, Usub, budget - d, path + [(n, d, a, 'full')]); del Usub[w]; continue
            assert d == 1, 'only line families expected'
            fixed = dict(Usub)
            if budget - d == 0:
                res = analyze_family(pr, fixed, w, A, r)
                if a == 2:
                    tp, ip, _, _, g = family_passes_P1(res); record('P1', tp or ip, None, 'node %d g=%s inf=%s' % (n, g, ip))
                else:
                    af, info = P2_all_fail(res); record('P2', not af, None, 'node %d %s' % (n, info)); print('    P2 family at node %d: %s -> %s' % (n, info, 'ALL FAIL' if af else 'NOT EXCLUDED'), flush=True)
                continue
            # budget left = budget - 1 must be filled by later weights; exact completion (only budget-1 == 1 occurs here)
            assert budget - d == 1, 'deeper completions not implemented'
            for m in range(n + 1, len(W)):
                nu = W[m]
                # conditions on x in Q_nu from every target except w; E = map nu -> w
                blocks = []; Emaps = []
                for (w1, w2), Ms in pr.maps.items():
                    if w1 != nu: continue
                    if w2 == w: Emaps += Ms; continue
                    U2 = fixed.get(w2); n2 = len(pr.info[w2]['comp'])
                    Ann = (U2.right_kernel_matrix().transpose() if U2 is not None else identity_matrix(QQ, n2))
                    for M in Ms: blocks.append(M * Ann)
                q = len(pr.info[nu]['comp'])
                Cn = block_matrix([blocks], subdivide=False).left_kernel_matrix() if blocks else identity_matrix(QQ, q)
                if Cn.nrows() == 0: continue
                E = Emaps[0] if Emaps else zero_matrix(QQ, q, len(pr.info[w]['comp']))
                assert len(Emaps) <= 1
                K0 = (Cn * E).left_kernel_matrix() * Cn if (Cn * E) != 0 else Cn          # x in Cn with E x = 0
                # case (a): E x = 0, l free in P(A): x ranges over P(K0)
                if K0.nrows() == 1:
                    assert a == 2, 'l is free in a %d-dimensional allowed space; family_passes_P1 covers only P^1' % a
                    fx = dict(fixed); fx[nu] = K0; res = analyze_family(pr, fx, w, A, r)
                    tp, ip, _, _, g = family_passes_P1(res); record('completed', tp or ip, None, 'node %d, x at %d (Ex=0), l free: g=%s inf=%s' % (n, m, g, ip))
                elif K0.nrows() > 1: record('completed', True, None, 'node %d, x at %d: UNRESOLVED 2-param (dim K0=%d)' % (n, m, K0.nrows()))
                # case (b): E x != 0 and E x in span(A): l = span(E x)
                AnnA = A.right_kernel_matrix().transpose()
                Cp = (Cn * E * AnnA).left_kernel_matrix() * Cn if (Cn * E * AnnA) != 0 else Cn
                if Cp.nrows() > K0.nrows():                                  # some x in Cn with E x != 0, E x in span(A)
                    if Cp.nrows() == 1:
                        x = Cp; ell = (x * E).row_space().basis_matrix(); fx = dict(fixed); fx[w] = ell; fx[nu] = x
                        U = pr.full_U(fx); ok = passes(U); record('completed', ok, U, 'node %d, x at %d, l = Ex (isolated)' % (n, m))
                    else:
                        record('completed', True, None, 'node %d, x at %d: UNRESOLVED family l = Ex (dim Cp=%d, dim K0=%d)' % (n, m, Cp.nrows(), K0.nrows()))
    dfs(0, {}, k, [])
    print('pair (%d,%d) r=%d: %s  [kind: (count, passing)]  (%.0fs)' % (s, t, r, tally, time.time() - t0), flush=True)
    for kind, desc, U in cands: print('    PASSING/UNRESOLVED %s: %s' % (kind, desc), flush=True)
    PASSLIST[(s, t)] = [(kind, desc, U) for kind, desc, U in cands]
save(PASSLIST, 'ex_r%d_candidates.sobj' % r)
