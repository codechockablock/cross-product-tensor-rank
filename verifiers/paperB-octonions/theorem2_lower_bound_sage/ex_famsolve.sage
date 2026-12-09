# Exact passing locus of a one-line family over P^1 (a=2): t-chart via Smith form over QQ[t] + the point at infinity.
load('ex_fam.sage')
R1 = PolynomialRing(QQ, 't'); tt = R1.gen()
def locus_poly(Ls, rho):
    """polynomial whose roots are the t with rank(L0 + t L1) <= rho; 0 means 'all t'; 1 means 'none'."""
    if rho < 0: return R1(1)
    M = Ls[0] + tt * Ls[1]; D = M.smith_form()[0]
    inv = [D[i, i] for i in range(min(D.nrows(), D.ncols())) if D[i, i] != 0]
    if len(inv) <= rho: return R1(0)
    return inv[rho] / inv[rho].leading_coefficient()
def family_passes_P1(res):
    p210 = locus_poly(res[210][1], res[210][2]); p120 = locus_poly(res[120][1], res[120][2])
    g = gcd(p210, p120) if (p210 != 0 and p120 != 0) else (p210 if p120 == 0 else p120)
    t_pass = (g == 0) or (g.degree() > 0)
    inf_pass = all(res[k][1][1].rank() <= res[k][2] for k in (210, 120)) if all(res[k][2] >= 0 for k in (210, 120)) else False
    return t_pass, inf_pass, p210, p120, g
if globals().get('FAMSOLVE_MAIN', False):
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    for (s, t) in [(0, 1), (0, 2), (1, 2)]:
        pr = Pair(s, t); W = pr.weights
        for Usub, path in enumerate_stable(pr, r - 8):
            fam = [x for x in path if x[3] == 'fam']
            if not fam: continue
            n, d, a, _ = fam[0]; later = [x for x in path if x[0] > n]
            if a != 2 or later: print('pair (%d,%d) family at #%d a=%d, later choices %s: NOT a plain P^1 family, skipped here' % (s, t, n, a, [(x[0], x[1], x[2]) for x in later])); continue
            w = W[n]; fixed = {k_: v for k_, v in Usub.items() if k_ != w}; A = allowed(pr, w, fixed); res = analyze_family(pr, fixed, w, A, r)
            tp, ip, p1, p2, g = family_passes_P1(res)
            print('pair (%d,%d) P^1 family at #%d: (210) base %d need rank<=%d locus %s; (120) base %d need rank<=%d locus %s; common %s; infinity %s -> %s' % (
                s, t, n, res[210][0], res[210][2], p1 if p1 in (0, 1) else 'deg %d' % p1.degree(), res[120][0], res[120][2], p2 if p2 in (0, 1) else 'deg %d' % p2.degree(),
                g if g in (0, 1) else g, ip, 'SOME MEMBER PASSES' if (tp or ip) else 'ALL MEMBERS FAIL'), flush=True)
