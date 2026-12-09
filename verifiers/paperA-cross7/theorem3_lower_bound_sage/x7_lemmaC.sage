# Lemma C, exactly over Qbar, from the exact enumeration (x7_engine.sage): for every Borel-stable U' of dimension 6 in the pair
# module (0,1),
#     t210(U) >= 13  ==>  x1 (x) t lies in U',        t120(U) >= 13  ==>  t (x) x1 lies in U'      (t = y3, the top vector of V).
# For every piece and every region of it where a test reaches 13, the membership is decided on the whole region: the weight space
# (3,1) of M is <x1(x)y3, y3(x)x1>; if U' has a line there, membership is the vanishing of one 2x2 determinant, and the region
# where that determinant is nonzero must be empty (Groebner basis, Rabinowitsch).  Also prints, piece by piece, the shape
# (dimension of U' at each weight, top-down), the number of parameters, and the regions where each test reaches 13.
load('x7_engine.sage')
r = 13; k = r - N
pr = Pair(0, 1)
names = ['z', 'x1', 'x2', 'x3', 'y1', 'y2', 'y3']
cname = lambda c: names[c // N] + '(x)' + names[c % N]
W = pr.weights
w31 = next(w for w in W if sorted(cname(c) for c in pr.info[w]['comp']) == ['x1(x)y3', 'y3(x)x1'])
comp31 = [cname(c) for c in pr.info[w31]['comp']]
target = {210: comp31.index('x1(x)y3'), 120: comp31.index('y3(x)x1')}
print('weight (3,1) of M is', w31, 'with comp basis', comp31)
fails = []; npieces = 0; hits = {210: 0, 120: 0}
for Usub, region, nparams, path in leaves(pr, k):
    npieces += 1
    shape = ' '.join('%d' % (Usub[w].nrows() if w in Usub else 0) for w in W[:12])
    d = Usub[w31].nrows() if w31 in Usub else 0
    line = []
    for kind in (210, 120):
        regs = list(test_regions(pr, Usub, region, r, kind))
        for reg1 in regs:
            hits[kind] += 1
            e = vector(R, [1 if i == target[kind] else 0 for i in range(2)])
            if d == 2: verdict = 'contains it (whole weight space)'
            elif d == 0: verdict = 'MISSING'; fails.append((path, kind, reg1))
            else:
                m = matrix(R, [list(Usub[w31].row(0)), list(e)]).det()
                if reg1.nonzero(m).is_empty(): verdict = 'contains it on the whole region (det %s = 0 there)' % m
                else: verdict = 'MISSING somewhere (det %s)' % m; fails.append((path, kind, reg1))
            line.append('      t%d >= 13 on region %s: %s' % (kind, reg1, verdict))
    print('piece %2d  path %s  params %d  dims(top 12 weights) %s' % (npieces, path, nparams, shape))
    for l in line: print(l)
print('\n%d pieces; regions with t210 >= 13: %d, with t120 >= 13: %d' % (npieces, hits[210], hits[120]))
print('Lemma C (both orientations):', 'HOLDS on every region' if not fails else 'FAILS: %s' % fails)
print('weights in the order used for dims:', W[:12])
