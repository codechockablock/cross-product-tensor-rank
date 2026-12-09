# x7_run.sage -- driver: all Borel-stable pieces of dimension r - 7 in one pair module, and where both prolongation tests pass.
# usage:  run_sage.sh x7_run.sage <r> [s t]        writes x7_r<r>_pair<s><t>.sobj and prints a summary
load('x7_engine.sage')
r = int(sys.argv[1]); s, t = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1); k = r - N
pr = Pair(s, t); t0 = time.time(); nleaf = 0; npar = 0; surv = []; maxpar = 0; allleaves = []
for Usub, region, nparams, path in leaves(pr, k):
    nleaf += 1; npar += nparams > 0; maxpar = max(maxpar, nparams); allleaves.append((list(region.gb), list(region.neq), nparams, path))
    for reg1 in test_regions(pr, Usub, region, r, 210):
        for reg2 in test_regions(pr, Usub, reg1, r, 120):
            surv.append((Usub, reg2, nparams, path))
print('r = %d, pair (%d,%d): %d pieces of Borel-stable subspaces of dimension %d (%d with parameters, at most %d parameters); case splits %d' % (r, s, t, nleaf, k, npar, maxpar, STATS['splits']))
print('pieces on which both prolongation tests pass: %d   (%.0f s)' % (len(surv), time.time() - t0))
for Usub, reg, nparams, path in surv: print('   SURVIVOR: path %s; parameters %d; region: %s' % (path, nparams, reg))
save(dict(survivors=[({w: M for w, M in Usub.items()}, reg.gb, reg.neq, nparams, path) for Usub, reg, nparams, path in surv], leaves=allleaves), 'x7_r%d_pair%d%d.sobj' % (r, s, t))
