# Exact triality tensor over QQ: Clifford multiplication V (x) S+ -> S- for D4, spinors S = Lambda(W), W = QQ^4.
# V basis: e1..e4 act by wedge w_i ^ ., f1..f4 by contraction. S+ = even subsets, S- = odd subsets. Entries are +-1.
# Over C this is (up to GL x GL x GL) the octonion multiplication tensor. Returns (T, dims) in bapolar's format.
from itertools import combinations
from sage.all import PolynomialRing, QQ
def subsets(par): return [frozenset(c) for k in range(5) for c in combinations(range(4), k) if k % 2 == par]
def wedge(i, J):                                   # w_i ^ w_J  -> (sign, J'), or None
    if i in J: return None
    return (-1) ** sum(1 for j in J if j < i), J | {i}
def contract(i, J):                                # iota_i w_J -> (sign, J'), or None
    if i not in J: return None
    return (-1) ** sum(1 for j in J if j < i), J - {i}
def clifford_tensor():
    Sp, Sm = subsets(0), subsets(1)
    R = PolynomialRing(QQ, ['a%d' % i for i in range(8)] + ['b%d' % i for i in range(8)] + ['c%d' % i for i in range(8)])
    a, b, c = R.gens()[:8], R.gens()[8:16], R.gens()[16:]
    T = R.zero()
    for vi in range(8):
        op = wedge if vi < 4 else contract; i = vi % 4
        for sj, J in enumerate(Sp):
            res = op(i, J)
            if res is None: continue
            sgn, K = res; T += sgn * a[vi] * b[sj] * c[Sm.index(K)]
    return T, (8, 8, 8)
