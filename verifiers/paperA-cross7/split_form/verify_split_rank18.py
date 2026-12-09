#!/usr/bin/env python3
# verify_split_rank18.py -- independent exact verifier for the certificate that the alternating 3-form of SPLIT type in dimension 7
# (equivalently the split 7-dimensional cross product) has tensor rank <= 18.   Python standard library only; integer arithmetic only.
#
# The certificate gives
#   * the tensor S (7 x 7 x 7, entries 0, +1, -1) by its nonzero entries,
#   * a diagonal form g with three entries +1 and four entries -1,
#   * a positive integer L and 18 terms, each an integer weight m and three integer vectors a, b, c of length 7.
# This script checks:
#   1. S is totally antisymmetric, with 42 nonzero entries +-1, and g has signature (3, 4).
#   2. The product  (u x v)_k = g_k * sum_ij S[i][j][k] u_i v_j  satisfies  g(u x v, u x v) = g(u, u) g(v, v) - g(u, v)^2.
#      (So x is a 7-dimensional cross product for the indefinite form g, and S(u, v, w) = g(u x v, w). Such a product makes R + R^7 a
#      composition algebra whose norm has signature (4, 4); that algebra is the split octonions, so S is the 3-form of split type.)
#   3. There are 18 terms, with nonzero weights and nonzero integer vectors.
#   4. For every (i, j, k):  sum over the terms of m * a[i] * b[j] * c[k]  equals  L * S[i][j][k].
# Dividing by L gives 18 rank-one tensors with rational entries whose sum is S. The structure tensor of the split cross product is S with
# its third index multiplied by g_k, an invertible change of basis, so it has the same rank.
# usage: python3 verify_split_rank18.py cross7split_rank18_rational.json
import json, sys

cert = json.load(open(sys.argv[1]))
ok = True
def check(cond, msg):
    global ok
    print(('PASS  ' if cond else 'FAIL  ') + msg); ok = ok and bool(cond)
R7 = range(7); isint = lambda x: type(x) is int

# ---- 1. shape of S and of the form
S = [[[0] * 7 for _ in R7] for _ in R7]
for i, j, k, v in cert['tensor_entries']: S[i][j][k] = v
g = cert['form']
check(all(isint(S[i][j][k]) and S[i][j][k] in (0, 1, -1) for i in R7 for j in R7 for k in R7) and sum(1 for i in R7 for j in R7 for k in R7 if S[i][j][k]) == 42, 'S has 42 nonzero entries, all +-1')
check(all(S[i][j][k] == -S[j][i][k] == -S[i][k][j] for i in R7 for j in R7 for k in R7), 'S is totally antisymmetric')
check(isinstance(g, list) and len(g) == 7 and all(x in (1, -1) and isint(x) for x in g) and g.count(1) == 3 and g.count(-1) == 4, 'the form g = diag(%s) has signature (3, 4)' % ', '.join(str(x) for x in g))

# ---- 2. S is the 3-form of a cross product for g
def cross(u, v): return [g[k] * sum(S[i][j][k] * u[i] * v[j] for i in R7 for j in R7) for k in R7]
dot = lambda u, v: sum(g[m] * u[m] * v[m] for m in R7)
E = [[1 if i == j else 0 for j in R7] for i in R7]
U = E + [[E[i][m] + E[j][m] for m in R7] for i in R7 for j in range(i + 1, 7)]                  # e_i and e_i + e_j determine a quadratic form
check(all(dot(cross(u, v), cross(u, v)) == dot(u, u) * dot(v, v) - dot(u, v) ** 2 for u in U for v in U), 'g(u x v, u x v) = g(u, u) g(v, v) - g(u, v)^2 (checked on a set of pairs that determines both sides)')

# ---- 3. the shape of the certificate
L = cert['L']; terms = cert['terms']
vec_ok = lambda v: isinstance(v, list) and len(v) == 7 and all(isint(x) for x in v) and any(v)
check(isint(L) and L > 0, 'L = %s is a positive integer' % L)
check(len(terms) == 18, 'there are %d terms' % len(terms))
check(all(isint(t['m']) and t['m'] != 0 and vec_ok(t['a']) and vec_ok(t['b']) and vec_ok(t['c']) for t in terms), 'every term has a nonzero integer weight and three nonzero integer vectors of length 7')

# ---- 4. the identity, in integers
fails = sum(1 for i in R7 for j in R7 for k in R7 if sum(t['m'] * t['a'][i] * t['b'][j] * t['c'][k] for t in terms) != L * S[i][j][k])
check(fails == 0, 'sum of m * a (x) b (x) c = L * S: %d of 343 coordinates fail' % fails)

big = max(abs(x) for t in terms for v in (t['a'], t['b'], t['c']) for x in v)
print('      (size: largest coordinate %d, largest weight %d, L = %d)' % (big, max(abs(t['m']) for t in terms), L))
print('RESULT: ' + ('the certificate proves that the alternating 3-form of split type in dimension 7 has tensor rank at most 18, over the rational numbers' if ok else 'THE CERTIFICATE IS NOT VALID'))
sys.exit(0 if ok else 1)
