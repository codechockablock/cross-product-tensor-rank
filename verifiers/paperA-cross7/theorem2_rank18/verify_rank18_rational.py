#!/usr/bin/env python3
# verify_rank18_rational.py -- independent exact verifier for the rational certificate of R(x7) <= 18.
# Python standard library only; integer arithmetic only (no fractions, no floating point).
#
# The certificate gives
#   * the tensor T (7 x 7 x 7, entries 0, +1, -1) by its nonzero entries,
#   * a positive integer L,
#   * 18 terms, each an integer weight m and three integer vectors a, b, c of length 7.
# This script checks:
#   1. T is a 7-dimensional cross product: u x v = sum_k T[i][j][k] u_i v_j e_k is orthogonal to u and v and |u x v|^2 = |u|^2 |v|^2 - (u.v)^2.
#      (Such a product is unique up to an orthogonal change of basis, which does not change tensor rank.)
#   2. There are 18 terms, with nonzero weights and nonzero integer vectors.
#   3. For every (i, j, k):  sum over the terms of m * a[i] * b[j] * c[k]  equals  L * T[i][j][k].
# Dividing by L gives 18 rank-one tensors with rational entries whose sum is T, so the tensor rank of T is at most 18
# over the rational numbers, and therefore over the real numbers.
# usage: python3 verify_rank18_rational.py cross7_rank18_rational.json
import json, sys

cert = json.load(open(sys.argv[1]))
ok = True
def check(cond, msg):
    global ok
    print(('PASS  ' if cond else 'FAIL  ') + msg); ok = ok and bool(cond)
R7 = range(7)

# ---- 1. the tensor is a 7-dimensional cross product
T = [[[0] * 7 for _ in R7] for _ in R7]
for i, j, k, v in cert['tensor_entries']: T[i][j][k] = v
check(all(type(T[i][j][k]) is int and T[i][j][k] in (0, 1, -1) for i in R7 for j in R7 for k in R7) and sum(1 for i in R7 for j in R7 for k in R7 if T[i][j][k]) == 42, 'T has 42 nonzero entries, all +-1')
check(all(T[i][j][k] == -T[j][i][k] == -T[i][k][j] for i in R7 for j in R7 for k in R7), 'T is totally antisymmetric (so u x v = -v x u and u x v is orthogonal to u and v)')
def cross(u, v): return [sum(T[i][j][k] * u[i] * v[j] for i in R7 for j in R7) for k in R7]
dot = lambda u, v: sum(x * y for x, y in zip(u, v))
E = [[1 if i == j else 0 for j in R7] for i in R7]
U = E + [[E[i][m] + E[j][m] for m in R7] for i in R7 for j in range(i + 1, 7)]                  # e_i and e_i + e_j determine a quadratic form
check(all(dot(cross(u, v), cross(u, v)) == dot(u, u) * dot(v, v) - dot(u, v) ** 2 for u in U for v in U), '|u x v|^2 = |u|^2 |v|^2 - (u.v)^2 (checked on a set of pairs that determines both sides)')

# ---- 2. the shape of the certificate
L = cert['L']; terms = cert['terms']; isint = lambda x: type(x) is int
vec_ok = lambda v: isinstance(v, list) and len(v) == 7 and all(isint(x) for x in v) and any(v)
check(isint(L) and L > 0, 'L = %s is a positive integer' % L)
check(len(terms) == 18, 'there are %d terms' % len(terms))
check(all(isint(t['m']) and t['m'] != 0 and vec_ok(t['a']) and vec_ok(t['b']) and vec_ok(t['c']) for t in terms), 'every term has a nonzero integer weight and three nonzero integer vectors of length 7')

# ---- 3. the identity, in integers
fails = sum(1 for i in R7 for j in R7 for k in R7 if sum(t['m'] * t['a'][i] * t['b'][j] * t['c'][k] for t in terms) != L * T[i][j][k])
check(fails == 0, 'sum of m * a (x) b (x) c = L * T: %d of 343 coordinates fail' % fails)

big = max(abs(x) for t in terms for v in (t['a'], t['b'], t['c']) for x in v)
print('      (size: largest coordinate %d, largest weight %d, L = %d)' % (big, max(abs(t['m']) for t in terms), L))
print('RESULT: ' + ('the certificate proves that the tensor rank of the 7-dimensional cross product is at most 18, over the rational numbers' if ok else 'THE CERTIFICATE IS NOT VALID'))
sys.exit(0 if ok else 1)
