# Exact analysis of a one-line family U = Uf + span(v), v in a subspace A (dim a) of Q_mu, NO later choices.
# t210(U) = t210(Uf) + (8 - rank L210(v)),  L210(v): a -> antisym(a (x) v) mod antisym(A (x) Uf)   (same for 120).
# A member passes iff rank L210(v) <= 8 - (r - t210(Uf)) and rank L120(v) <= 8 - (r - t120(Uf)).
load('ex_lib.sage')
def antisym210_rows(U):            # rows: antisym images of l (x) u, for l in 0..7, u rows of U (as in t210)
    rows = []
    for l in range(8):
        for u in U:
            v = vector(QQ, 224); n = 0
            for i, l2 in itertools.combinations(range(8), 2):
                for j in range(8):
                    v[n] = (u[8 * l2 + j] if l == i else 0) - (u[8 * i + j] if l == l2 else 0); n += 1
            rows.append(v)
    return rows
def antisym120_rows(U):
    rows = []
    for m in range(8):
        for u in U:
            v = vector(QQ, 224); n = 0
            for i in range(8):
                for j, m2 in itertools.combinations(range(8), 2):
                    v[n] = (u[8 * i + m2] if m == j else 0) - (u[8 * i + j] if m == m2 else 0); n += 1
            rows.append(v)
    return rows
def Lmats(Uf_rows, basis_vecs, kind):
    """Return list of 8 x N' matrices L_q (one per basis vector of A) with L(v) = sum p_q L_q, modulo the fixed image."""
    f = antisym210_rows if kind == 210 else antisym120_rows
    Im = matrix(QQ, f(Uf_rows)); Ann = Im.right_kernel_matrix().transpose()          # columns: functionals vanishing on Im
    Ls = [matrix(QQ, f([b])) * Ann for b in basis_vecs]                                # each is 8 x (224 - rank Im)
    big = block_matrix([[L] for L in Ls], subdivide=False); piv = big.pivots()      # pivot COLUMNS span the column space
    return [L.matrix_from_columns(list(piv)) for L in Ls]
def analyze_family(pr, Usub_fixed, w, A, r):
    Uf = pr.full_U(Usub_fixed); basis = [pr.lift(w, [row])[0] for row in A.rows()]
    out = {}
    for kind in (210, 120):
        base = t210(Uf) if kind == 210 else t120(Uf)
        Ls = Lmats(list(Uf.rows()), basis, kind); rho = 8 - (r - base)
        out[kind] = (base, Ls, rho)
    return out
