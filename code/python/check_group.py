#!/usr/bin/env python3
"""check_group.py: an independent check, in exact arithmetic, of the statements about the gauge group cg x ncg of
the dark spinor that the Rust program qg_group proves with Dirac matrices.

This check takes a different route. It never uses the Dirac matrices for the group itself: it builds the Lie algebra
so(4,2) directly as the 6 x 6 real matrices X with X^T eta6 + eta6 X = 0, where eta6 is the metric of a
six-dimensional space with coordinates (x0, x1, x2, x3, x4, x5): the first four are those of M31, and the two extra
directions e4, e5 have opposite signs (see ETA6 below). A spin-zero pair of dark spinors is a Lorentz scalar; in the
six-dimensional picture the Lorentz scalars are the vectors in the plane of e4 and e5. The condensate is a complex
6-vector of this plane times an isovector. The spinor computation (the Rust program) and this vector computation
must give the same unbroken dimensions; that is the cross-check.

Checks (each prints PASS or FAIL; the last line is the verdict):
  V01  so(4,2) has dimension 15 and the trace form tr(XY) has 8 positive and 7 negative directions (non-compact);
  V02  the stabilizer of a null vector n = e4 + e5 (n . n = 0) has dimension 10 and contains 4 commuting generators
       that act on M31 as translations: it is the Poincare algebra, so the Poincare group lies in SO(4,2);
  V03  the stabilizer of the complex vector v = e4 + i lam e5 (lam real, non-zero) is the Lorentz algebra so(3,1),
       of dimension 6; for v = e4 alone, e5 alone, or e4 + e5 it has dimension 10;
  V04  adding the compact algebra su(2) x u(1) (isovector along 3, fermion-number charge 2 of a pair), the unbroken
       dimensions are 11, 11, 11, 7, 7 for the five condensates of the Rust program, and 7 for the isovector 1 + i 2;
  V05  isospin: in the triplet pair state with T3 = 0, <t1 t1> = <t2 t2> = +1/4 and <t3 t3> = -1/4, computed with the
       raising and lowering operators instead of Pauli matrices;
  V06  Grassmann pairs: for anticommuting components, sum_ij psi_i M_ij psi_j = sum_{i<j} (M_ij - M_ji) psi_i psi_j,
       so only the antisymmetric part of M survives; checked on M = (antisymmetric) x (symmetric) and on
       M = (antisymmetric) x (antisymmetric) for a 4 x 4 spinor matrix and 2 x 2 isospin matrices;
  V07  the discrete group UNK: the isospin rotation by pi about axis 1 together with the phase i of fermion number
       keeps the condensate and reverses T3 (computed on isovectors, not on spinors);
  V08  stage I of the two-stage breaking: the centralizer of the generator J45 (the image of the pseudoscalar density)
       in so(4,2) has dimension 7; the isovector direction 3 leaves only T3 of su(2), and N is untouched: dimension 9;
  V09  stage I + stage II: commuting with J45 and annihilating the pair vector (e5 x isovector along 3) leaves 7.

HOW TO RUN (from the top folder of the repository):  python3 code/python/check_group.py reports/group_python.txt
Python 3.9 or later, standard library only.
"""
import sys
from fractions import Fraction as F

# Metric of the six-dimensional space: M31 (signs +,-,-,-) plus two extra directions e4 (+) and e5 (-). The total
# signature is (2,4), which gives the same Lie algebra as (4,2): only the overall sign of the metric differs.
ETA6 = [1, -1, -1, -1, 1, -1]
N6 = 6


def so42_basis():
    """Basis of so(4,2): for each pair a < b the matrix X with X[a][b] = eta6[b], X[b][a] = -eta6[a] (all other
    entries 0); it satisfies X^T eta6 + eta6 X = 0. Real entries."""
    basis, names = [], []
    for a in range(N6):
        for b in range(a + 1, N6):
            x = [[F(0)] * N6 for _ in range(N6)]
            x[a][b] = F(ETA6[b])
            x[b][a] = F(-ETA6[a])
            basis.append(x)
            names.append(f"J{a}{b}")
    return basis, names


def matmul(a, b):
    n, m, k = len(a), len(b[0]), len(b)
    return [[sum((a[i][t] * b[t][j] for t in range(k)), F(0)) for j in range(m)] for i in range(n)]


def transpose(a):
    return [list(r) for r in zip(*a)]


def rank(rows):
    """Rank of a list of vectors of Fractions, by Gaussian elimination."""
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    rk, cols = 0, len(rows[0])
    for c in range(cols):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c] != 0:
                f = rows[i][c] / rows[rk][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def inertia(g):
    """(positive, negative) directions of a real symmetric matrix, by exact symmetric elimination (a congruence)."""
    g = [list(r) for r in g]
    n = len(g)
    pos = neg = 0
    k = 0
    while k < n:
        p = next((i for i in range(k, n) if g[i][i] != 0), None)
        if p is None:
            pair = next(((i, j) for i in range(k, n) for j in range(k, n) if i != j and g[i][j] != 0), None)
            if pair is None:
                break
            i, j = pair
            for c in range(n):
                g[i][c] += g[j][c]
            for r in range(n):
                g[r][i] += g[r][j]
            continue
        g[k], g[p] = g[p], g[k]
        for r in g:
            r[k], r[p] = r[p], r[k]
        d = g[k][k]
        pos, neg = (pos + 1, neg) if d > 0 else (pos, neg + 1)
        for i in range(k + 1, n):
            f = g[i][k] / d
            g[i] = [x - f * y for x, y in zip(g[i], g[k])]
        for i in range(k + 1, n):
            g[i][k] = F(0)
        for c in range(k + 1, n):
            g[k][c] = F(0)
        k += 1
    return pos, neg


def stabilizer_dim(vec_re, vec_im, iso):
    """Dimension of the unbroken algebra of the condensate v (x) w, where v = vec_re + i vec_im is a complex 6-vector
    and w is a complex isovector given as a list of 3 pairs (re, im). The algebra is so(4,2) + su(2) + u(1):
    a general element is sum_k c_k J_k + sum_a d_a t_a + e N (real coefficients); it acts on v (x) w as
    (J v) (x) w + v (x) (t w) + 2 i e v (x) w, where t_a acts on an isovector as the rotation (t_a w)_b = eps_{abc} w_c
    (the adjoint action; it is real) and the charge of a pair under N is 2 (two dark spinors of charge 1).
    The condition is that the result vanishes; we count the real solutions."""
    so42, _ = so42_basis()
    cols = []

    def tensor(v, w):     # v, w: lists of complex numbers as (re, im) pairs; the real coordinates of v (x) w
        out_re, out_im = [], []
        for (a, b) in v:
            for (c, d) in w:
                out_re.append(a * c - b * d)
                out_im.append(a * d + b * c)
        return out_re + out_im

    v = list(zip(vec_re, vec_im))
    w = iso
    for x in so42:
        jv = [(sum(x[i][j] * v[j][0] for j in range(N6)), sum(x[i][j] * v[j][1] for j in range(N6))) for i in range(N6)]
        cols.append(tensor(jv, w))
    eps = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    for a in range(3):
        tw = [(sum(F(eps.get((a, b, c), 0)) * w[c][0] for c in range(3)),
               sum(F(eps.get((a, b, c), 0)) * w[c][1] for c in range(3))) for b in range(3)]
        cols.append(tensor(v, tw))
    cols.append(tensor([(-2 * b, 2 * a) for (a, b) in v], w))     # N: multiplication by 2 i
    return len(cols) - rank(transpose(cols))


def main(out):
    lines, fails, total = ["check_group.py: independent check of the gauge group (vector route, so(4,2))"], 0, 0

    def check(name, ok, detail):
        nonlocal fails, total
        total += 1
        fails += 0 if ok else 1
        lines.append(f"{name}: {'PASS' if ok else 'FAIL'} ({detail})")

    so42, names = so42_basis()
    eta = [[F(ETA6[i]) if i == j else F(0) for j in range(N6)] for i in range(N6)]
    ok = all(matmul(transpose(x), eta) == [[-y for y in r] for r in matmul(eta, x)] for x in so42)
    flat = [[e for r in x for e in r] for x in so42]
    gram = [[sum((matmul(x, y)[i][i] for i in range(N6)), F(0)) for y in so42] for x in so42]
    p, n = inertia(gram)
    check("V01 so(4,2): dimension 15, trace form (8 positive, 7 negative)", ok and rank(flat) == 15 and (p, n) == (8, 7),
          f"rank {rank(flat)}, inertia ({p}, {n})")

    # V02 stabilizer of the null vector n = e4 + e5, and the translations inside it
    nvec = [F(0)] * 4 + [F(1), F(1)]
    rows = [[sum(x[i][j] * nvec[j] for j in range(N6)) for i in range(N6)] for x in so42]
    dim_stab = 15 - rank(rows)
    trans = []
    for m in range(4):
        a, b = so42[names.index(f"J{m}4")], so42[names.index(f"J{m}5")]
        for (s, t) in ((1, 1), (1, -1)):
            x = [[s * a[i][j] + t * b[i][j] for j in range(N6)] for i in range(N6)]
            if all(sum(x[i][j] * nvec[j] for j in range(N6)) == 0 for i in range(N6)):
                trans.append(x)
    commute = all(matmul(x, y) == matmul(y, x) for x in trans for y in trans)
    check("V02 stabilizer of a null vector is the Poincare algebra (dimension 10, 4 commuting translations)",
          dim_stab == 10 and len(trans) == 4 and commute,
          f"dimension {dim_stab}, translations found {len(trans)}, commute {commute}")

    # V03 the Lorentz-invariant directions e4, e5
    def stab6(re, im):
        rows = []
        for x in so42:
            rows.append([sum(x[i][j] * re[j] for j in range(N6)) for i in range(N6)] +
                        [sum(x[i][j] * im[j] for j in range(N6)) for i in range(N6)])
        return 15 - rank(rows)
    e4 = [F(0)] * 4 + [F(1), F(0)]
    e5 = [F(0)] * 5 + [F(1)]
    z6 = [F(0)] * 6
    d = {"e4": stab6(e4, z6), "e5": stab6(e5, z6), "e4+e5": stab6([a + b for a, b in zip(e4, e5)], z6),
         "e4+i e5": stab6(e4, e5), "e4+2i e5": stab6(e4, [2 * b for b in e5])}
    check("V03 so(4,2) stabilizers: e4, e5, e4+e5 -> 10; e4 + i lam e5 -> 6 (Lorentz)",
          d == {"e4": 10, "e5": 10, "e4+e5": 10, "e4+i e5": 6, "e4+2i e5": 6}, ", ".join(f"{k}: {v}" for k, v in d.items()))

    # V04 with the compact factor
    w3 = [(F(0), F(0)), (F(0), F(0)), (F(1), F(0))]
    w12 = [(F(1), F(0)), (F(0), F(1)), (F(0), F(0))]
    res = [stabilizer_dim(e4, z6, w3), stabilizer_dim(e5, z6, w3),
           stabilizer_dim([a + b for a, b in zip(e4, e5)], z6, w3), stabilizer_dim(e4, e5, w3),
           stabilizer_dim(e4, [2 * b for b in e5], w3), stabilizer_dim(e4, e5, w12)]
    check("V04 unbroken dimensions with su(2) x u(1)", res == [11, 11, 11, 7, 7, 7], f"found {res}")

    # V05 isospin with ladder operators: t1(1) t1(2) + t2(1) t2(2) = (t+(1) t-(2) + t-(1) t+(2))/2, where
    # t+ d = u and t- u = d; the state is u d + d u (normalized below). By the symmetry t1 <-> t2 of this state
    # (a rotation by 90 degrees about the 3-axis), <t1 t1> = <t2 t2> = half of the sum.
    state = {("u", "d"): F(1), ("d", "u"): F(1)}
    norm = sum(c * c for c in state.values())

    def apply(op1, op2, st):
        out = {}
        for (a, b), c in st.items():
            ra, rb = op1(a), op2(b)
            if ra is None or rb is None:
                continue
            (na, ca), (nb, cb) = ra, rb
            out[(na, nb)] = out.get((na, nb), F(0)) + c * ca * cb
        return out

    tplus = lambda s: ("u", F(1)) if s == "d" else None
    tminus = lambda s: ("d", F(1)) if s == "u" else None
    t3 = lambda s: (s, F(1, 2) if s == "u" else F(-1, 2))
    ip = lambda a, b: sum((a.get(k, F(0)) * v for k, v in b.items()), F(0))
    perp = (ip(state, apply(tplus, tminus, state)) + ip(state, apply(tminus, tplus, state))) / 2 / norm
    t33 = ip(state, apply(t3, t3, state)) / norm
    check("V05 isospin charge products in the T3 = 0 triplet pair", perp / 2 == F(1, 4) and t33 == F(-1, 4),
          f"<t1 t1> = <t2 t2> = {perp / 2}, <t3 t3> = {t33}")

    # V06 Grassmann
    anti4 = [[F(0), F(1), F(0), F(0)], [F(-1), F(0), F(0), F(0)], [F(0), F(0), F(0), F(-1)], [F(0), F(0), F(1), F(0)]]
    sym2 = [[F(1), F(0)], [F(0), F(-1)]]
    anti2 = [[F(0), F(1)], [F(-1), F(0)]]

    def kron(a, b):
        return [[a[i][j] * b[k][l] for j in range(len(a)) for l in range(len(b))]
                for i in range(len(a)) for k in range(len(b))]

    def surviving(mat):
        n = len(mat)
        return sum(1 for i in range(n) for j in range(i + 1, n) if mat[i][j] - mat[j][i] != 0)
    s1, s2 = surviving(kron(anti4, sym2)), surviving(kron(anti4, anti2))
    check("V06 Grassmann pairs: antisym x sym survives, antisym x antisym vanishes", s1 > 0 and s2 == 0,
          f"surviving monomials {s1} and {s2}")

    # V07 UNK in the vector route: the rotation R by pi about the isospin axis 1 sends the isovector e3 to -e3, and
    # the fermion-number phase i multiplies a pair (charge 2) by i^2 = -1; together they leave v (x) e3 unchanged.
    # R sends the rotation generator about axis 3 to minus itself (R t3 R^-1 = -t3): the element reverses T3.
    rot = [[F(1), F(0), F(0)], [F(0), F(-1), F(0)], [F(0), F(0), F(-1)]]
    e3 = [F(0), F(0), F(1)]
    re3 = [sum(rot[i][j] * e3[j] for j in range(3)) for i in range(3)]
    keeps = [x * F(-1) for x in re3] == e3                  # (-1) from the pair phase i^2
    t3m = [[F(0), F(-1), F(0)], [F(1), F(0), F(0)], [F(0), F(0), F(0)]]   # rotation generator about axis 3
    conj = matmul(matmul(rot, t3m), rot)                      # R t3 R^-1, with R^-1 = R
    check("V07 UNK: rotation by pi about isospin axis 1 times the phase i keeps the condensate and reverses T3",
          keeps and conj == [[-y for y in row] for row in t3m], f"keeps {keeps}, reverses T3 {conj == [[-y for y in row] for row in t3m]}")

    # V08 stage I in the vector route: the pseudoscalar density corresponds to the generator J45 of the plane of the two
    # extra directions (the dilation); its centralizer in so(4,2) is so(3,1) + span(J45) (dimension 7), so with the 4
    # generators of the compact factor, which it does not touch, the unbroken dimension is 11.
    j45 = so42[names.index("J45")]
    cent = 15 - rank([[e for r in (lambda c: [[c[i][j] for j in range(N6)] for i in range(N6)])(
        [[sum(x[i][t] * j45[t][j] - j45[i][t] * x[t][j] for t in range(N6)) for j in range(N6)] for i in range(N6)]) for e in r]
        for x in so42])
    # the isovector pseudoscalar condensate points along isospin axis 3: in su(2) only T3 commutes with it, and the
    # fermion number N (it has N = 0) is untouched: unbroken dimension 7 + 1 + 1 = 9
    su2_cent = 3 - rank([[F(0), F(1), F(0)], [F(-1), F(0), F(0)], [F(0), F(0), F(0)]])   # [t_a, t_3] for a = 1, 2, 3 (adjoint action on e3)
    check("V08 stage I (isovector pseudoscalar along 3): centralizer of J45 in so(4,2) has dimension 7; with T3 and N, 9",
          cent == 7 and su2_cent == 1, f"centralizer dimension {cent}, isospin centralizer {su2_cent}, unbroken {cent + su2_cent + 1}")

    # V09 stage II: the unbroken elements must commute with J45 and annihilate the pair vector; take the pair vector
    # along e5 (one of the two Lorentz-scalar directions) times the isovector e3 with fermion-number charge 2.
    # Unknowns: 15 so(4,2) coefficients + 3 isospin + 1 N; conditions: [X, J45] = 0 and X (v x w) = 0.
    cols = []
    w3c = [(F(0), F(0)), (F(0), F(0)), (F(1), F(0))]
    v5 = list(zip(e5, z6))
    eps3 = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}

    def tens(v, w):
        o_re, o_im = [], []
        for (a, b) in v:
            for (c, d) in w:
                o_re.append(a * c - b * d)
                o_im.append(a * d + b * c)
        return o_re + o_im
    for x in so42:
        comm = [sum(x[i][t] * j45[t][j] - j45[i][t] * x[t][j] for t in range(N6)) for i in range(N6) for j in range(N6)]
        jv = [(sum(x[i][j] * v5[j][0] for j in range(N6)), sum(x[i][j] * v5[j][1] for j in range(N6))) for i in range(N6)]
        cols.append(comm + tens(jv, w3c))
    for a in range(3):
        tw = [(sum(F(eps3.get((a, b, c), 0)) * w3c[c][0] for c in range(3)),
               sum(F(eps3.get((a, b, c), 0)) * w3c[c][1] for c in range(3))) for b in range(3)]
        cols.append([F(0)] * 36 + tens(v5, tw))
    cols.append([F(0)] * 36 + tens([(-2 * b, 2 * a) for (a, b) in v5], w3c))
    dim2 = len(cols) - rank(transpose(cols))
    check("V09 stage I + stage II (pair along e5, isovector along 3): unbroken dimension 7 (Lorentz + T3)",
          dim2 == 7, f"found {dim2}")

    lines.append(f"verdict: {total - fails} of {total} checks pass: {'ALL PASS' if fails == 0 else str(fails) + ' FAILED'}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(out, "w", encoding="utf-8") as f:
        f.write(text)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "group_python.txt"))
