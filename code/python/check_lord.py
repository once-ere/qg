#!/usr/bin/env python3
"""check_lord.py: an independent check of Section 4 of E. A. Lord, "General relativity from gauge invariance",
Proc. Camb. Phil. Soc. 69, 423 (1971), against Lord's own definitions.

ROUTE. The Rust program qg_lord works with 2-jets (values and derivatives at one point). This program works with whole
polynomials: every field is a polynomial in the coordinates x0..x3 with Gaussian-rational coefficients (a + b i with
a, b rational), stored as a dictionary {exponents: coefficient}; derivatives and products are exact, and identities
are checked as identities of polynomials (or, where a matrix must be inverted numerically, at one rational point).
Inverses are kept polynomial: S(x) is unimodular, so its inverse is its adjugate; the tetrad is chosen unipotent
(1 + N with N nilpotent), so its inverse is the finite sum 1 - N + N^2 - N^3.

Lord's conventions: eta = diag(1,-1,-1,-1); sigma^mu = (1, sigma); sigma-bar = -eps sigma^T eps; gamma^mu =
[[0, sigma^mu], [sigma-bar^mu, 0]]; gamma_{ab} = (g_a g_b - g_b g_a)/2; D_a psi = d_a psi - Gamma_a psi;
Gamma_a = (g/2) a_{abc} gamma^{bc}; D_nu v_rho = d_nu v_rho - Gamma_{rho nu}^sigma v_sigma.

Checks P01 to P12 state the same facts as the checks R01 to R12 of the Rust program (see its header).
HOW TO RUN (from the top folder of the repository):  python3 code/python/check_lord.py reports/lord_python.txt
"""
import sys
from fractions import Fraction as Fr
from itertools import product


# ---------------------------------------------------------------- Gaussian rationals and polynomials
class G:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(self, o): o = gc(o); return G(self.re + o.re, self.im + o.im)
    __radd__ = __add__
    def __sub__(self, o): o = gc(o); return G(self.re - o.re, self.im - o.im)
    def __rsub__(self, o): return gc(o) - self
    def __mul__(self, o): o = gc(o); return G(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    __rmul__ = __mul__
    def __neg__(self): return G(-self.re, -self.im)
    def __eq__(self, o): o = gc(o); return self.re == o.re and self.im == o.im
    def __hash__(self): return hash((self.re, self.im))
    def conj(self): return G(self.re, -self.im)
    def inv(self):
        n = self.re * self.re + self.im * self.im
        return G(self.re / n, -self.im / n)
    def __truediv__(self, o): return self * gc(o).inv()
    def iszero(self): return self.re == 0 and self.im == 0
    def __repr__(self): return f"{self.re}+{self.im}i"


def gc(x):
    return x if isinstance(x, G) else G(x)


def _defer(op):
    """Wrap an arithmetic method of G so that an operation with a polynomial is left to the polynomial class."""
    def w(self, o):
        if isinstance(o, P):
            return NotImplemented
        return op(self, o)
    return w


for _name in ("__add__", "__radd__", "__sub__", "__rsub__", "__mul__", "__rmul__"):
    setattr(G, _name, _defer(getattr(G, _name)))


I = G(0, 1)
Z4 = (0, 0, 0, 0)


class P:
    """A polynomial in x0..x3: {exponent tuple: G}."""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if not v.iszero()}

    @staticmethod
    def c(v): return P({Z4: gc(v)})
    @staticmethod
    def x(k):
        e = [0, 0, 0, 0]; e[k] = 1
        return P({tuple(e): G(1)})

    def __add__(self, o):
        o = pc(o); t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, G(0)) + v
        return P(t)
    __radd__ = __add__
    def __neg__(self): return P({k: -v for k, v in self.t.items()})
    def __sub__(self, o): return self + (-pc(o))
    def __rsub__(self, o): return pc(o) - self
    def __mul__(self, o):
        o = pc(o); t = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                t[k] = t.get(k, G(0)) + v1 * v2
        return P(t)
    __rmul__ = __mul__
    def d(self, k):
        t = {}
        for e, v in self.t.items():
            if e[k]:
                ne = list(e); ne[k] -= 1
                t[tuple(ne)] = t.get(tuple(ne), G(0)) + v * e[k]
        return P(t)
    def conj(self): return P({k: v.conj() for k, v in self.t.items()})
    def at(self, pt):
        s = G(0)
        for e, v in self.t.items():
            m = G(1)
            for k in range(4):
                m = m * (pt[k] ** e[k])
            s = s + v * m
        return s
    def iszero(self): return not self.t


def pc(x):
    return x if isinstance(x, P) else P.c(x)


# ---------------------------------------------------------------- matrices of polynomials (lists of lists)
def mz(r, c): return [[P() for _ in range(c)] for _ in range(r)]
def mid(n):
    m = mz(n, n)
    for k in range(n): m[k][k] = P.c(1)
    return m
def mm(a, b): return [[sum((a[i][t] * b[t][j] for t in range(len(b))), P()) for j in range(len(b[0]))] for i in range(len(a))]
def ma(a, b): return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]
def ms(a, b): return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]
def msc(a, c): return [[x * c for x in r] for r in a]
def mT(a): return [list(r) for r in zip(*a)]
def mdag(a): return [[x.conj() for x in r] for r in mT(a)]
def md(a, k): return [[x.d(k) for x in r] for r in a]
def miszero(a): return all(x.iszero() for r in a for x in r)
def mat(a, pt): return [[x.at(pt) for x in r] for r in a]
def blk(a, b, c, d):
    n = len(a)
    return [a[i] + b[i] for i in range(n)] + [c[i] + d[i] for i in range(n)]
def numinv(a):
    n = len(a); w = [list(r) for r in a]; inv = [[G(1) if i == j else G(0) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if not w[i][c].iszero())
        w[c], w[p] = w[p], w[c]; inv[c], inv[p] = inv[p], inv[c]
        f = w[c][c].inv()
        w[c] = [x * f for x in w[c]]; inv[c] = [x * f for x in inv[c]]
        for i in range(n):
            if i != c and not w[i][c].iszero():
                g = w[i][c]
                w[i] = [x - g * y for x, y in zip(w[i], w[c])]; inv[i] = [x - g * y for x, y in zip(inv[i], inv[c])]
    return inv
def nmm(a, b): return [[sum((a[i][t] * b[t][j] for t in range(len(b))), G(0)) for j in range(len(b[0]))] for i in range(len(a))]
def nzero(a): return all(x.iszero() for r in a for x in r)
def comm2(A, B): return [[x - y for x, y in zip(r, s)] for r, s in zip(nmm(A, B), nmm(B, A))]
def tr4(A): return sum((A[k][k] for k in range(4)), G(0))
def sum_m(ms_list):
    acc = ms_list[0]
    for m in ms_list[1:]:
        acc = ma(acc, m)
    return acc


ETA = [1, -1, -1, -1]
EPS = [[P.c(0), P.c(1)], [P.c(-1), P.c(0)]]
SIG = [mid(2), [[P.c(0), P.c(1)], [P.c(1), P.c(0)]], [[P.c(0), P.c(-I)], [P.c(I), P.c(0)]], [[P.c(1), P.c(0)], [P.c(0), P.c(-1)]]]
def bar(s): return msc(mm(mm(EPS, mT(s)), EPS), -1)
def gam(s): return blk(mz(2, 2), s, bar(s), mz(2, 2))
def adj2(s): return [[s[1][1], -s[0][1]], [-s[1][0], s[0][0]]]
X = [P.x(k) for k in range(4)]


def main(out):
    lines, fails, total = ["check_lord.py: Lord's Section 4 against Lord's definitions (exact polynomials)"], 0, 0

    def check(name, ok, detail):
        nonlocal fails, total
        total += 1; fails += 0 if ok else 1
        lines.append(f"{name}: {'PASS' if ok else 'FAIL'} ({detail})")

    gcst = Fr(3, 2)
    check("P01 (4.3) gives sigma-bar = (1, -sigma)",
          all(miszero(ms(bar(SIG[a]), SIG[a] if a == 0 else msc(SIG[a], -1))) for a in range(4)), "Lord's sigma^a")

    S = mm(mm([[P.c(1), X[0] + 2 * X[1] * X[1] + I * X[2]], [P(), P.c(1)]],
              [[P.c(1), P()], [3 * X[3] - I * X[0] * X[1], P.c(1)]]),
           [[P.c(1), X[2] * X[3] + G(0, Fr(1, 2))], [P(), P.c(1)]])
    det = S[0][0] * S[1][1] - S[0][1] * S[1][0]
    Si = adj2(S); Sd = mdag(S); Sdi = adj2(Sd)
    S4 = blk(S, mz(2, 2), mz(2, 2), Sdi); S4i = blk(Si, mz(2, 2), mz(2, 2), Sd)
    sigx = [mm(mm(S, s), Sd) for s in SIG]
    ok2 = (det - 1).iszero() and all(miszero(ms(bar(sigx[a]), mm(mm(Sdi, bar(SIG[a])), Si))) for a in range(4)) and \
        all(miszero(ms(gam(sigx[a]), mm(mm(S4, gam(SIG[a])), S4i))) for a in range(4))
    check("P02 (4.4)-(4.5) transformation laws, as polynomial identities", ok2, "det S = 1, adjugate inverses")

    sg = [[[2, 1], [1, 1]], [[0, I], [-I, 1]], [[1, 0], [0, 3]], [[1, 2], [2, 0]]]
    sg = [[[P.c(v) for v in row] for row in m] for m in sg]
    Gm = [[None] * 4 for _ in range(4)]; prop = True
    for a, b in product(range(4), range(4)):
        m = ma(mm(sg[a], bar(sg[b])), mm(sg[b], bar(sg[a])))
        prop &= m[0][1].iszero() and m[1][0].iszero() and (m[0][0] - m[1][1]).iszero()
        Gm[a][b] = m[0][0].at([0, 0, 0, 0]).re / 2
    noteta = any(Gm[a][b] != (ETA[a] if a == b else 0) for a in range(4) for b in range(4))
    check("P03 arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta", prop and noteta,
          f"G row 1 = {[str(x) for x in Gm[0]]}")

    g0 = [gam(s) for s in SIG]
    g5 = msc(mm(mm(g0[0], g0[1]), mm(g0[2], g0[3])), -I)
    check("P04 (1.13) Lord's gamma5 = diag(1,1,-1,-1)",
          all((g5[i][j] - (([1, 1, -1, -1][i]) if i == j else 0)).iszero() for i in range(4) for j in range(4)),
          "opposite sign to the project's gamma5")

    psi = [[P.c(1) + 2 * X[0] + I * X[1] * X[2]], [P.c(Fr(1, 3)) * X[2] - X[3] * X[3]],
           [2 * I * X[0] * X[3] + 1], [5 * X[1] - P.c(Fr(2, 3)) * X[0] * X[1]]]
    gamA = [[[P.c(G(((3 * a + 5 * i + 7 * j) % 5) - 2, ((a + i * j) % 3) - 1)) for j in range(4)] for i in range(4)] for a in range(4)]
    def covariant(newg):
        return all(miszero(ms(ms(md(mm(S4, psi), a), mm(newg[a], mm(S4, psi))),
                              mm(S4, ms(md(psi, a), mm(gamA[a], psi))))) for a in range(4))
    prt = [ma(mm(mm(S4, gamA[a]), S4i), mm(S4, md(S4i, a))) for a in range(4)]
    crt = [ma(mm(mm(S4, gamA[a]), S4i), mm(md(S4, a), S4i)) for a in range(4)]
    cp, cr = covariant(prt), covariant(crt)
    check("P05 (4.31) as printed not covariant; + (d S) S^-1 covariant", (not cp) and cr, f"printed {cp}, corrected {cr}")

    pt = [Fr(1, 3), Fr(-1, 2), Fr(2, 5), Fr(1, 7)]
    gU = [gam(s) for s in sigx]
    gL = [msc(gU[a], ETA[a]) for a in range(4)]
    gUU = lambda b, c: msc(ms(mm(gU[b], gU[c]), mm(gU[c], gU[b])), Fr(1, 2))
    gLL = lambda b, c: msc(ms(mm(gL[b], gL[c]), mm(gL[c], gL[b])), Fr(1, 2))
    aa = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b + 1, 4):
                v = (7 * a + 3 * b + 5 * c) % 7 - 3
                aa[a][b][c], aa[a][c][b] = v, -v
    gUUn = {(b, c): mat(gUU(b, c), pt) for b in range(4) for c in range(4)}
    gLLn = {(b, c): mat(gLL(b, c), pt) for b in range(4) for c in range(4)}
    gamN = [[[sum((gUUn[(b, c)][i][j] * (aa[a][b][c] * gcst / 2) for b in range(4) for c in range(4)), G(0))
              for j in range(4)] for i in range(4)] for a in range(4)]
    ok6 = all(tr4(nmm(gLLn[(b, c)], gamN[a])) == G(-4 * aa[a][b][c] * gcst)
              for a in range(4) for b in range(4) for c in range(4))
    check("P06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc", ok6, "64 components at a rational point")

    # P07: transformation of a under a second change of representation S2 (polynomial), at the point
    S2 = mm([[P.c(1), X[1] - 2 * I * X[3]], [P(), P.c(1)]], [[P.c(1), P()], [X[0] * X[2] + 1, P.c(1)]])
    S2i, S2d = adj2(S2), mdag(S2)
    T4 = blk(S2, mz(2, 2), mz(2, 2), adj2(S2d)); T4i = blk(S2i, mz(2, 2), mz(2, 2), S2d)
    T, Ti = mat(T4, pt), mat(T4i, pt); dT = [mat(md(T4, a), pt) for a in range(4)]
    gUt = [nmm(nmm(T, mat(gU[a], pt)), Ti) for a in range(4)]
    gLt = [[[x * ETA[a] for x in r] for r in gUt[a]] for a in range(4)]
    gUUt = {(b, c): [[x * Fr(1, 2) for x in r] for r in comm2(gUt[b], gUt[c])] for b in range(4) for c in range(4)}
    gLLt = {(b, c): [[x * Fr(1, 2) for x in r] for r in comm2(gLt[b], gLt[c])] for b in range(4) for c in range(4)}
    gamT = [[[x + y for x, y in zip(r, s)] for r, s in zip(nmm(nmm(T, gamN[a]), Ti), nmm(dT[a], Ti))] for a in range(4)]
    ok7c = ok7p = True; atrue = {}
    for a, b, c in product(range(4), range(4), range(4)):
        t = tr4(nmm(gLLt[(b, c)], gamT[a])) * Fr(-1, 4) / gcst
        atrue[(a, b, c)] = t
        corr = G(aa[a][b][c]) + tr4(nmm(gLLt[(b, c)], nmm(dT[a], Ti))) * Fr(-1, 4) / gcst
        prnt = G(aa[a][b][c]) - tr4(nmm(gLLt[(b, c)], nmm(T, mat(md(T4i, a), pt)))) / gcst
        ok7c &= corr == t; ok7p &= prnt == t
    rebuilt = all(nzero([[x - y for x, y in zip(r, s)] for r, s in zip(
        [[sum((gUUt[(b, c)][i][j] * atrue[(a, b, c)] * gcst / 2 for b in range(4) for c in range(4)), G(0)) for j in range(4)] for i in range(4)],
        gamT[a])]) for a in range(4))
    check("P07 (4.32) as printed wrong; -(1/(4g)) tr[gamma'_bc (d S) S^-1] right", rebuilt and ok7c and not ok7p,
          f"rebuilt {rebuilt}, corrected {ok7c}, printed {ok7p}")

    # P08, P09
    gLp = [mat(gL[b], pt) for b in range(4)]; gUp = [mat(gU[e], pt) for e in range(4)]
    dgL = [[mat(md(gL[b], a), pt) for a in range(4)] for b in range(4)]
    Cd = {}; span = okc = okp = True
    for a, b in product(range(4), range(4)):
        lhs = [[x - y for x, y in zip(r, s)] for r, s in zip(dgL[b][a], comm2(gamN[a], gLp[b]))]
        rec = [[G(0)] * 4 for _ in range(4)]
        for e in range(4):
            Cd[(b, a, e)] = tr4(nmm(lhs, gUp[e])) * Fr(1, 4)
            rec = [[x + y * Cd[(b, a, e)] for x, y in zip(r, s)] for r, s in zip(rec, gLp[e])]
            am = G(aa[a][b][e] * ETA[e]); trt = tr4(nmm(dgL[b][a], gUp[e]))
            okc &= (am * 2 * gcst + trt * Fr(1, 4)) == Cd[(b, a, e)]
            okp &= (am * gcst + trt * Fr(1, 2)) == Cd[(b, a, e)]
        span &= nzero([[x - y for x, y in zip(r, s)] for r, s in zip(rec, lhs)])
    check("P08 (4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs", span and okc and not okp,
          f"projection exact {span}, corrected {okc}, printed {okp}")
    low = lambda b, a, e: Cd[(b, a, e)] * ETA[e]
    anti = all((low(b, a, e) + low(e, a, b)).iszero() for a, b, e in product(range(4), range(4), range(4)))
    trc = all(sum((Cd[(f, e, f)] for f in range(4)), G(0)).iszero() for e in range(4))
    check("P09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0", anti and trc, "for the C of P08")

    # P10 (4.43): metric polynomial, torsion, linear solve at the point
    metc = {(0, 0): 1 + X[0] * Fr(1, 3) + X[1] * X[1] * Fr(1, 5), (0, 1): X[2] * Fr(1, 7), (0, 3): X[3] * Fr(1, 11),
            (1, 1): -1 + X[0] * X[3] * Fr(1, 2), (1, 2): X[1] * Fr(1, 9), (2, 2): -1 - X[2] * Fr(1, 4),
            (2, 3): X[0] * Fr(1, 13), (3, 3): -1 + X[1] * X[2] * Fr(1, 3)}
    gmet = [[pc(metc.get((min(i, j), max(i, j)), P())) for j in range(4)] for i in range(4)]
    p2 = [Fr(1, 2), Fr(-1, 3), Fr(1, 5), Fr(2, 7)]
    dg = lambda n, i, j: gmet[i][j].d(n).at(p2).re
    tl = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for n in range(m + 1, 4):
            for s in range(4):
                v = (5 * m + 3 * n + 7 * s) % 9 - 4
                tl[m][n][s], tl[n][m][s] = Fr(v), Fr(-v)
    idx = lambda m, n, s: 16 * m + 4 * n + s
    rows = []
    for n, rr, s in product(range(4), range(4), range(4)):
        row = [Fr(0)] * 65; row[idx(rr, n, s)] += 1; row[idx(s, n, rr)] += 1; row[64] = dg(n, rr, s); rows.append(row)
    for m, n, s in product(range(4), range(4), range(4)):
        row = [Fr(0)] * 65; row[idx(m, n, s)] += 1; row[idx(n, m, s)] -= 1; row[64] = tl[m][n][s]; rows.append(row)
    rk, piv = 0, []
    for c in range(64):
        p_ = next((i for i in range(rk, len(rows)) if rows[i][c] != 0), None)
        if p_ is None:
            continue
        rows[rk], rows[p_] = rows[p_], rows[rk]
        f = rows[rk][c]; rows[rk] = [x / f for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c] != 0:
                g_ = rows[i][c]; rows[i] = [x - g_ * y for x, y in zip(rows[i], rows[rk])]
        piv.append(c); rk += 1
    unique = len(piv) == 64 and all(rows[i][64] == 0 for i in range(rk, len(rows)))
    sol = [Fr(0)] * 64
    for r_, c in enumerate(piv):
        sol[c] = rows[r_][64]
    ok10 = unique and all((sol[idx(m, n, s)] + sol[idx(n, m, s)]) / 2 ==
                          (dg(n, s, m) + dg(m, n, s) - dg(s, m, n) + tl[n][s][m] + tl[m][s][n]) / 2
                          for m, n, s in product(range(4), range(4), range(4)))
    check("P10 (4.43) symmetric part of a metric connection with torsion, as printed", ok10, "unique solution")

    # P11 (4.45)-(4.46) as polynomial identities
    gs = [[[P.c((m + 2 * n + 3 * s) % 5 - 2) + X[(m + n + s) % 4] * Fr((3 * m + n + s) % 4 - 1, 2)
            for s in range(4)] for n in range(4)] for m in range(4)]
    vv = [P.c(s + 1) + X[0] * X[2] * Fr(1, 2) - s * X[1] * X[3] + X[2] * X[2] * Fr(1, 3) for s in range(4)]
    W = [[vv[r_].d(n) - sum((gs[r_][n][s] * vv[s] for s in range(4)), P()) for r_ in range(4)] for n in range(4)]
    DW = lambda m, n, r_: W[n][r_].d(m) - sum((gs[n][m][s] * W[s][r_] for s in range(4)), P()) - sum((gs[r_][m][s] * W[n][s] for s in range(4)), P())
    Rp = lambda m, n, r_, s: gs[r_][m][s].d(n) - gs[r_][n][s].d(m) + sum((gs[r_][m][l] * gs[l][n][s] - gs[r_][n][l] * gs[l][m][s] for l in range(4)), P())
    ok11 = all((DW(m, n, r_) - DW(n, m, r_) - sum((Rp(m, n, r_, s) * vv[s] + (gs[m][n][s] - gs[n][m][s]) * W[s][r_] for s in range(4)), P())).iszero()
               for m, n, r_ in product(range(4), range(4), range(4)))
    check("P11 (4.45)-(4.46) as printed, as polynomial identities", ok11, "64 components")

    # P12: unipotent polynomial tetrad e = 1 + N (N strictly upper triangular), spin connection omega linear
    N = mz(4, 4)
    for a in range(4):
        for rho in range(a + 1, 4):
            N[a][rho] = X[(a + rho) % 4] * Fr((a + 2 * rho) % 5 - 2, 7) + Fr(1, 5)
    e = ma(mid(4), N)
    N2 = mm(N, N); N3 = mm(N2, N)
    ei = ma(ms(mid(4), N), ms(N2, N3))      # (1 + N)^-1 = 1 - N + N^2 - N^3 (N^4 = 0); ei[rho][a] = e_a^rho
    inv_ok = miszero(ms(mm(e, ei), mid(4)))
    om = [[[P() for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for a in range(4):
            for b in range(a + 1, 4):
                v = P.c((mu + 3 * a + 5 * b) % 7 - 3) + X[(mu + a + b) % 4] * ((2 * mu + a + b) % 5 - 2)
                om[mu][a][b], om[mu][b][a] = v, -v
    g0U = g0; g0L = [msc(g0U[a], ETA[a]) for a in range(4)]
    gUUc = lambda a, b: msc(ms(mm(g0U[a], g0U[b]), mm(g0U[b], g0U[a])), Fr(1, 2))
    Gaff = [[[sum((ei[s][a] * (e[a][rho].d(mu) + sum((om[mu][a][b] * ETA[a] * e[b][rho] for b in range(4)), P())) for a in range(4)), P())
              for s in range(4)] for mu in range(4)] for rho in range(4)]
    Gsp = [msc(sum_m([msc(gUUc(a, b), om[mu][a][b]) for a in range(4) for b in range(4)]), Fr(-1, 4)) for mu in range(4)]
    gco = [sum_m([msc(g0L[a], e[a][rho]) for a in range(4)]) for rho in range(4)]
    dgam0 = all(miszero(ms(ms(md(gco[rho], mu), ms(mm(Gsp[mu], gco[rho]), mm(gco[rho], Gsp[mu]))),
                           sum_m([msc(gco[s], Gaff[rho][mu][s]) for s in range(4)]))) for mu in range(4) for rho in range(4))
    p3 = [Fr(1, 3), Fr(-1, 4), Fr(2, 5), Fr(1, 6)]
    gmv = [[sum((e[a][r_] * ETA[a] * e[a][s] for a in range(4)), P()).at(p3) for s in range(4)] for r_ in range(4)]
    gmi = numinv(gmv)
    gcoN = [mat(gco[s], p3) for s in range(4)]
    gup = [[[sum((gcoN[s][i][j] * gmi[r_][s] for s in range(4)), G(0)) for j in range(4)] for i in range(4)] for r_ in range(4)]
    gcoUU = lambda a, b: [[x * Fr(1, 2) for x in r] for r in comm2(gup[a], gup[b])]
    ok12 = half_fails = True
    for m0, n0 in ((0, 2), (0, 3), (1, 2), (1, 3)):
        omg = mat(ma(ms(md(Gsp[m0], n0), md(Gsp[n0], m0)), ms(mm(Gsp[m0], Gsp[n0]), mm(Gsp[n0], Gsp[m0]))), p3)
        Rr = lambda r_, s: (Gaff[r_][m0][s].d(n0) - Gaff[r_][n0][s].d(m0) +
                            sum((Gaff[r_][m0][l] * Gaff[l][n0][s] - Gaff[r_][n0][l] * Gaff[l][m0][s] for l in range(4)), P())).at(p3)
        Rl = [[sum((Rr(r_, s2) * gmv[s2][s] for s2 in range(4)), G(0)) for s in range(4)] for r_ in range(4)]
        rhs = [[sum((gcoUU(r_, s)[i][j] * Rl[r_][s] for r_ in range(4) for s in range(4)), G(0)) for j in range(4)] for i in range(4)]
        ok12 &= nzero([[x - y * Fr(1, 4) for x, y in zip(r, q)] for r, q in zip(omg, rhs)])
        half_fails &= not nzero([[x - y * Fr(1, 2) for x, y in zip(r, q)] for r, q in zip(omg, rhs)])
    check("P12 (4.47)-(4.48): Gamma_mu = -(1/4) omega gamma; curvature factor 1/4 with the full sum",
          inv_ok and dgam0 and ok12 and half_fails, f"D gamma = 0 {dgam0}, factor 1/4 {ok12}, factor 1/2 fails {half_fails}")

    lines.append(f"verdict: {total - fails} of {total} checks pass: {'ALL PASS' if fails == 0 else str(fails) + ' FAILED'}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(out, "w", encoding="utf-8") as f:
        f.write(text)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "lord_python.txt"))
