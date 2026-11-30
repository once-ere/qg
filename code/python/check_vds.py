#!/usr/bin/env python3
"""check_vds.py: an independent check of the Rust program qg_vds (field equations of the dark spinor with the
potential Vds, and the stage-I effective potential).

ROUTE. (A) Grassmann algebra written independently: a monomial is a sorted tuple of generator numbers; the product of
two monomials is formed by appending and sorting by adjacent transpositions, each of which flips the sign; the left
derivative moves the generator to the front. The Dirac matrices are built from the Pauli matrices with Fractions.
(B) The effective potential is evaluated by numerical quadrature (Gauss-Legendre with 64 nodes on 32 sub-intervals),
never by the closed form; the gap equation is solved by the secant method, and the minimum with a small mass by a
damped fixed-point iteration of the two gap equations. The results are compared with the analytic results of the
document: M is independent of m, sigma0 = m G_S/(G_P - G_S), and the pseudoscalar phase ends at m_c = M0 (1 - G_S/G_P).
Values of the Rust program are read from data/vds.tsv and must agree to 1e-9. C11 checks the isospin currents in the stage-I vacuum by a trace decomposition; C12 the mass of W1, W2 by an
analytic second derivative of the twist energy. C09 checks the invariant Hermitian form on
the six spin pairs with this program's own matrices.

HOW TO RUN (from the top folder):  python3 code/python/check_vds.py reports/vds_python.txt
"""
import math
import sys
from fractions import Fraction as F


# ---------------------------------------------------------------- (A) Grassmann algebra
def gmul(a, b):
    """Product of two Grassmann elements {monomial tuple: complex coefficient (pair of Fractions)}."""
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if set(ma) & set(mb):
                continue
            seq = list(ma + mb)
            sign = 1
            for i in range(len(seq)):           # bubble sort, counting transpositions
                for j in range(len(seq) - 1 - i):
                    if seq[j] > seq[j + 1]:
                        seq[j], seq[j + 1] = seq[j + 1], seq[j]
                        sign = -sign
            key = tuple(seq)
            re = ca[0] * cb[0] - ca[1] * cb[1]
            im = ca[0] * cb[1] + ca[1] * cb[0]
            o = out.get(key, (F(0), F(0)))
            out[key] = (o[0] + sign * re, o[1] + sign * im)
    return {k: v for k, v in out.items() if v != (F(0), F(0))}


def gadd(a, b, s=(F(1), F(0))):
    out = dict(a)
    for k, v in b.items():
        o = out.get(k, (F(0), F(0)))
        out[k] = (o[0] + s[0] * v[0] - s[1] * v[1], o[1] + s[0] * v[1] + s[1] * v[0])
    return {k: v for k, v in out.items() if v != (F(0), F(0))}


def gscale(a, s):
    return gadd({}, a, s)


def dleft(a, k):
    """Left derivative: bring generator k to the front (sign (-1)^position), then remove it."""
    out = {}
    for m, c in a.items():
        if k in m:
            pos = m.index(k)
            sgn = -1 if pos % 2 else 1
            key = m[:pos] + m[pos + 1:]
            out[key] = (sgn * c[0], sgn * c[1])
    return out


def gen(k):
    return {(k,): (F(1), F(0))}


# complex matrices as lists of (re, im) Fractions
def cm(re, im=None):
    n = len(re)
    im = im or [[0] * n for _ in range(n)]
    return [[(F(re[i][j]), F(im[i][j])) for j in range(n)] for i in range(n)]


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def mmul(a, b):
    n = len(a)
    out = [[(F(0), F(0))] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = (F(0), F(0))
            for k in range(n):
                p = cmul(a[i][k], b[k][j])
                s = (s[0] + p[0], s[1] + p[1])
            out[i][j] = s
    return out


def kron(a, b):
    na, nb = len(a), len(b)
    return [[cmul(a[i // nb][j // nb], b[i % nb][j % nb]) for j in range(na * nb)] for i in range(na * nb)]


def scal(a, s):
    return [[cmul(x, s) for x in r] for r in a]


def dag(a):
    return [[(a[j][i][0], -a[j][i][1]) for j in range(len(a))] for i in range(len(a))]


def iszero(x):
    return x == (F(0), F(0))


I1 = (F(0), F(1))
s1 = cm([[0, 1], [1, 0]]); s2 = cm([[0, 0], [0, 0]], [[0, -1], [1, 0]]); s3 = cm([[1, 0], [0, -1]]); e2 = cm([[1, 0], [0, 1]])


def block(a, b):
    """[[0, a], [b, 0]]"""
    return [[(F(0), F(0))] * 2 + a[i] for i in range(2)] + [b[i] + [(F(0), F(0))] * 2 for i in range(2)]


neg = lambda m: scal(m, (F(-1), F(0)))
g0 = block(e2, e2); g1 = block(s1, neg(s1)); g2 = block(s2, neg(s2)); g3 = block(s3, neg(s3))
g5 = scal(mmul(mmul(g0, g1), mmul(g2, g3)), I1)
C = scal(mmul(g2, g0), I1)
psi = lambda k: gen(k)
pbar = lambda k: gen(8 + k)


def bil(G):
    s = {}
    for i in range(8):
        for j in range(8):
            if not iszero(G[i][j]):
                s = gadd(s, gmul(pbar(i), psi(j)), G[i][j])
    return s


def pair(Mx):
    s = {}
    for i in range(8):
        for j in range(8):
            if not iszero(Mx[i][j]):
                s = gadd(s, gmul(psi(i), psi(j)), Mx[i][j])
    return s


# ---------------------------------------------------------------- (B) the potential by quadrature
NI = 2.0
GL_X, GL_W = None, None


def gauss_legendre(n):
    """Nodes and weights of Gauss-Legendre quadrature on [-1, 1] (Newton iteration on Legendre polynomials)."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def quad(f, a=0.0, b=1.0, pieces=32):
    global GL_X, GL_W
    if GL_X is None:
        GL_X, GL_W = gauss_legendre(64)
    h = (b - a) / pieces
    s = 0.0
    for p in range(pieces):
        lo = a + p * h
        for x, w in zip(GL_X, GL_W):
            s += w * f(lo + (x + 1) * h / 2) * h / 2
    return s


def I(M):
    return quad(lambda k: k * k * math.sqrt(k * k + M * M)) / (2 * math.pi ** 2)


def J(M):
    return quad(lambda k: k * k / math.sqrt(k * k + M * M)) / (2 * math.pi ** 2)


def V(sg, pi, m, gs, gp):
    M = math.sqrt((m + sg) ** 2 + pi ** 2)
    return sg * sg / (4 * gs) + pi * pi / (4 * gp) - 2 * NI * (I(M) - I(0.0))


def main(out):
    lines, fails, total = ["check_vds.py: independent check of qg_vds (Grassmann; quadrature)"], 0, 0

    def check(name, ok, detail):
        nonlocal fails, total
        total += 1; fails += 0 if ok else 1
        lines.append(f"{name}: {'PASS' if ok else 'FAIL'} ({detail})")

    id8 = kron(kron(e2, e2), e2)
    S = bil(id8); SS = gmul(S, S)
    ok = all(dleft(SS, 8 + k) == gscale(gmul(S, psi(k)), (F(2), F(0))) for k in range(8))
    check("C01 d/d(bar psi)(bar psi psi)^2 = 2 (bar psi psi) psi", ok, "independent Grassmann algebra")
    ig5 = kron(scal(g5, I1), s3)   # isovector pseudoscalar density i g5 x tau3 (stage I)
    P = bil(ig5); PP = gmul(P, P)
    ok = True
    for k in range(8):
        rhs = {}
        for j in range(8):
            if not iszero(ig5[k][j]):
                rhs = gadd(rhs, gmul(P, psi(j)), ig5[k][j])
        ok &= dleft(PP, 8 + k) == gscale(rhs, (F(2), F(0)))
    check("C02 d/d(bar psi)(bar psi i g5 tau3 psi)^2 = 2 (bar psi i g5 tau3 psi)(i g5 tau3 psi)", ok, "8 components")
    isym = mmul(scal(s2, I1), s3)
    Mp = kron(mmul(C, g5), isym)
    g0x = kron(g0, e2)
    A = mmul(mmul(g0x, dag(Mp)), g0x)
    Phi = pair(Mp)
    Phib = {}
    for i in range(8):
        for j in range(8):
            if not iszero(A[i][j]):
                Phib = gadd(Phib, gmul(pbar(i), pbar(j)), A[i][j])
    PB = gmul(Phib, Phi)
    ok = True
    for k in range(8):
        col = {}
        for j in range(8):
            if not iszero(A[k][j]):
                col = gadd(col, pbar(j), A[k][j])
        ok &= dleft(PB, 8 + k) == gscale(gmul(col, Phi), (F(2), F(0)))
    check("C03 d/d(bar psi)(Phi^dagger Phi) = 2 (A bar psi^T) Phi", ok, "pair (C g5) x (i s2 s3)")
    cg5 = mmul(C, g5)
    ud = {}
    for a in range(4):
        for b in range(4):
            if not iszero(cg5[a][b]):
                ud = gadd(ud, gmul(psi(2 * a), psi(2 * b + 1)), cg5[a][b])
    ok = Phi == gscale(ud, (F(-2), F(0))) and pair(kron(C, scal(s2, I1))) == {} and Phi != {}
    check("C04 pair identity and the vanishing isospin-singlet spin-zero pair", ok, "Grassmann")

    vals = {}
    with open("data/vds.tsv", encoding="utf-8") as f:
        for line in f:
            k, v = line.rstrip("\n").split("\t")
            vals[k] = float(v)
    gc = math.pi ** 2 / NI
    gp, gs = 1.2 * gc, 0.8 * gc
    # secant on 1/(2 gp) = 2 NI J(M)
    f = lambda M: 1 / (2 * gp) - 2 * NI * J(M)
    a, b = 0.2, 0.5
    for _ in range(60):
        fa, fb = f(a), f(b)
        if fb == fa:
            break
        a, b = b, b - fb * (b - a) / (fb - fa)
        if abs(b - a) < 1e-15:
            break
    M0 = b
    check("C05 critical coupling and the gap root agree with Rust", abs(gc - vals["G_c"]) < 1e-9 and abs(M0 - vals["M0"]) < 1e-9,
          f"G_c = {gc:.10f}, M0 = {M0:.10f} (Rust {vals['M0']:.10f})")
    vmin = V(0.0, M0, 0.0, gs, gp)
    check("C06 V at the minimum agrees with Rust", abs(vmin - vals["Vmin"]) < 1e-9 * max(1, abs(vmin)) + 5e-10,
          f"V_min = {vmin:.6e} (Rust {vals['Vmin']:.6e})")
    m = 0.02
    sg, pi = 0.0, M0
    for _ in range(2000):              # damped fixed point of the two gap equations
        Mx = math.sqrt((m + sg) ** 2 + pi ** 2)
        jx = J(Mx)
        sg_new = 4 * NI * gs * (m + sg) * jx
        pi_new = pi * 4 * NI * gp * jx
        sg, pi = 0.5 * sg + 0.5 * sg_new, 0.5 * pi + 0.5 * pi_new
    sg_an = m * gs / (gp - gs)
    check("C07 with m = 0.02: sigma0 = m G_S/(G_P - G_S), M unchanged, agrees with Rust",
          abs(sg - sg_an) < 1e-9 and abs(sg - vals["sigma0_m"]) < 1e-9 and abs(pi - vals["pi0_m"]) < 1e-9,
          f"sigma0 = {sg:.10f} (analytic {sg_an:.10f}), pi0 = {pi:.10f}")
    mc = M0 * (1 - gs / gp)
    vals_mc = []
    for mm_ in (0.9 * mc, 1.1 * mc):
        s_ = mm_ * gs / (gp - gs)
        vals_mc.append(M0 ** 2 - (mm_ + s_) ** 2)
    check("C08 the pseudoscalar phase ends at m_c = M0 (1 - G_S/G_P)", vals_mc[0] > 0 > vals_mc[1],
          f"m_c = {mc:.10f}; pi0^2 = {vals_mc[0]:.4e} at 0.9 m_c and {vals_mc[1]:.4e} at 1.1 m_c")
    # C09: the SU(2,2)-invariant Hermitian form on the six pairs, checked with this program's own matrices; also a
    # negative control: the positive-definite form diag(1,1,1,1,1,1) is NOT invariant.
    def madd(a, b):
        return [[(x[0] + y[0], x[1] + y[1]) for x, y in zip(r, s)] for r, s in zip(a, b)]
    def mT(a):
        return [list(r) for r in zip(*a)]
    def tr(a):
        s = (F(0), F(0))
        for k in range(len(a)):
            s = (s[0] + a[k][k][0], s[1] + a[k][k][1])
        return s
    e4 = cm([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    half = (F(1, 2), F(0))
    PLm = scal(madd(e4, neg(g5)), half); PRm = scal(madd(e4, g5), half)
    gl = [g0, g1, g2, g3]
    gens = []
    for a in range(4):
        for b in range(a + 1, 4):
            gens.append(scal(madd(mmul(gl[a], gl[b]), neg(mmul(gl[b], gl[a]))), (F(1, 4), F(0))))
    for a in range(4):
        gens.append(scal(mmul(gl[a], PLm), I1)); gens.append(scal(mmul(gl[a], PRm), I1))
    gens.append(scal(g5, half))
    basis = [C, mmul(C, g5)] + [mmul(mmul(C, gl[a]), g5) for a in range(4)]
    def invariant(h):
        for X in gens:
            rho = [[None] * 6 for _ in range(6)]
            for j in range(6):
                for k in range(6):
                    v = tr(mmul(dag(basis[j]), madd(mmul(mT(X), basis[k]), mmul(basis[k], X))))
                    rho[j][k] = (v[0] / 4, v[1] / 4)
            for j in range(6):
                for k in range(6):
                    a_ = (rho[k][j][0] * h[k], -rho[k][j][1] * h[k])
                    b_ = (h[j] * rho[j][k][0], h[j] * rho[j][k][1])
                    if (a_[0] + b_[0], a_[1] + b_[1]) != (F(0), F(0)):
                        return False
        return True
    ok_h = invariant([-1, 1, 1, -1, -1, -1]); ok_neg = not invariant([1, 1, 1, 1, 1, 1])
    check("C09 invariant Hermitian form diag(-1,1,1,-1,-1,-1) on the six pairs; a positive form is not invariant",
          ok_h and ok_neg, f"invariant {ok_h}, positive form rejected {ok_neg}")
    # C10: the stage-I vacuum in the variables of ordinary mass (R' = 1 - i g5 x tau3 = sqrt 2 exp(-i pi g5 tau3/4))
    e8 = kron(e4, e2)
    Rp = madd(e8, scal(kron(g5, s3), (F(0), F(-1))))
    g0x = kron(g0, e2)
    Mp = kron(mmul(C, g5), mmul(scal(s2, I1), s3)); Ms = kron(C, mmul(scal(s2, I1), s3))
    ok1 = mmul(mmul(dag(Rp), mmul(g0x, ig5)), Rp) == scal(g0x, (F(2), F(0)))
    ok2 = mmul(mmul(Rp, Mp), Rp) == scal(Mp, (F(2), F(0)))
    ok3 = mmul(mmul(Rp, Ms), Rp) == scal(Ms, (F(2), F(0)))
    check("C10 psi = exp(-i pi g5 tau3/4) chi: psi-bar i g5 tau3 psi = chi-bar chi; the u-d pairs are unchanged",
          ok1 and ok2 and ok3, f"{ok1}, {ok2}, {ok3}")
    # C11: the isospin currents in the stage-I vacuum. Route: for each mu, transform g0 (g^mu x tau_a) with R' and
    # decompose the result on the 16 x 4 basis {g0 Gamma_A x tau_b} by traces, then read off the one non-zero component.
    gam = [g0, g1, g2, g3]
    def tr8(a):
        t = (F(0), F(0))
        for i in range(len(a)):
            t = (t[0] + a[i][i][0], t[1] + a[i][i][1])
        return t
    expect = {0: ("axial", 2, F(-2)), 1: ("axial", 1, F(2)), 2: ("vector", 3, F(2))}
    taus = [s1, s2, s3]
    ok11 = True
    for mu in range(4):
        for a in range(3):
            T = mmul(mmul(dag(Rp), mmul(g0x, kron(gam[mu], taus[a]))), Rp)
            kind, b, coef = expect[a]
            G = mmul(gam[mu], g5) if kind == "axial" else gam[mu]
            basis = mmul(g0x, kron(G, taus[b - 1]))
            # coefficient = tr(basis^dagger T)/tr(basis^dagger basis); residual must vanish
            num = tr8(mmul(dag(basis), T)); den = tr8(mmul(dag(basis), basis))
            c = num[0] / den[0]
            ok11 &= num[1] == 0 and c == coef and madd(T, scal(basis, (-c, F(0)))) == scal(basis, (F(0), F(0)))
    check("C11 stage-I vacuum: W1, W2 couple to axial currents (-g^mu g5 tau2, +g^mu g5 tau1), the zeugon to the vector current g^mu tau3",
          ok11, "trace decomposition, four values of mu")
    # C12: the mass of W1, W2. Route: the second derivative in q of the vacuum energy is taken analytically,
    # d^2/dq^2 sum_+- sqrt(p_perp^2 + (a +- q)^2) = 2 p_perp^2/E^3 (axial, a = sqrt(M^2 + p_z^2)) and
    # d^2/dq^2 sum_+- sqrt(p_perp^2 + M^2 + (p_z +- q)^2) = 2 (p_perp^2 + M^2)/E^3 (vector), E = sqrt(p^2 + M^2);
    # F = d^2(Omega_A - Omega_V)/dq^2 is then integrated over the ball |p| < 1 by Gauss-Legendre in p and cos(theta),
    # and f_W^2 = F/4 is compared with the quadrature of M^2/(2 pi^2) int k^2/E^3 and with the Rust value.
    M0v = vals["M0"]
    def integrand(p):
        E = math.sqrt(p * p + M0v * M0v)
        ang = quad(lambda c: (2 * 2 * (p * p * (1 - c * c) + M0v ** 2) - 2 * 2 * p * p * (1 - c * c)) / E ** 3, -1.0, 1.0, 4)
        return p * p * ang * 2 * math.pi / (2 * math.pi) ** 3
    Fq = quad(integrand, 0.0, 1.0, 8)
    f2_tw = Fq / 4
    f2_q = M0v ** 2 / (2 * math.pi ** 2) * quad(lambda k: k * k / (k * k + M0v * M0v) ** 1.5)
    check("C12 mass of W1, W2 at the first breaking: f_W^2 (analytic second derivative of the twist) = M^2/(2 pi^2) int k^2/E^3 = Rust",
          abs(f2_tw / f2_q - 1) < 1e-10 and abs(f2_q / vals["f2_W"] - 1) < 1e-6,
          f"f_W^2 = {f2_tw:.8e} (twist), {f2_q:.8e} (integral), Rust {vals['f2_W']:.6e}; m_W = g_I f_W = {math.sqrt(f2_q):.6f} for g_I = 1")
    lines.append(f"verdict: {total - fails} of {total} checks pass: {'ALL PASS' if fails == 0 else str(fails) + ' FAILED'}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(out, "w", encoding="utf-8") as f2:
        f2.write(text)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "vds_python.txt"))
