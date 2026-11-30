#!/usr/bin/env python3
"""check_superfluid.py: an independent check of the Rust program qg_superfluid (stage II: the spin-zero superfluid of
dark spinors by the Hubbard-Stratonovich (HS), Cornwall-Jackiw-Tomboulis (CJT) and Kohn-Sham (KS) methods).

ROUTE. (1) The Nambu-Gorkov (BdG) spectrum is checked without diagonalization: for each claimed eigenvalue E the
null space of (H_BdG - E) is measured by Gaussian elimination with pivoting, and its dimension must be the claimed
multiplicity 4. (2) Momentum integrals use Gauss-Legendre quadrature on sub-intervals (Rust uses Simpson's rule).
(3) The gap equation is solved by Newton's method. (4) The identity Omega_HS - Gamma_CJT = (Delta + G F)^2 / G is
checked at several Delta. (5) The KS equation with lambda is solved by the secant method. Values of the Rust program
are read from data/superfluid.tsv.

HOW TO RUN (from the top folder):  python3 code/python/check_superfluid.py reports/superfluid_python.txt
"""
import math
import sys


def gl(n):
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
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GX, GW = gl(40)


def integ(f, a, b, pieces):
    h = (b - a) / pieces
    s = 0.0
    for p in range(pieces):
        lo = a + p * h
        for x, w in zip(GX, GW):
            s += w * f(lo + (x + 1) * h / 2) * h / 2
    return s


def sumk(f, M, mu):
    kf = math.sqrt(mu * mu - M * M) if mu > M else 0.0
    g = lambda k: k * k * f(k)
    if kf > 0:
        a1, b1 = max(kf - 0.05, 0.0), min(kf + 0.05, 1.0)
        s = integ(g, 0.0, a1, 40) + integ(g, a1, b1, 200) + integ(g, b1, 1.0, 40)
    else:
        s = integ(g, 0.0, 1.0, 80)
    return s / (2 * math.pi ** 2)


def main(out):
    lines, fails, total = ["check_superfluid.py: independent check of qg_superfluid"], 0, 0

    def check(name, ok, detail):
        nonlocal fails, total
        total += 1; fails += 0 if ok else 1
        lines.append(f"{name}: {'PASS' if ok else 'FAIL'} ({detail})")

    vals = {}
    for line in open("data/superfluid.tsv", encoding="utf-8"):
        k, v = line.rstrip("\n").split("\t")
        vals[k] = float(v)
    M, mu, G = vals["M"], vals["mu"], vals["G"]
    eps = lambda k: math.sqrt(k * k + M * M)
    Em = lambda k, d: math.sqrt((eps(k) - mu) ** 2 + 4 * d * d)
    Ep = lambda k, d: math.sqrt((eps(k) + mu) ** 2 + 4 * d * d)

    # (1) BdG matrix built from Pauli matrices with complex numbers; null spaces by elimination
    s0 = [[1, 0], [0, 1]]; s1 = [[0, 1], [1, 0]]; s2 = [[0, -1j], [1j, 0]]; s3 = [[1, 0], [0, -1]]
    def mm(a, b): return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]
    def kron(a, b):
        nb = len(b)
        return [[a[i // nb][j // nb] * b[i % nb][j % nb] for j in range(len(a) * nb)] for i in range(len(a) * nb)]
    def blk(a, b):
        return [[0, 0] + a[i] for i in range(2)] + [b[i] + [0, 0] for i in range(2)]
    neg = lambda m: [[-x for x in r] for r in m]
    g0 = blk(s0, s0); g1 = blk(s1, neg(s1)); g2 = blk(s2, neg(s2)); g3 = blk(s3, neg(s3))
    g5 = [[1j * x for x in r] for r in mm(mm(g0, g1), mm(g2, g3))]
    C = [[1j * x for x in r] for r in mm(g2, g0)]
    K = kron(mm(C, g5), mm([[1j * x for x in r] for r in s2], s3))
    alpha = [mm(g0, g1), mm(g0, g2), mm(g0, g3)]
    def h_of(kv):
        h = [[M * g0[i][j] - (mu if i == j else 0) + sum(kv[a] * alpha[a][i][j] for a in range(3)) for j in range(4)] for i in range(4)]
        return kron(h, s0)
    def bdg(kv, d):
        h = h_of(kv); hm = h_of([-x for x in kv])
        Kd = [[complex(K[j][i]).conjugate() for j in range(8)] for i in range(8)]
        B = [[0j] * 16 for _ in range(16)]
        for i in range(8):
            for j in range(8):
                B[i][j] = h[i][j]; B[i][j + 8] = 2 * d * Kd[i][j]; B[i + 8][j] = 2 * d * K[i][j]; B[i + 8][j + 8] = -hm[j][i]
        return B
    def null_dim(A, tol=1e-9):
        A = [list(r) for r in A]; n = len(A); r = 0
        for c in range(n):
            if r >= n:
                break
            piv = max(range(r, n), key=lambda i: abs(A[i][c]))
            if abs(A[piv][c]) < tol:
                continue
            A[r], A[piv] = A[piv], A[r]
            for i in range(r + 1, n):
                f = A[i][c] / A[r][c]
                for k in range(c, n):
                    A[i][k] -= f * A[r][k]
            r += 1
        return n - r
    d = 0.07; ok = True; info = []
    for kk in (0.1, 0.3, 0.47, 0.9):
        kv = [kk / 3, 2 * kk / 3, 2 * kk / 3]
        B = bdg(kv, d)
        for E in (Em(kk, d), Ep(kk, d)):
            A = [[B[i][j] - (E if i == j else 0) for j in range(16)] for i in range(16)]
            nd = null_dim(A)
            ok &= nd == 4
            info.append(nd)
    check("P01 H_BdG - E has a 4-dimensional null space for E = E_- and E = E_+ (no diagonalization)", ok, f"null-space dimensions {info}")

    sinv = lambda dd: sumk(lambda k: 1 / Em(k, dd) + 1 / Ep(k, dd), M, mu)
    Eg = lambda dd: -2 * sumk(lambda k: (Em(k, dd) - abs(eps(k) - mu)) + (Ep(k, dd) - (eps(k) + mu)), M, mu)
    F = lambda dd: -4 * dd * sinv(dd)
    om = lambda dd: dd * dd / G + Eg(dd)
    cjt = lambda dd: Eg(dd) - 2 * dd * F(dd) - G * F(dd) ** 2
    D = 0.08
    for _ in range(50):
        f = 1 / G - 4 * sinv(D)
        df = (-(4 * sinv(D + 1e-6)) + 4 * sinv(D - 1e-6)) / 2e-6
        step = f / df
        D -= step
        if abs(step) < 1e-14:
            break
    check("P02 gap equation (Newton, Gauss-Legendre) agrees with Rust", abs(D - vals["Delta0"]) < 1e-7 and abs(om(D) - vals["Omega0"]) < 1e-8,
          f"Delta0 = {D:.8f} (Rust {vals['Delta0']:.8f}), Omega = {om(D):.6e} (Rust {vals['Omega0']:.6e})")
    ok = all(abs((om(x) - cjt(x)) - (x + G * F(x)) ** 2 / G) < 1e-12 for x in (0.02, 0.05, 0.09, 0.15, 0.25))
    check("P03 Omega_HS - Gamma_CJT = (Delta + G F)^2 / G", ok and abs(om(D) - cjt(D)) < 1e-10, "five values of Delta")
    kf = math.sqrt(mu * mu - M * M)
    check("P04 lowest quasiparticle energy 2 Delta0 at k_F = sqrt(mu^2 - M^2)", abs(Em(kf, D) - 2 * D) < 1e-15 and abs(2 * D - vals["gap"]) < 2e-7,
          f"k_F = {kf:.8f}, gap = {2 * D:.8f}")
    lam = vals["lambda_KS"]
    g = lambda dd: dd - (-G * F(dd) + 2 * lam * F(dd) ** 3)
    a, b = 0.05, 0.09
    for _ in range(60):
        fa, fb = g(a), g(b)
        if fb == fa:
            break
        a, b = b, b - fb * (b - a) / (fb - fa)
        if abs(b - a) < 1e-14:
            break
    check("P05 KS gap with the quartic correction lambda agrees with Rust", abs(b - vals["Delta_KS_lambda"]) < 1e-7, f"Delta_s = {b:.8f} (Rust {vals['Delta_KS_lambda']:.8f})")
    # (6) gauge share with computed masses. Route: the s-wave average over the Fermi surface is done by quadrature of
    # 1/(q^2 + m^2) with q^2 = 2 k_F^2 (1 - cos theta) (not the closed logarithm); the Debye masses from the density of a
    # Dirac field n = k_F^3/(3 pi^2) differentiated numerically in mu; the axial factor from the spin sum
    # -sum_ij <s1_i s2_j> D_ij over the singlet with D_ij = (delta_ij + k_i k_j/m^2)/(k^2 + m^2), evaluated with explicit
    # Pauli matrices on the singlet state.
    vds = {}
    for line in open("data/vds.tsv", encoding="utf-8"):
        k, v = line.rstrip("\n").split("\t")
        vds[k] = float(v)
    gI, gN, GD = vals["g_I"], 0.3, vals["G_D"]
    def avg(kfx, m):
        # Fermi-surface average of 1/(q^2 + m^2), divided by 8: G = lambda/8 (two BCS channels; Delta_g = 2 Delta)
        return integ(lambda c: 1.0 / (2 * kfx * kfx * (1 - c) + m * m), -1.0, 1.0, 64) / 2 / 8
    def dndmu(mux):
        n = lambda u: (u * u - M * M) ** 1.5 / (3 * math.pi ** 2)
        h = 1e-6
        return (n(mux + h) - n(mux - h)) / (2 * h)
    # singlet spin sum: |s> = (|ud> - |du>)/sqrt2 ; <s| s1_i s2_j |s> = -delta_ij
    pa = [[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
    sing = [0, 1 / math.sqrt(2), -1 / math.sqrt(2), 0]
    def exp2(i, j):
        tot = 0
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    for d in range(2):
                        tot += sing[2 * a + b].conjugate() * pa[i][a][c] * pa[j][b][d] * sing[2 * c + d] if isinstance(sing[0], complex) else sing[2 * a + b] * pa[i][a][c] * pa[j][b][d] * sing[2 * c + d]
        return tot
    def axial_factor(kv, m):  # -sum_ij <s1_i s2_j> D_ij (k^2 + m^2)
        k2 = sum(x * x for x in kv)
        return -sum(exp2(i, j) * ((1 if i == j else 0) + kv[i] * kv[j] / (m * m)) for i in range(3) for j in range(3)).real
    mwt = math.sqrt(vds["m_W_stage1"] ** 2 + vals["m_W_pair"] ** 2)
    okf = all(abs(axial_factor(kv, mwt) - (3 + sum(x * x for x in kv) / mwt ** 2)) < 1e-9 for kv in ([0.1, 0, 0], [0.2, 0.3, 0.1], [0, 0, 0.5]))
    mD = gI * math.sqrt(0.25 * 2 * dndmu(mu))
    mB = math.sqrt(vals["m_B"] ** 2 + gN * gN * 2 * dndmu(mu))
    GZ = gI * gI * 0.25 * avg(kf, mD)
    GW = -2 * gI * gI * 0.25 * 2 * avg(kf, mwt)
    GB = -gN * gN * avg(kf, mB)
    ok6 = okf and all(abs(a - vals[b]) < 2e-4 for a, b in ((mD, "m_D_derived"), (mwt, "m_W_total"), (mB, "m_B_total"), (GZ, "G_Z_c"), (GW, "G_W_c"), (GB, "G_B_c")))
    check("P06 gauge share with computed masses (axial factor 3 + k^2/m^2 from the singlet spin sum; Debye masses; Fermi-surface quadrature) agrees with Rust",
          ok6 and GZ + GW + GB < 0, f"m_D = {mD:.4f}, m_W = {mwt:.4f}, m_B = {mB:.4f}; G_Z = {GZ:.4f}, G_W = {GW:.4f}, G_B = {GB:.4f}, net {GZ + GW + GB:.4f}")
    # (7) the window: regula falsi on log k_F
    def net(kfx):
        mux = math.sqrt(M * M + kfx * kfx)
        md = gI * math.sqrt(0.5 * dndmu(mux)); mb = gN * math.sqrt(2 * dndmu(mux))
        return gI * gI * 0.25 * avg(kfx, md) - gI * gI * avg(kfx, vds["m_W_stage1"]) - gN * gN * avg(kfx, mb)
    a, b = math.log(1e-3), math.log(0.1)
    fa, fb = net(math.exp(a)), net(math.exp(b))
    for _ in range(100):
        c = b - fb * (b - a) / (fb - fa)
        fc = net(math.exp(c))
        if abs(fc) < 1e-10: break
        if fa * fc < 0: b, fb = c, fc; fa /= 2
        else: a, fa = c, fc; fb /= 2
    ks = math.exp(c)
    check("P07 zeugon-dominated window k_F < k_F* (regula falsi) agrees with Rust", abs(ks / vals["kF_star"] - 1) < 1e-4,
          f"k_F* = {ks:.6f} (Rust {vals['kF_star']:.6f})")
    # (8) the bound spin-zero pair in the vacuum. Route: finite differences on a uniform grid (second-order), lowest
    # eigenvalue of the tridiagonal Hamiltonian -u''/(2 m_r) + V u by inverse iteration with a shift (Thomas algorithm),
    # instead of shooting.
    mr = M / 2
    gIv, gNv, mW1 = vals["g_I"], 0.3, vds["m_W_stage1"]
    Vr = lambda r: (-(gIv * gIv / 4) + gNv * gNv) / (4 * math.pi * r) + gIv * gIv * math.exp(-mW1 * r) / (4 * math.pi * r)
    al = (gIv * gIv / 4 - gNv * gNv) / (4 * math.pi)
    abohr = 1 / (al * mr)
    def lowest(h):
        n = int(40 * abohr / h)
        diag = [1 / (mr * h * h) + Vr((i + 1) * h) for i in range(n)]
        off = -1 / (2 * mr * h * h)
        shift = -al * al * mr / 2 * 1.3
        x = [math.sin(math.pi * (i + 1) / (n + 1)) * math.exp(-(i + 1) * h / abohr) for i in range(n)]
        lam = 0.0
        for _ in range(30):
            # solve (H - shift) y = x by the Thomas algorithm
            a = [d - shift for d in diag]
            cp = [0.0] * n; dp = [0.0] * n
            cp[0] = off / a[0]; dp[0] = x[0] / a[0]
            for i in range(1, n):
                den = a[i] - off * cp[i - 1]
                cp[i] = off / den
                dp[i] = (x[i] - off * dp[i - 1]) / den
            y = [0.0] * n
            y[-1] = dp[-1]
            for i in range(n - 2, -1, -1):
                y[i] = dp[i] - cp[i] * y[i + 1]
            nrm = math.sqrt(sum(v * v for v in y))
            x = [v / nrm for v in y]
            Hx = [diag[i] * x[i] + off * ((x[i - 1] if i > 0 else 0) + (x[i + 1] if i < n - 1 else 0)) for i in range(n)]
            lam = sum(a_ * b_ for a_, b_ in zip(x, Hx))
        return lam
    e1, e2 = lowest(1.0), lowest(0.5)
    eb = (4 * e2 - e1) / 3          # Richardson: second-order grid error removed
    check("P08 the bound spin-zero pair in the vacuum (finite differences, inverse iteration) agrees with Rust",
          eb < 0 and abs(eb / vals["E_bind"] - 1) < 2e-3, f"E_bind = {eb:.6e} (h = 1: {e1:.6e}, h = 0.5: {e2:.6e}); Rust {vals['E_bind']:.4e}")
    # (9) the time stiffness Z_t and the amplitude mode. Route: Z_t by Gauss-Legendre quadrature with a break at k_F;
    # the curvature of Omega_HS at the gap by a five-point finite difference; omega_A = sqrt(V''/(2 Z_t)), which for BCS
    # pairing equals twice the gap.
    ztp = sumk(lambda k: 1 / Em(k, D) ** 3 + 1 / Ep(k, D) ** 3, M, mu)
    hh = 2e-3
    vpp = (-om(D + 2 * hh) + 16 * om(D + hh) - 30 * om(D) + 16 * om(D - hh) - om(D - 2 * hh)) / (12 * hh * hh)
    wA = math.sqrt(vpp / (2 * ztp))
    check("P09 Z_t (quadrature) and the amplitude mode omega_A = sqrt(V''/(2 Z_t)) = 2 x gap agree with Rust",
          abs(ztp / vals["Z_t"] - 1) < 1e-4 and abs(wA / vals["omega_A"] - 1) < 1e-3 and abs(wA / (2 * D) / 2 - 1) < 1e-2,
          f"Z_t = {ztp:.6f}, omega_A = {wA:.6f} = {wA / (2 * D):.4f} x the gap (Rust {vals['omega_A']:.6f})")
    # (10) evolution after a quench to Delta0/2. Route: V'(Delta) = 2 Delta/G - 8 Delta sum(1/E_- + 1/E_+) evaluated at
    # 48 Chebyshev nodes on [0.45, 1.5] Delta0 and interpolated by a Chebyshev series; velocity-Verlet integration of
    # 2 Z_t Delta'' = -V'(Delta); the period from successive returns to the lower turning point.
    def sinvp(d):
        return sumk(lambda k: 1 / Em(k, d) + 1 / Ep(k, d), M, mu)
    a_, b_ = 0.45 * D, 1.5 * D
    nC = 48
    nodes = [math.cos(math.pi * (j + 0.5) / nC) for j in range(nC)]
    fvals = [(lambda x: 2 * x / G - 8 * x * sinvp(x))(0.5 * (a_ + b_) + 0.5 * (b_ - a_) * t) for t in nodes]
    coef = [2 / nC * sum(fvals[j] * math.cos(math.pi * m_ * (j + 0.5) / nC) for j in range(nC)) for m_ in range(nC)]
    def vprime(x):
        t = (2 * x - a_ - b_) / (b_ - a_)
        b1 = b2 = 0.0
        for c_ in reversed(coef[1:]):
            b1, b2 = 2 * t * b1 - b2 + c_, b1
        return t * b1 - b2 + coef[0] / 2
    x, v = 0.5 * D, 0.0
    dtv = vals["T_quench"] / 20000
    acc = lambda x: -vprime(x) / (2 * ztp)
    ac = acc(x); tt = 0.0; cross = []
    for _ in range(61000):
        v_half = v + 0.5 * dtv * ac
        x += dtv * v_half
        ac = acc(x)
        vn = v_half + 0.5 * dtv * ac
        if v < 0 <= vn:
            cross.append(tt + dtv * (-v) / (vn - v))
        v = vn; tt += dtv
    Tq = (cross[-1] - cross[0]) / (len(cross) - 1)
    check("P10 evolution after a quench to Delta0/2 (Chebyshev-interpolated force, velocity Verlet): period agrees with Rust",
          abs(Tq / vals["T_quench"] - 1) < 1e-5 and Tq > vals["T_small"], f"period {Tq:.6f} (Rust {vals['T_quench']:.6f}; small oscillations {vals['T_small']:.6f})")
    # (11) the oscillating condensate as a source of gravity. Route for <w>: no time integration; the time averages over
    # a period are integrals over Delta between the turning points, <K> = (2/T) int sqrt(Z_t (E - V)) dDelta and
    # <U> = (2/T) int (V - V0) sqrt(Z_t/(E - V)) dDelta, in the angle variable (Gauss-Legendre). FLRW: RK4 with a
    # Chebyshev-interpolated V and V' (the same scale choice H = 0.05 omega_A at the start), compared with Rust.
    V0 = om(D)
    def turning(x0):
        E0 = om(x0)
        lo_, hi_ = (D, 3 * D) if x0 < D else (0.2 * D, D)
        for _ in range(100):
            mid = 0.5 * (lo_ + hi_)
            if (om(mid) < E0) == (x0 < D): lo_ = mid
            else: hi_ = mid
        return E0, 0.5 * (lo_ + hi_)
    def wavg(x0):
        E0, x1 = turning(x0)
        xa, xb = min(x0, x1), max(x0, x1)
        def tf(th):
            x = 0.5 * (xa + xb) - 0.5 * (xb - xa) * math.cos(th)
            return x, 0.5 * (xb - xa) * math.sin(th)
        def I_(f):
            return integ(lambda th: f(*tf(th)), 0.0, math.pi, 4)
        Tp = 2 * I_(lambda x, j: j * math.sqrt(ztp / max(E0 - om(x), 1e-300)))
        Kt = 2 * I_(lambda x, j: j * math.sqrt(ztp * max(E0 - om(x), 0.0))) / Tp
        Ut = 2 * I_(lambda x, j: j * (om(x) - V0) * math.sqrt(ztp / max(E0 - om(x), 1e-300))) / Tp
        return (Kt - Ut) / (Kt + Ut)
    wq, ws = wavg(0.5 * D), wavg(0.95 * D)
    # FLRW with interpolated V and V'
    gvals = [om(0.5 * (a_ + b_) + 0.5 * (b_ - a_) * t) for t in nodes]
    gcoef = [2 / nC * sum(gvals[j] * math.cos(math.pi * m_ * (j + 0.5) / nC) for j in range(nC)) for m_ in range(nC)]
    def Vint(x):
        t = (2 * x - a_ - b_) / (b_ - a_)
        b1 = b2 = 0.0
        for c_ in reversed(gcoef[1:]):
            b1, b2 = 2 * t * b1 - b2 + c_, b1
        return t * b1 - b2 + gcoef[0] / 2
    wA_ = vals["omega_A"]
    x, v, a = 0.5 * D, 0.0, 1.0
    rho0 = Vint(x) - V0
    m2 = rho0 / (3 * (0.05 * wA_) ** 2)
    def rhs(x, v, a):
        rho = ztp * v * v + Vint(x) - V0
        H = math.sqrt(max(rho, 0.0) / (3 * m2))
        return v, -vprime(x) / (2 * ztp) - 3 * H * v, a * H
    dt = 2 * math.pi / wA_ / 400
    for _ in range(400 * 60):
        k1 = rhs(x, v, a)
        k2 = rhs(x + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1], a + 0.5 * dt * k1[2])
        k3 = rhs(x + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1], a + 0.5 * dt * k2[2])
        k4 = rhs(x + dt * k3[0], v + dt * k3[1], a + dt * k3[2])
        x += dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v += dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        a += dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
    check("P11 oscillating condensate: <w> by turning-point integrals; FLRW scale factor after 60 periods agree with Rust",
          abs(wq - vals["w_quench"]) < 2e-4 and abs(ws - vals["w_small"]) < 2e-5 and abs(a / vals["a_end"] - 1) < 1e-3,
          f"<w> = {wq:.5f} and {ws:.6f} (Rust {vals['w_quench']} and {vals['w_small']}); a = {a:.4f} (Rust {vals['a_end']})")
    # (12) torsion. Route: symmetry, by exact matrix identities (no energies). (a) The rotation by pi about x,
    # R = exp(-i pi Sigma_x/2) = -i Sigma_x (x 1 in isospin), maps h(k) to h(R k) with R k = (k_x, -k_y, -k_z), keeps
    # the pair matrix (R^T K R = K, so the Nambu-Gorkov matrix at k is unitarily equivalent to the one at R k), and
    # reverses Sigma_z: the contributions of k and R k to <chi-dagger Sigma_z chi> cancel over the ball |k| < 1.
    # (b) Parity P = g0: P h(k) P = h(-k), P g5 P = -g5, and P^T K P = +K or -K (with +K parity maps the ground state to
    # itself; with -K the pair field changes sign, which a fermion-number rotation chi -> i chi undoes while leaving
    # chi-dagger g5 chi unchanged): in both cases <chi-dagger g5 chi> = -itself = 0. The program reports which sign holds.
    def mT(a): return [[a[j][i] for j in range(len(a))] for i in range(len(a))]
    def mD(a): return [[complex(a[j][i]).conjugate() for j in range(len(a))] for i in range(len(a))]
    def meq(a, b, sg=1): return all(abs(a[i][j] - sg * b[i][j]) < 1e-12 for i in range(len(a)) for j in range(len(a)))
    Sx = mm(g5, mm(g0, g1)); Sz = mm(g5, mm(g0, g3))
    R4 = [[-1j * x for x in r] for r in Sx]
    R8 = kron(R4, s0); P8 = kron(g0, s0)
    okR = meq(mm(mT(R8), mm(K, R8)), K) and meq(mm(R4, mm(Sz, mD(R4))), Sz, -1)
    psign = 1 if meq(mm(mT(P8), mm(K, P8)), K, 1) else (-1 if meq(mm(mT(P8), mm(K, P8)), K, -1) else 0)
    okP = psign != 0 and meq(mm(g0, mm(g5, g0)), g5, -1)
    for kv in ([0.1, 0.2, 0.3], [0.4, -0.1, 0.05]):
        okR = okR and meq(mm(R8, mm(h_of(kv), mD(R8))), h_of([kv[0], -kv[1], -kv[2]]))
        okP = okP and meq(mm(P8, mm(h_of(kv), P8)), h_of([-x for x in kv]))
    check("P12 torsion: rotation and parity identities force <J5^z> = <J5^0> = 0 in the spin-zero ground state (agrees with Rust)",
          okR and okP and abs(vals["J5z"]) < 1e-10 and abs(vals["J50"]) < 1e-10, f"rotation identities {okR}, parity identities {okP} (P^T K P = {psign:+d} K)")
    # (13) static example: the Schroedinger-Poisson ground state. Route: self-consistent relaxation at fixed N = 1 (not
    # shooting): on a grid, the lowest eigenvector u = r f of -(1/2) u'' + Phi u = eps u (tridiagonal, inverse iteration),
    # then Phi from Gauss's law, Phi(r) = -N(r)/r - 4 pi int_r^inf f^2 r' dr', mixed with the old potential, repeated.
    hs, Rs = 0.02, 60.0
    ng = int(Rs / hs)
    rr = [(i + 1) * hs for i in range(ng)]
    Phi = [-1.0 / math.sqrt(r_ * r_ + 4.0) for r_ in rr]
    uu = [r_ * math.exp(-r_ / 4) for r_ in rr]
    for it in range(80):
        dg = [1.0 / (hs * hs) + Phi[i] for i in range(ng)]
        od = -0.5 / (hs * hs)
        shift = min(Phi) * 1.2
        for _ in range(8):
            a = [d - shift for d in dg]
            cp = [0.0] * ng; dp = [0.0] * ng
            cp[0] = od / a[0]; dp[0] = uu[0] / a[0]
            for i in range(1, ng):
                den = a[i] - od * cp[i - 1]
                cp[i] = od / den; dp[i] = (uu[i] - od * dp[i - 1]) / den
            y = [0.0] * ng; y[-1] = dp[-1]
            for i in range(ng - 2, -1, -1):
                y[i] = dp[i] - cp[i] * y[i + 1]
            nrm = math.sqrt(sum(v * v for v in y) * hs * 4 * math.pi)
            uu = [v / nrm for v in y]
        dens = [4 * math.pi * uu[i] ** 2 * hs for i in range(ng)]        # dN in each cell, N = 1
        Nin, outer = [0.0] * ng, [0.0] * ng
        acc_ = 0.0
        for i in range(ng):
            acc_ += dens[i]; Nin[i] = acc_
        acc_ = 0.0
        for i in range(ng - 1, -1, -1):
            outer[i] = acc_; acc_ += dens[i] / rr[i]
        newPhi = [-Nin[i] / rr[i] - outer[i] for i in range(ng)]
        Phi = [0.5 * Phi[i] + 0.5 * newPhi[i] for i in range(ng)]
    cumN = 0.0; R99p = None
    for i in range(ng):
        cumN += dens[i]
        if cumN >= 0.99 and R99p is None: R99p = rr[i]
    check("P13 static example: Schroedinger-Poisson ground state by self-consistent relaxation (N = 1); N R99 agrees with Rust",
          abs(R99p / vals["SP_NR99"] - 1) < 5e-3, f"N R99 = {R99p:.3f} (Rust {vals['SP_NR99']})")
    lines.append(f"verdict: {total - fails} of {total} checks pass: {'ALL PASS' if fails == 0 else str(fails) + ' FAILED'}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    open(out, "w", encoding="utf-8").write(text)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "superfluid_python.txt"))
