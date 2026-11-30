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
    lines.append(f"verdict: {total - fails} of {total} checks pass: {'ALL PASS' if fails == 0 else str(fails) + ' FAILED'}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    open(out, "w", encoding="utf-8").write(text)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "superfluid_python.txt"))
