#!/usr/bin/env python3
"""check_lambda.py: an independent check of the Rust program qg_lambda (an estimate of the cosmological constant from
the zero-point energy of quantum field theory plus the condensation energy of the first breaking).

ROUTE. (A) The per-mode integral is done exactly: the zero-point energy density of one massless degree of freedom with
a momentum cutoff Lambda is (1/2) * 4 pi / (2 pi)^3 * integral_0^Lambda k^3 dk; the rational part is computed with
Fractions and must equal 1/16 times 1/pi^2. (B) The degrees of freedom are counted field by field from a list (not by
the totals of the Rust program). (C) The observed density is computed from the critical density in particle-data
units, rho_c = 1.05375e-5 h^2 GeV/cm^3, converted to eV^4 with hbar c = 1.973269804e-5 eV cm (a route different from
the SI route of the Rust program). (D) c, the cutoffs Lambda*, and the Planck mismatch are recomputed and compared with
data/lambda.tsv (relative agreement 2e-3, set by the four-digit rounding of that file).

HOW TO RUN (from the top folder):  python3 code/python/check_lambda.py reports/lambda_python.txt
"""
import math
import sys
from fractions import Fraction as F


def read_tsv(path):
    out = {}
    with open(path) as f:
        for line in f:
            k, v = line.rstrip("\n").split("\t")
            out[k] = float(v)
    return out


def main():
    rpath = sys.argv[1] if len(sys.argv) > 1 else "reports/lambda_python.txt"
    tsv = read_tsv("data/lambda.tsv")
    vmin = read_tsv("data/vds.tsv")["Vmin"]
    lines = ["check_lambda: independent check of qg_lambda (zero-point plus condensation energy versus the observed cosmological constant)"]
    res = []

    def check(cid, what, ok, detail):
        res.append(ok)
        lines.append(f"{cid} {what}: {'PASS' if ok else 'FAIL'} ({detail})")

    # (A) exact per-mode integral: (1/2) (4 pi)/(8 pi^3) (1/4) = 1/(16 pi^2)
    rational = F(1, 2) * F(4, 8) * F(1, 4)          # coefficient of 1/pi^2
    check("P01", "zero-point energy density per massless degree of freedom is Lambda^4/(16 pi^2), exact", rational == F(1, 16),
          f"coefficient of Lambda^4/pi^2 = {rational}")

    # (B) degrees of freedom, field by field: (name, bosonic, fermionic)
    dark = [("SU(2)_I vectors, 3 x 2 polarizations", 6, 0), ("U(1)_N vector, 2 polarizations", 2, 0),
            ("dark spinor, 2 Dirac fields x 4", 0, 8)]
    sm = [("gluons 8 x 2", 16, 0), ("W+, W-, Z: 3 x 3", 9, 0), ("photon", 2, 0), ("Higgs", 1, 0),
          ("charged leptons 3 x 4", 0, 12), ("quarks 6 x 3 colors x 4", 0, 72), ("left-handed neutrinos 3 x 2", 0, 6)]
    nbd, nfd = sum(x[1] for x in dark), sum(x[2] for x in dark)
    nbs, nfs = sum(x[1] for x in sm), sum(x[2] for x in sm)
    check("P02", "counting: dark sector N_B - N_F = 0, Standard Model N_B - N_F = -62", nbd - nfd == 0 and nbs - nfs == -62,
          f"dark {nbd} - {nfd}, Standard Model {nbs} - {nfs}")

    # (C) observed density through the critical density in particle-data units
    h, omega_l = 0.674, 0.685
    rho_c_gev_cm3 = 1.05375e-5 * h * h
    hbarc_ev_cm = 1.973269804e-5
    rho_l = omega_l * rho_c_gev_cm3 * 1e9 * hbarc_ev_cm ** 3
    check("P03", "observed rho_Lambda agrees with the Rust value", abs(rho_l / tsv["rho_Lambda_eV4"] - 1) < 2e-3,
          f"rho_Lambda = {rho_l:.4e} eV^4 = ({rho_l ** 0.25 * 1e3:.4f} meV)^4; Rust {tsv['rho_Lambda_eV4']:.4e}")

    # (D) coefficients, cutoffs, Planck mismatch
    unit = 1.0 / (16 * math.pi ** 2)
    c_dark = (nbd - nfd) * unit + vmin
    c_all = ((nbd + nbs) - (nfd + nfs)) * unit + vmin
    ld = (rho_l / abs(c_dark)) ** 0.25 * 1e3
    la = (rho_l / abs(c_all)) ** 0.25 * 1e3
    ok = all(abs(a / b - 1) < 2e-3 for a, b in [(c_dark, tsv["c_dark"]), (c_all, tsv["c_all"]),
                                                  (ld, tsv["Lambda_dark_meV"]), (la, tsv["Lambda_all_meV"])])
    check("P04", "c_dark, c_all and the cutoffs Lambda* agree with the Rust values", ok,
          f"c_dark = {c_dark:.4e}, c_all = {c_all:.4e}, Lambda*_dark = {ld:.3f} meV, Lambda*_all = {la:.3f} meV")
    m_pl_ev = 1.220890e28                                  # Planck mass in eV (particle-data value)
    mis = math.log10(abs(c_all) * m_pl_ev ** 4 / rho_l)
    check("P05", "Planck-cutoff mismatch and sign (negative: anti-de Sitter)",
          abs(mis - tsv["planck_mismatch_log10"]) < 0.06 and c_dark < 0 and c_all < 0,
          f"log10 mismatch = {mis:.2f}, Rust {tsv['planck_mismatch_log10']}")

    n, fails = len(res), res.count(False)
    lines.append(f"verdict: {n - fails} of {n} checks pass: " + ("ALL PASS" if fails == 0 else f"{fails} FAILED"))
    txt = "\n".join(lines) + "\n"
    sys.stdout.write(txt)
    with open(rpath, "w") as f:
        f.write(txt)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
