//! qg_superfluid: stage II, the spin-zero superfluid of dark spinors, by three methods.
//!
//! MODEL. After stage I the dark spinor is psi = exp(-i pi g5/4) chi, where chi (two isospin components u, d, each a
//! Dirac field) has an ordinary mass M (read from data/vds.tsv: M = M0 of stage I). At finite density (chemical
//! potential mu) the attractive pair interaction of Vds, plus the attraction by exchange of the zeugon, acts in the
//! channel Phi = chi^T K chi with K = (C g5) x (i s2 s3): the s-wave spin-singlet pair with T3 = 0. The Hamiltonian
//! density is H = chi^dagger h chi - G |Phi|^2, h(k) = alpha.k + beta M - mu (alpha_i = g0 g^i, beta = g0), and
//! G = G_D + G_Z is the total contact strength in the pair channel (G_Z: the zeugon contribution, check S08).
//!
//! THE THREE METHODS (units: momentum cutoff Lambda = 1; sum over momenta = (1/(2 pi^2)) int_0^1 k^2 dk):
//!  HS  (Hubbard-Stratonovich): auxiliary pair field Delta; Nambu-Gorkov (BdG) matrix
//!      H_BdG(k) = [[h(k), 2 Delta K^dagger], [2 Delta K, -h(-k)^T]] (16 x 16); its 8 positive eigenvalues are
//!      E_-(k) (4 times) and E_+(k) (4 times), E_-+ = sqrt((eps_k -+ mu)^2 + 4 Delta^2), eps_k = sqrt(k^2 + M^2)
//!      (check S01 by explicit diagonalization). Effective potential (energy density relative to Delta = 0):
//!      Omega_HS(Delta) = Delta^2/G + E_g(Delta),  E_g(Delta) = -2 sum_k [(E_- - |eps - mu|) + (E_+ - (eps + mu))].
//!      Gap equation dOmega_HS/dDelta = 0:  1/G = 4 sum_k (1/E_- + 1/E_+). The quasiparticle gap is Delta_g = 2 Delta.
//!  CJT (Cornwall-Jackiw-Tomboulis, two-loop): the energy of the paired (BCS) trial state with trial gap Delta_t,
//!      with the four-fermion term factorized into anomalous expectation values (Hartree-Fock-Bogoliubov):
//!      Gamma_CJT(Delta_t) = E_g(Delta_t) - 2 Delta_t F(Delta_t) - G F(Delta_t)^2,  F = <Phi> = -4 Delta_t sum_k(1/E_- + 1/E_+).
//!      Identity: Omega_HS - Gamma_CJT = (Delta + G F)^2 / G >= 0, zero exactly at the solution of the gap equation.
//!  KS  (Kohn-Sham density functional for superconductors): energy as a functional of the anomalous density F,
//!      E_KS[F] = T_s[F] + E_xc[F], with T_s the energy of the non-interacting Kohn-Sham system with pair potential
//!      Delta_s (a Legendre transform: dT_s/dF = -2 Delta_s) and E_xc[F] = -G F^2 + lambda F^4; the Kohn-Sham equation
//!      Delta_s = -G F + 2 lambda F^3. For lambda = 0 it coincides with CJT; lambda (the change of the KS potential that
//!      the author allows) shifts the gap.
//! CHECKS: S01 BdG spectrum; S02 F by differentiation; S03 HS minimum and gap; S04 CJT below HS, equal and stationary at the
//! gap; S05 KS (lambda = 0) = CJT and its gap; KS with lambda; S06 first excited state = Delta_g at k_F; S07 pairing for
//! any attraction when mu > M (Cooper instability), none in the vacuum (mu = 0) for the same weak coupling; S08 the
//! zeugon contribution to G and the screened exchanges of the massive vectors (assumed masses); S13 the same with computed
//! masses and the axial coupling of W1, W2; S14 the window of low density in which the zeugon dominates; S15 the bound
//! spin-zero pair in the vacuum (zeugon-mediated binding); S16 the evolution in time after a quench; S17 the
//! oscillating condensate as a source of gravity (equation of state; dilution in a flat FLRW universe); S18 torsion; S19 a static
//! self-gravitating ball of condensed pairs.
//!
//! HOW TO RUN (from code/rust):
//!   cargo run --release -p qg_superfluid -- ../../reports/superfluid_rust.txt ../../data/superfluid.tsv
#![allow(non_snake_case)]

use std::f64::consts::PI;
use std::fs;

#[derive(Clone, Copy, Debug)]
struct Z(f64, f64);
impl Z {
    fn add(self, o: Z) -> Z { Z(self.0 + o.0, self.1 + o.1) }
    fn mul(self, o: Z) -> Z { Z(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) }
    fn conj(self) -> Z { Z(self.0, -self.1) }
}
type M = Vec<Vec<Z>>;
fn zm(n: usize) -> M { vec![vec![Z(0.0, 0.0); n]; n] }
fn mm(a: &M, b: &M) -> M {
    let n = a.len();
    let mut c = zm(n);
    for i in 0..n { for k in 0..n { let x = a[i][k]; if x.0 == 0.0 && x.1 == 0.0 { continue; } for j in 0..n { c[i][j] = c[i][j].add(x.mul(b[k][j])); } } }
    c
}
fn madd(a: &M, b: &M) -> M { a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.add(*q)).collect()).collect() }
fn msc(a: &M, s: Z) -> M { a.iter().map(|r| r.iter().map(|x| x.mul(s)).collect()).collect() }
fn tr(a: &M) -> M { let n = a.len(); (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect() }
fn dag(a: &M) -> M { let n = a.len(); (0..n).map(|i| (0..n).map(|j| a[j][i].conj()).collect()).collect() }
fn kron(a: &M, b: &M) -> M {
    let (na, nb) = (a.len(), b.len());
    let mut c = zm(na * nb);
    for i in 0..na { for j in 0..na { for k in 0..nb { for l in 0..nb { c[i * nb + k][j * nb + l] = a[i][j].mul(b[k][l]); } } } }
    c
}
fn id(n: usize) -> M { let mut m = zm(n); for k in 0..n { m[k][k] = Z(1.0, 0.0); } m }

/// Eigenvalues of a complex Hermitian matrix via the real symmetric embedding [[Re, -Im], [Im, Re]] (each eigenvalue
/// appears twice) and the cyclic Jacobi method.
fn herm_eigs(h: &M) -> Vec<f64> {
    let n = h.len();
    let m = 2 * n;
    let mut a = vec![vec![0.0f64; m]; m];
    for i in 0..n { for j in 0..n { a[i][j] = h[i][j].0; a[i + n][j + n] = h[i][j].0; a[i][j + n] = -h[i][j].1; a[i + n][j] = h[i][j].1; } }
    for _sweep in 0..100 {
        let mut off = 0.0;
        for p in 0..m { for q in (p + 1)..m { off += a[p][q] * a[p][q]; } }
        if off < 1e-30 { break; }
        for p in 0..m {
            for q in (p + 1)..m {
                if a[p][q].abs() < 1e-300 { continue; }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..m { let (akp, akq) = (a[k][p], a[k][q]); a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
                for k in 0..m { let (apk, aqk) = (a[p][k], a[q][k]); a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
            }
        }
    }
    let mut e: Vec<f64> = (0..m).map(|k| a[k][k]).collect();
    e.sort_by(|x, y| x.partial_cmp(y).unwrap());
    (0..n).map(|k| 0.5 * (e[2 * k] + e[2 * k + 1])).collect()
}

struct Par { m: f64, mu: f64 }
fn eps(k: f64, p: &Par) -> f64 { (k * k + p.m * p.m).sqrt() }
fn em(k: f64, d: f64, p: &Par) -> f64 { ((eps(k, p) - p.mu).powi(2) + 4.0 * d * d).sqrt() }
fn ep(k: f64, d: f64, p: &Par) -> f64 { ((eps(k, p) + p.mu).powi(2) + 4.0 * d * d).sqrt() }
/// (1/(2 pi^2)) int_0^1 k^2 f(k) dk by composite Simpson's rule, with a fine grid near k_F.
fn sumk(f: &dyn Fn(f64) -> f64, p: &Par) -> f64 {
    let kf = if p.mu > p.m { (p.mu * p.mu - p.m * p.m).sqrt().min(1.0) } else { 0.0 };
    let simpson = |a: f64, b: f64, n: usize| -> f64 {
        if b <= a { return 0.0; }
        let h = (b - a) / n as f64;
        let mut s = 0.0;
        for i in 0..=n {
            let x = a + i as f64 * h;
            let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * x * x * f(x);
        }
        s * h / 3.0
    };
    let w = 0.05;
    let (a1, b1) = ((kf - w).max(0.0), (kf + w).min(1.0));
    (simpson(0.0, a1, 4000) + simpson(a1, b1, 20000) + simpson(b1, 1.0, 4000)) / (2.0 * PI * PI)
}
fn eg(d: f64, p: &Par) -> f64 {
    -2.0 * sumk(&|k| (em(k, d, p) - (eps(k, p) - p.mu).abs()) + (ep(k, d, p) - (eps(k, p) + p.mu)), p)
}
fn sinv(d: f64, p: &Par) -> f64 { sumk(&|k| 1.0 / em(k, d, p) + 1.0 / ep(k, d, p), p) }
fn fanom(d: f64, p: &Par) -> f64 { -4.0 * d * sinv(d, p) }
fn omega_hs(d: f64, g: f64, p: &Par) -> f64 { d * d / g + eg(d, p) }
fn gamma_cjt(d: f64, g: f64, p: &Par) -> f64 { let f = fanom(d, p); eg(d, p) - 2.0 * d * f - g * f * f }
fn e_ks(d: f64, g: f64, lam: f64, p: &Par) -> f64 { let f = fanom(d, p); eg(d, p) - 2.0 * d * f - g * f * f + lam * f.powi(4) }
/// Solve 1/G = 4 sum_k(1/E_- + 1/E_+) for Delta by bisection; None if there is no root in (0, 1).
fn gap(g: f64, p: &Par) -> Option<f64> {
    let f = |d: f64| 1.0 / g - 4.0 * sinv(d, p);
    let (mut lo, mut hi) = (1e-9, 1.0);
    if f(lo) * f(hi) > 0.0 { return None; }
    for _ in 0..80 { let mid = 0.5 * (lo + hi); if f(lo) * f(mid) <= 0.0 { hi = mid } else { lo = mid } }
    Some(0.5 * (lo + hi))
}

struct Rep { lines: Vec<String>, vals: Vec<(String, String)>, fail: usize, tot: usize }
impl Rep {
    fn check(&mut self, id: &str, what: &str, ok: bool, d: String) {
        self.tot += 1; if !ok { self.fail += 1; }
        self.lines.push(format!("{} {}: {} ({})", id, what, if ok { "PASS" } else { "FAIL" }, d));
    }
    fn val(&mut self, k: &str, v: String) { self.vals.push((k.into(), v)); }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rpath = a.get(1).cloned().unwrap_or("superfluid_rust.txt".into());
    let vpath = a.get(2).cloned().unwrap_or("superfluid.tsv".into());
    let dir = std::path::Path::new(&vpath).parent().map(|x| x.to_path_buf()).unwrap_or_default();
    let mut r = Rep { lines: vec!["qg_superfluid: stage II, the spin-zero superfluid by HS, CJT and KS".into()], vals: vec![], fail: 0, tot: 0 };
    let vds = fs::read_to_string(dir.join("vds.tsv")).unwrap_or_default();
    let m0: f64 = vds.lines().find(|l| l.starts_with("M0\t")).and_then(|l| l.split('\t').nth(1)).and_then(|s| s.parse().ok()).unwrap_or(f64::NAN);
    let p = Par { m: m0, mu: 0.6 };
    r.val("M", format!("{:.10}", p.m));
    r.val("mu", format!("{:.2}", p.mu));
    let kf = (p.mu * p.mu - p.m * p.m).sqrt();
    r.val("kF", format!("{:.10}", kf));
    r.val("density", format!("{:.6e}", 4.0 * kf.powi(3) / (3.0 * PI * PI))); // 4 = 2 spin states x 2 isospin states

    // Dirac matrices (chiral basis)
    let z = Z(0.0, 0.0); let o = Z(1.0, 0.0); let i1 = Z(0.0, 1.0);
    let s1: M = vec![vec![z, o], vec![o, z]];
    let s2: M = vec![vec![z, Z(0.0, -1.0)], vec![i1, z]];
    let s3: M = vec![vec![o, z], vec![z, Z(-1.0, 0.0)]];
    let i2 = id(2);
    let blk = |a: &M, b: &M| -> M { let mut g = zm(4); for i in 0..2 { for j in 0..2 { g[i][j + 2] = a[i][j]; g[i + 2][j] = b[i][j]; } } g };
    let ng = |m: &M| msc(m, Z(-1.0, 0.0));
    let g0 = blk(&i2, &i2); let g1 = blk(&s1, &ng(&s1)); let g2 = blk(&s2, &ng(&s2)); let g3 = blk(&s3, &ng(&s3));
    let g5 = msc(&mm(&mm(&g0, &g1), &mm(&g2, &g3)), i1);
    let cc = msc(&mm(&g2, &g0), i1);
    let kmat = kron(&mm(&cc, &g5), &mm(&msc(&s2, i1), &s3));
    let alpha = [mm(&g0, &g1), mm(&g0, &g2), mm(&g0, &g3)];
    let h_of = |kv: [f64; 3]| -> M {
        let mut h = msc(&g0, Z(p.m, 0.0));
        for i in 0..3 { h = madd(&h, &msc(&alpha[i], Z(kv[i], 0.0))); }
        h = madd(&h, &msc(&id(4), Z(-p.mu, 0.0)));
        kron(&h, &i2)
    };
    let bdg = |kv: [f64; 3], d: f64| -> M {
        let h = h_of(kv);
        let hm = h_of([-kv[0], -kv[1], -kv[2]]);
        let mut b = zm(16);
        let up = msc(&dag(&kmat), Z(2.0 * d, 0.0));
        let lo = msc(&kmat, Z(2.0 * d, 0.0));
        let mt = msc(&tr(&hm), Z(-1.0, 0.0));
        for i in 0..8 { for j in 0..8 { b[i][j] = h[i][j]; b[i][j + 8] = up[i][j]; b[i + 8][j] = lo[i][j]; b[i + 8][j + 8] = mt[i][j]; } }
        b
    };
    // S01
    let dtest = 0.07;
    let mut dev: f64 = 0.0;
    for &kk in &[0.1, 0.3, 0.47, 0.9] {
        let kv = [kk / 3.0, 2.0 * kk / 3.0, 2.0 * kk / 3.0];
        let mut ev: Vec<f64> = herm_eigs(&bdg(kv, dtest)).into_iter().filter(|x| *x > 0.0).collect();
        ev.sort_by(|x, y| x.partial_cmp(y).unwrap());
        let mut an = vec![em(kk, dtest, &p); 4];
        an.extend(vec![ep(kk, dtest, &p); 4]);
        an.sort_by(|x, y| x.partial_cmp(y).unwrap());
        if ev.len() != 8 { dev = f64::INFINITY; break; }
        for (x, y) in ev.iter().zip(an.iter()) { dev = dev.max((x - y).abs()); }
    }
    r.check("S01", "BdG spectrum: 4 x E_- and 4 x E_+ with E = sqrt((eps -+ mu)^2 + 4 Delta^2)", dev < 1e-10, format!("largest deviation {:.2e}", dev));
    // S02
    let h = 1e-5;
    let fnum = (eg(dtest + h, &p) - eg(dtest - h, &p)) / (2.0 * h) / 2.0;
    let fcl = fanom(dtest, &p);
    r.check("S02", "anomalous density F = (1/2) dE_g/dDelta = -4 Delta sum(1/E_- + 1/E_+)", ((fnum - fcl) / fcl).abs() < 1e-6,
        format!("finite difference {:.10e}, closed form {:.10e}", fnum, fcl));
    // S08: the zeugon contribution (s-wave average over the Fermi surface of a screened exchange)
    let (gi, md, mw, gn, mb) = (1.0, 0.1, 0.3, 0.3, 0.3);
    // Contact strength G of a Yukawa exchange in the pair channel. A potential with Fourier transform V(q) acts in the
    // s-wave pair channel with the BCS strength lambda = -<V(q)>_FS, the average over the Fermi surface
    // <1/(q^2 + m^2)> = ln(1 + 4 k_F^2/m^2)/(4 k_F^2). Omega_HS = Delta_g^2/(4G) - 2 sum (E - xi) (Delta_g = 2 Delta) equals
    // two standard BCS channels (u-up d-down and u-down d-up) 2 [Delta_g^2/lambda - sum (E - xi)] when lambda = 8 G, so
    // G = lambda/8 = -g^2 q1 q2 ln(1 + 4 k_F^2/m^2)/(32 k_F^2). (Before delivery Q13 the factor was 1/(8 k_F^2): error E5.)
    let fs_avg = |mass: f64| (1.0 + 4.0 * kf * kf / (mass * mass)).ln() / (32.0 * kf * kf);
    let gz = gi * gi * 0.25 * fs_avg(md);
    let gw = -2.0 * gi * gi * 0.25 * fs_avg(mw);
    let gb = -gn * gn * fs_avg(mb);
    let gd = 3.0;
    let g = gd + gz;
    r.val("G_D", format!("{:.4}", gd));
    r.val("G_Z", format!("{:.6}", gz));
    r.val("G_W", format!("{:.6}", gw));
    r.val("G_B", format!("{:.6}", gb));
    r.val("G", format!("{:.6}", g));
    r.val("g_I", format!("{}", gi));
    r.val("m_D", format!("{}", md));
    r.val("m_W_assumed", format!("{}", mw));
    r.check("S08", "zeugon exchange attracts (G_Z > 0); W1, W2 and B exchanges repel", gz > 0.0 && gw < 0.0 && gb < 0.0,
        format!("G_Z = {:.5}, G_W = {:.5}, G_B = {:.5} (g_I = {}, m_D = {}, m_W = {}, g_N = {}, m_B = {})", gz, gw, gb, gi, md, mw, gn, mb));
    // S03
    let d0 = gap(g, &p).unwrap_or(f64::NAN);
    let om0 = omega_hs(d0, g, &p);
    let curv = (omega_hs(d0 + 1e-3, g, &p) - 2.0 * om0 + omega_hs(d0 - 1e-3, g, &p)) / 1e-6;
    r.check("S03", "HS: the gap equation has a root; Omega_HS < 0 there and is a minimum", d0 > 0.0 && om0 < 0.0 && curv > 0.0,
        format!("Delta0 = {:.8}, gap Delta_g = 2 Delta0 = {:.8}, Omega_HS = {:.6e}, curvature {:.4}", d0, 2.0 * d0, om0, curv));
    r.val("Delta0", format!("{:.8}", d0));
    r.val("gap", format!("{:.8}", 2.0 * d0));
    r.val("Omega0", format!("{:.6e}", om0));
    // S04
    let mut below = true;
    for i in 1..60 { let d = 0.004 * i as f64; below &= gamma_cjt(d, g, &p) <= omega_hs(d, g, &p) + 1e-14; }
    let eq = (gamma_cjt(d0, g, &p) - om0).abs();
    let slope = (gamma_cjt(d0 + 1e-4, g, &p) - gamma_cjt(d0 - 1e-4, g, &p)) / 2e-4;
    r.check("S04", "CJT: Gamma_CJT <= Omega_HS, equal and stationary at Delta0", below && eq < 1e-9 && slope.abs() < 1e-6,
        format!("|Gamma - Omega| at Delta0 = {:.2e}, slope {:.2e}", eq, slope));
    // S05
    let same = (1..40).all(|i| { let d = 0.005 * i as f64; (e_ks(d, g, 0.0, &p) - gamma_cjt(d, g, &p)).abs() < 1e-15 });
    let ks_eq = |d: f64, lam: f64| { let f = fanom(d, &p); d - (-g * f + 2.0 * lam * f.powi(3)) };
    let solve_ks = |lam: f64| -> f64 { let (mut lo, mut hi) = (1e-6, 0.5); for _ in 0..80 { let mid = 0.5 * (lo + hi); if ks_eq(lo, lam) * ks_eq(mid, lam) <= 0.0 { hi = mid } else { lo = mid } } 0.5 * (lo + hi) };
    let dks0 = solve_ks(0.0);
    let lam = 200.0;
    let dksl = solve_ks(lam);
    r.check("S05", "KS: with lambda = 0 the functional equals CJT and the KS gap equals the HS gap; lambda > 0 lowers it", same && (dks0 - d0).abs() < 1e-7 && dksl < dks0,
        format!("Delta_s(lambda=0) = {:.8}, Delta_s(lambda={}) = {:.8}", dks0, lam, dksl));
    r.val("Delta_KS_lambda", format!("{:.8}", dksl));
    r.val("lambda_KS", format!("{}", lam));
    // S06
    let mut emin = f64::INFINITY;
    let mut kmin = 0.0;
    for i in 0..=200000 { let k = i as f64 / 200000.0; let e = em(k, d0, &p); if e < emin { emin = e; kmin = k; } }
    r.check("S06", "first excited state: the lowest quasiparticle energy is Delta_g at k = k_F", (emin - 2.0 * d0).abs() < 1e-9 && (kmin - kf).abs() < 1e-4,
        format!("E_min = {:.10}, at k = {:.6}, k_F = {:.6}", emin, kmin, kf));
    // S07
    let small = gap(0.5, &p);
    let vac = Par { m: p.m, mu: 0.0 };
    let vac_small = gap(0.5, &vac);
    r.check("S07", "mu > M: a gap exists even for weak attraction (Cooper); vacuum (mu = 0): none for the same G", small.is_some() && vac_small.is_none(),
        format!("Delta(G = 0.5, mu = {}) = {:.3e}; vacuum root: {:?}", p.mu, small.unwrap_or(0.0), vac_small));

    // ---------------------------------------------------------------------------------------------- part 2
    // S09 Z_t: a uniform phase rotation of the pair field is a shift of mu; at fixed Delta,
    // d^2 Omega/d mu^2 = -8 Delta^2 sum_k (1/E_-^3 + 1/E_+^3), hence Z_t = sum_k (1/E_-^3 + 1/E_+^3).
    let zt = sumk(&|k| 1.0 / em(k, d0, &p).powi(3) + 1.0 / ep(k, d0, &p).powi(3), &p);
    let om_full = |mu: f64| { let q = Par { m: p.m, mu }; d0 * d0 / g - 2.0 * sumk(&|k| em(k, d0, &q) + ep(k, d0, &q), &q) - 4.0 * mu * sumk(&|_k| 1.0, &q) };
    let hmu = 1e-3;
    let d2 = (om_full(p.mu + hmu) - 2.0 * om_full(p.mu) + om_full(p.mu - hmu)) / (hmu * hmu);
    let zt_fd = -d2 / (8.0 * d0 * d0);
    r.check("S09", "Z_t = sum_k(1/E_-^3 + 1/E_+^3) equals -(d^2 Omega/d mu^2)/(8 Delta0^2)", ((zt - zt_fd) / zt).abs() < 2e-3,
        format!("closed form {:.6}, finite difference {:.6}", zt, zt_fd));
    r.val("Z_t", format!("{:.6}", zt));
    // S10 Z_s from the twisted condensate Delta0 exp(2 i q z): BdG blocks h(k + q) and -h(-k + q)^T
    let gl8 = [(-0.9602898564975363, 0.1012285362903763), (-0.7966664774136267, 0.2223810344533745), (-0.5255324099163290, 0.3137066458778873),
               (-0.1834346424956498, 0.3626837833783620), (0.1834346424956498, 0.3626837833783620), (0.5255324099163290, 0.3137066458778873),
               (0.7966664774136267, 0.2223810344533745), (0.9602898564975363, 0.1012285362903763)];
    let bdg_tw = |kv: [f64; 3], qz: f64, dd: f64| -> M {
        let h = h_of([kv[0], kv[1], kv[2] + qz]);
        let hm = h_of([-kv[0], -kv[1], -kv[2] + qz]);
        let mut b = zm(16);
        let up = msc(&dag(&kmat), Z(2.0 * dd, 0.0));
        let lo = msc(&kmat, Z(2.0 * dd, 0.0));
        let mt = msc(&tr(&hm), Z(-1.0, 0.0));
        for i in 0..8 { for j in 0..8 { b[i][j] = h[i][j]; b[i][j + 8] = up[i][j]; b[i + 8][j] = lo[i][j]; b[i + 8][j + 8] = mt[i][j]; } }
        b
    };
    // the twisted energy minus the same twist without pairing: the twist of the unpaired gas is a pure gauge
    // transformation and must cost nothing; with a sharp cutoff on |k| it does not (states cross the cutoff), and
    // the subtraction removes this artifact of the regularization
    let omega_tw_d = |qz: f64, dd: f64| -> f64 {
        // (1/(4 pi^2)) int k^2 dk int dcos(theta) [-(1/2) sum of positive eigenvalues]; panels fine near k_F
        let mut edges = vec![0.0];
        for i in 1..=8 { edges.push((kf - 0.08) * i as f64 / 8.0); }
        for i in 1..=40 { edges.push(kf - 0.08 + 0.16 * i as f64 / 40.0); }
        for i in 1..=8 { edges.push(kf + 0.08 + (1.0 - kf - 0.08) * i as f64 / 8.0); }
        let mut s = 0.0;
        for w in edges.windows(2) {
            let (a0, b0) = (w[0], w[1]);
            for &(xk, wk) in gl8.iter() {
                let k = 0.5 * (a0 + b0) + 0.5 * (b0 - a0) * xk;
                let mut ang = 0.0;
                for &(xc, wc) in gl8.iter() {
                    let ct = xc;
                    let st = (1.0 - ct * ct).sqrt();
                    let ev = herm_eigs(&bdg_tw([k * st, 0.0, k * ct], qz, dd));
                    let pos: f64 = ev.iter().filter(|x| **x > 0.0).sum();
                    ang += wc * (-0.5 * pos);
                }
                s += 0.5 * (b0 - a0) * wk * k * k * ang;
            }
        }
        s / (4.0 * PI * PI)
    };
    let omega_tw = |qz: f64| -> f64 { omega_tw_d(qz, d0) - omega_tw_d(qz, 0.0) };
    let o0 = omega_tw(0.0);
    let (q1, q2) = (0.01, 0.02);
    let zs1 = (omega_tw(q1) - o0) / (4.0 * q1 * q1 * d0 * d0);
    let zs2 = (omega_tw(q2) - o0) / (4.0 * q2 * q2 * d0 * d0);
    let zs = (4.0 * zs1 - zs2) / 3.0; // Richardson: removes the q^2 correction
    r.check("S10", "Z_s from the twisted condensate: positive (the uniform state is stable) and consistent at two twists", zs > 0.0 && ((zs1 - zs2) / zs1).abs() < 0.05,
        format!("Z_s(q={}) = {:.6}, Z_s(q={}) = {:.6}, extrapolated {:.6}", q1, zs1, q2, zs2, zs));
    r.val("Z_s", format!("{:.6}", zs));
    // S11 sound speed of the phase (Goldstone) mode vs the weak-coupling value v_F/sqrt(3)
    let vs = (zs / zt).sqrt();
    let vf = kf / p.mu;
    r.check("S11", "phase-mode speed sqrt(Z_s/Z_t) is below 1 (causal); the weak-coupling value v_F/sqrt(3) is printed for reference only (this benchmark is not weakly coupled)", vs < 1.0,
        format!("v_s = {:.6}, v_F/sqrt(3) = {:.6}", vs, vf / 3f64.sqrt()));
    r.val("v_s", format!("{:.6}", vs));
    r.val("v_F_over_sqrt3", format!("{:.6}", vf / 3f64.sqrt()));
    // S12 masses: amplitude mode and the vectors of the second Higgs mechanism (spatial, Meissner masses)
    let vpp = (omega_hs(d0 + 1e-3, g, &p) - 2.0 * om0 + omega_hs(d0 - 1e-3, g, &p)) / 1e-6;
    let omega_a = (vpp / (2.0 * zt)).sqrt();
    let m_w = (2.0 * zs * gi * gi * d0 * d0).sqrt();
    let m_b = (2.0 * zs * (2.0 * gn) * (2.0 * gn) * d0 * d0).sqrt();
    r.check("S12", "pair contributions to the masses: W1 = W2 (adds to the stage-I mass) and B (second Higgs mechanism), zeugon massless; amplitude mode", m_w > 0.0 && m_b > 0.0 && omega_a > 0.0,
        format!("m_W1 = m_W2 = {:.6}, m_B = {:.6}, m_zeugon = 0, omega_A = {:.6} ({:.3} x the gap)", m_w, m_b, omega_a, omega_a / (2.0 * d0)));
    r.val("m_W_pair", format!("{:.6}", m_w));
    r.val("m_B", format!("{:.6}", m_b));
    r.val("omega_A", format!("{:.6}", omega_a));
    r.val("omega_A_over_gap", format!("{:.4}", omega_a / (2.0 * d0)));

    // S13 the gauge-boson share of the pair coupling with COMPUTED masses (replaces the assumed masses of S08).
    // Screening of the static zeugon and B fields by the Fermi sea (Debye): m^2 = g^2 sum_f q_f^2 dn_f/dmu with
    // dn_f/dmu = mu k_F/pi^2 per Dirac field (two spin states): zeugon (t3 = +-1/2): m_D^2 = g_I^2 (1/2) mu k_F/pi^2;
    // B (charge 1 for u and d): m_B^2 = m_B,pair^2 + g_N^2 (2) mu k_F/pi^2. W1, W2: m_W^2 = m_W,stage1^2 + m_W,pair^2.
    // In the variables chi of ordinary mass W1, W2 couple to AXIAL currents chi-bar g^mu g5 tau chi, whose static
    // (non-relativistic) part is the spin; for the spin-singlet pair the exchange of a massive vector of mass m is
    // V(k) = g^2 (t.t) (3 + k^2/m^2)/(k^2 + m^2) = g^2 (t.t) 2/(k^2 + m^2) + (t.t)/f^2  (with m^2 = g^2 f^2):
    // a Yukawa part twice as strong as for a vector coupling, plus a CONTACT part (t.t)/f^2 from the longitudinal
    // polarization (the exchange of the absorbed Goldstone mode). The contact part is reported, not added: in this
    // model the Goldstone mode is itself the resummed four-fermion term of Vds, so adding it would count Vds twice;
    // this is an open point. Contact strengths as in S08: G = -g^2 q1 q2 <1/(k^2 + m^2)>_FS / 8.
    let mw1: f64 = vds.lines().find(|l| l.starts_with("m_W_stage1\t")).and_then(|l| l.split('\t').nth(1)).and_then(|s| s.parse().ok()).unwrap_or(f64::NAN);
    let avg_k = |kfx: f64, mass: f64| (1.0 + 4.0 * kfx * kfx / (mass * mass)).ln() / (32.0 * kfx * kfx); // = <1/(q^2+m^2)>_FS / 8, see S08
    let shares = |mux: f64, kfx: f64, mwx: f64, mbpair: f64| -> (f64, f64, f64, f64, f64) {
        let md_x = (gi * gi * 0.5 * mux * kfx / (PI * PI)).sqrt();
        let mb_x = (mbpair * mbpair + gn * gn * 2.0 * mux * kfx / (PI * PI)).sqrt();
        let gz_x = gi * gi * 0.25 * avg_k(kfx, md_x);
        let gw_x = -2.0 * gi * gi * 0.25 * 2.0 * avg_k(kfx, mwx);
        let gb_x = -gn * gn * avg_k(kfx, mb_x);
        (gz_x, gw_x, gb_x, md_x, mb_x)
    };
    let mw_tot = (mw1 * mw1 + m_w * m_w).sqrt();
    let (gz13, gw13, gb13, md13, mb13) = shares(p.mu, kf, mw_tot, m_b);
    let contact = -2.0 * 0.25 * gi * gi / (mw1 * mw1) / 8.0;
    // the identity behind the axial factor, at sample momenta: (3 + k^2/m^2)/(k^2 + m^2) = 2/(k^2 + m^2) + 1/m^2
    let ident = [0.01, 0.1, 0.5, 0.9].iter().all(|&k: &f64| { let m = mw_tot; ((3.0 + k * k / (m * m)) / (k * k + m * m) - 2.0 / (k * k + m * m) - 1.0 / (m * m)).abs() < 1e-9 * (1.0 / (m * m)) });
    let net13 = gz13 + gw13 + gb13;
    r.check("S13", "gauge share of the pair coupling with computed masses (Debye m_D, m_W from stage I and the pair, axial coupling of W1, W2): computed; the net gauge exchange REPELS at this benchmark", ident && net13 < 0.0 && gd + net13 > 0.0,
        format!("m_D = {:.4}, m_W = {:.4}, m_B = {:.4}; G_Z = {:.4}, G_W = {:.4}, G_B = {:.4}, net {:.4}; G_D + net = {:.4}; longitudinal contact (not added) {:.2}", md13, mw_tot, mb13, gz13, gw13, gb13, net13, gd + net13, contact));
    r.val("m_D_derived", format!("{:.4}", md13));
    r.val("m_W_total", format!("{:.4}", mw_tot));
    r.val("m_B_total", format!("{:.4}", mb13));
    r.val("G_Z_c", format!("{:.4}", gz13));
    r.val("G_W_c", format!("{:.4}", gw13));
    r.val("G_B_c", format!("{:.4}", gb13));
    r.val("G_gauge_net", format!("{:.4}", net13));
    r.val("G_D_plus_gauge", format!("{:.4}", gd + net13));
    r.val("G_contact", format!("{:.2}", contact));
    // S14 the zeugon-dominated window: at lower density the zeugon share grows (its screening mass falls with k_F)
    // while the W1, W2 share saturates at -1/(2 f_W^2). Scan k_F (mu = sqrt(M^2 + k_F^2)), with m_W = m_W,stage1 and the
    // B screening by the Fermi sea only (the pair parts of m_W and m_B, which reduce the repulsion, are left out, so the
    // window found is conservative), and find k_F* where the net gauge share changes sign (bisection).
    let net_at = |kfx: f64| { let mux = (p.m * p.m + kfx * kfx).sqrt(); let (a1, a2, a3, _, _) = shares(mux, kfx, mw1, 0.0); a1 + a2 + a3 };
    let (mut lo, mut hi) = (1e-3, 0.1);
    let bracket = net_at(lo) > 0.0 && net_at(hi) < 0.0;
    for _ in 0..200 { let mid = (lo * hi).sqrt(); if net_at(mid) > 0.0 { lo = mid } else { hi = mid } }
    let kfstar = (lo * hi).sqrt();
    r.check("S14", "zeugon-dominated window: the net gauge share attracts for k_F < k_F* (g_I = 1, g_N = 0.3)", bracket && net_at(0.5 * kfstar) > 0.0 && net_at(2.0 * kfstar) < 0.0,
        format!("k_F* = {:.6}, mu* = {:.6}; net share at k_F*/2 = {:.3}, at 2 k_F* = {:.3}", kfstar, (p.m * p.m + kfstar * kfstar).sqrt(), net_at(0.5 * kfstar), net_at(2.0 * kfstar)));
    r.val("kF_star", format!("{:.6}", kfstar));
    r.val("mu_star", format!("{:.6}", (p.m * p.m + kfstar * kfstar).sqrt()));

    // S15 zeugon-mediated binding of a spin-zero u-d pair in the VACUUM (no Fermi sea, no pair condensate): the zeugon
    // and the fermion-number boson are massless there, W1, W2 have the stage-I mass. Static potential between u and d
    // (spin singlet, T3 = 0): V(r) = [-(g_I^2/4) + g_N^2]/(4 pi r) + g_I^2 e^{-m_W r}/(4 pi r) (the W1 + W2 Yukawa part
    // of the axial exchange: 2 x 2 x (1/4)); reduced mass M0/2. Ground state of u'' = 2 m_r (V - E) u by Numerov
    // shooting and bisection on E (zero nodes). Binding needs g_N < g_I/2. The contact part of the W exchange,
    // (1/(2 f_W^2)) delta^3(r), shifts the energy to first order by (1/(2 f_W^2)) |psi(0)|^2, estimated with the
    // Coulomb ground state |psi(0)|^2 = 1/(pi a^3).
    {
        let mr = p.m / 2.0;
        let alpha = (gi * gi / 4.0 - gn * gn) / (4.0 * PI);
        let vpot = |rr: f64| (-(gi * gi / 4.0) + gn * gn) / (4.0 * PI * rr) + gi * gi * (-mw1 * rr).exp() / (4.0 * PI * rr);
        let e_coul = -alpha * alpha * mr / 2.0;
        let a_bohr = 1.0 / (alpha * mr);
        let shoot = |e: f64| -> (f64, usize) {
            let (rmax, n) = (40.0 * a_bohr, 200000usize);
            let h = rmax / n as f64;
            let kf_ = |rr: f64| 2.0 * mr * (vpot(rr) - e);
            let (mut up, mut uc) = (0.0f64, h);
            let (mut k0, mut k1) = (0.0f64, kf_(h));
            let mut nodes = 0usize;
            for i in 2..=n {
                let rr = i as f64 * h;
                let k2 = kf_(rr);
                let un = if i > 2 { (2.0 * uc * (1.0 + 5.0 * h * h * k1 / 12.0) - up * (1.0 - h * h * k0 / 12.0)) / (1.0 - h * h * k2 / 12.0) }
                         else { 2.0 * uc * (1.0 + 5.0 * h * h * k1 / 12.0) / (1.0 - h * h * k2 / 12.0) };
                if un * uc < 0.0 { nodes += 1; }
                up = uc; uc = un; k0 = k1; k1 = k2;
                if uc.abs() > 1e200 { break; }
            }
            (uc, nodes)
        };
        let (mut lo, mut hi) = (2.0 * e_coul, 1e-3 * e_coul);
        let mut flo = shoot(lo);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let fm = shoot(mid);
            if fm.1 == 0 && (fm.0 > 0.0) == (flo.0 > 0.0) { lo = mid; flo = fm; } else { hi = mid; }
        }
        let e0 = 0.5 * (lo + hi);
        let shift = 1.0 / (2.0 * mw1 * mw1 / (gi * gi)) / (PI * a_bohr.powi(3));
        r.check("S15", "in the vacuum the zeugon (minus the fermion-number boson) binds a spin-zero u-d pair; the W1, W2 core and contact change little", e0 < 0.0 && e0 > e_coul && (shift / e0).abs() < 0.1,
            format!("alpha_net = {:.6}, Bohr radius = {:.2}, 1/m_W = {:.2}; E_bind = {:.6e} (Coulomb {:.6e}); contact shift +{:.2e}", alpha, a_bohr, 1.0 / mw1, e0, e_coul, shift));
        r.val("alpha_net", format!("{:.6}", alpha));
        r.val("a_bohr", format!("{:.2}", a_bohr));
        r.val("E_bind", format!("{:.4e}", e0));
        r.val("E_coul", format!("{:.4e}", e_coul));
        r.val("E_contact_shift", format!("{:.2e}", shift));
        r.val("inv_m_W", format!("{:.2}", 1.0 / mw1));
    }

    // S16 evolution in time of a homogeneous pair field after a sudden change (a quench). From L_eff = Z_t |d_t Delta|^2
    // - V(|Delta|) with V = Omega_HS and Z_t fixed at its value at Delta0: 2 Z_t Delta'' = -V'(Delta), V'(Delta) =
    // 2 Delta/G - 8 Delta sum_k (1/E_- + 1/E_+). Start at Delta = 0.5 Delta0 at rest; classical fourth-order Runge-Kutta.
    // Checks: the energy Z_t Delta'^2 + V is conserved; the period (from the turning points of the numerical solution)
    // equals T = 2 int sqrt(Z_t/(E - V)) dDelta between the turning points (Gauss-Legendre in the angle variable).
    {
        let vp = |x: f64| 2.0 * x / g - 8.0 * x * sinv(x, &p);
        let x0 = 0.5 * d0;
        let e_tot = omega_hs(x0, g, &p);
        let (mut lo, mut hi) = (d0, 3.0 * d0);
        for _ in 0..100 { let mid = 0.5 * (lo + hi); if omega_hs(mid, g, &p) < e_tot { lo = mid } else { hi = mid } }
        let x1 = 0.5 * (lo + hi);
        let gl16: Vec<(f64, f64)> = {
            let n = 32usize; let mut v = vec![];
            for i in 1..=n {
                let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
                let mut dp = 1.0;
                for _ in 0..100 {
                    let (mut p0, mut p1) = (1.0f64, x);
                    for k in 2..=n { let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64; p0 = p1; p1 = p2; }
                    dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                    let dx = p1 / dp; x -= dx; if dx.abs() < 1e-15 { break; }
                }
                v.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
            }
            v
        };
        let mut t_quad = 0.0;
        for &(xg, wg) in gl16.iter() {
            let th = 0.5 * PI * (xg + 1.0);
            let x = 0.5 * (x0 + x1) - 0.5 * (x1 - x0) * th.cos();
            let dxdth = 0.5 * (x1 - x0) * th.sin();
            t_quad += 0.5 * PI * wg * dxdth * (zt / (e_tot - omega_hs(x, g, &p))).sqrt();
        }
        t_quad *= 2.0;
        let dt = t_quad / 4000.0;
        let (mut x, mut v, mut t) = (x0, 0.0f64, 0.0f64);
        let acc = |x: f64| -vp(x) / (2.0 * zt);
        let mut crossings = vec![];
        let mut traj = String::from("t\tDelta_over_Delta0\n");
        let mut emax: f64 = 0.0;
        for step in 0..12000 {
            let (k1x, k1v) = (v, acc(x));
            let (k2x, k2v) = (v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x));
            let (k3x, k3v) = (v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x));
            let (k4x, k4v) = (v + dt * k3v, acc(x + dt * k3x));
            let vn = v + dt / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
            let xn = x + dt / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
            if v < 0.0 && vn >= 0.0 { crossings.push(t + dt * (-v) / (vn - v)); }
            x = xn; v = vn; t += dt;
            emax = emax.max(((zt * v * v + omega_hs(x, g, &p)) - e_tot).abs());
            if step % 20 == 0 { traj.push_str(&format!("{:.6}\t{:.8}\n", t, x / d0)); }
        }
        let t_num = if crossings.len() >= 2 { (crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64 } else { f64::NAN };
        fs::write(dir.join("superfluid_evolution.tsv"), traj).expect("write");
        let t_small = 2.0 * PI / omega_a;
        r.check("S16", "evolution after a quench to Delta = Delta0/2: energy conserved, period of the numerical solution = quadrature period", emax / e_tot.abs() < 1e-8 && (t_num / t_quad - 1.0).abs() < 1e-6,
            format!("period {:.6} (Runge-Kutta), {:.6} (quadrature); small-oscillation period 2 pi/omega_A = {:.6}; largest energy error {:.1e}; turning points {:.6} and {:.6} Delta0", t_num, t_quad, t_small, emax, x0 / d0, x1 / d0));
        r.val("T_quench", format!("{:.6}", t_quad));
        r.val("T_small", format!("{:.6}", t_small));
        r.val("x1_quench", format!("{:.6}", x1 / d0));
    }

    // S17 the oscillating condensate as a source of gravity. Energy density and pressure of a homogeneous pair field
    // (from L_eff, with the vacuum value V(Delta0) removed; the vacuum part is the cosmological-constant term of the
    // document on the cosmological constant): rho = Z_t Delta'^2 + U, p = Z_t Delta'^2 - U, U = V(Delta) - V(Delta0).
    // (a) The equation of state averaged over one period of the quench oscillation of S16, <w> = (<K> - <U>)/(<K> + <U>),
    // and for a small oscillation (start at 0.95 Delta0), where <w> -> 0 (a harmonic oscillation has <K> = <U>): the
    // oscillating condensate behaves like pressureless matter (dust), as a dark-matter candidate must.
    // (b) In a flat FLRW universe, a'/a = H = sqrt(rho/(3 m^2)) (m^2 = 1/(8 pi G) in units of Lambda; chosen so that
    // H = 0.05 omega_A at the start, a toy separation of scales), 2 Z_t (Delta'' + 3 H Delta') = -V'(Delta): rho a^3 tends
    // to a constant (dust dilution) as the oscillation becomes harmonic.
    {
        let vp = |x: f64| 2.0 * x / g - 8.0 * x * sinv(x, &p);
        let umin = om0;
        let avg_w = |x0: f64| -> (f64, f64) {
            // integrate one period with RK4 and average K and U over it (trapezoid in time)
            let e_tot = omega_hs(x0, g, &p);
            let tper = 2.0 * PI / omega_a;
            let dt = tper / 8000.0;
            let acc = |x: f64| -vp(x) / (2.0 * zt);
            let (mut x, mut v, mut t) = (x0, 0.0f64, 0.0f64);
            let (mut sk, mut su, mut tt) = (0.0, 0.0, 0.0);
            let mut prev_v = 0.0f64;
            let mut started = false;
            loop {
                let (k1x, k1v) = (v, acc(x));
                let (k2x, k2v) = (v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x));
                let (k3x, k3v) = (v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x));
                let (k4x, k4v) = (v + dt * k3v, acc(x + dt * k3x));
                let kin0 = zt * v * v; let u0 = omega_hs(x, g, &p) - umin;
                v += dt / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
                x += dt / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
                let kin1 = zt * v * v; let u1 = omega_hs(x, g, &p) - umin;
                sk += 0.5 * dt * (kin0 + kin1); su += 0.5 * dt * (u0 + u1); tt += dt; t += dt;
                if v > 0.0 { started = true; }
                if started && prev_v < 0.0 && v >= 0.0 {
                    // remove the part of the last step that lies beyond the return to the turning point
                    let frac = v / (v - prev_v);
                    sk -= frac * dt * kin1; su -= frac * dt * u1; tt -= frac * dt;
                    break;
                }
                prev_v = v;
                if t > 10.0 * tper { break; }
            }
            let _ = e_tot;
            let (kk, uu) = (sk / tt, su / tt);
            ((kk - uu) / (kk + uu), tt)
        };
        let (w_big, _) = avg_w(0.5 * d0);
        let (w_small, _) = avg_w(0.95 * d0);
        // (b) FLRW
        let x0 = 0.5 * d0;
        let rho0 = omega_hs(x0, g, &p) - umin;
        let h0 = 0.05 * omega_a;
        let m2 = rho0 / (3.0 * h0 * h0);
        let rhs = |x: f64, v: f64, a: f64| -> (f64, f64, f64) {
            let rho = zt * v * v + omega_hs(x, g, &p) - umin;
            let h = (rho.max(0.0) / (3.0 * m2)).sqrt();
            (v, -vp(x) / (2.0 * zt) - 3.0 * h * v, a * h)
        };
        let tper = 2.0 * PI / omega_a;
        let dt = tper / 400.0;
        let (mut x, mut v, mut a) = (x0, 0.0f64, 1.0f64);
        let mut rho_a3 = vec![];
        let nsteps = 400 * 60;
        let mut acc_rho = 0.0; let mut cnt = 0;
        for step in 0..nsteps {
            let (a1, b1, c1) = rhs(x, v, a);
            let (a2, b2, c2) = rhs(x + 0.5 * dt * a1, v + 0.5 * dt * b1, a + 0.5 * dt * c1);
            let (a3, b3, c3) = rhs(x + 0.5 * dt * a2, v + 0.5 * dt * b2, a + 0.5 * dt * c2);
            let (a4, b4, c4) = rhs(x + dt * a3, v + dt * b3, a + dt * c3);
            x += dt / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
            v += dt / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
            a += dt / 6.0 * (c1 + 2.0 * c2 + 2.0 * c3 + c4);
            acc_rho += (zt * v * v + omega_hs(x, g, &p) - umin) * a.powi(3); cnt += 1;
            if (step + 1) % 400 == 0 { rho_a3.push(acc_rho / cnt as f64); acc_rho = 0.0; cnt = 0; }
        }
        let n = rho_a3.len();
        let late = (rho_a3[n - 1] / rho_a3[n - 11] - 1.0).abs();
        let early = (rho_a3[10] / rho_a3[0] - 1.0).abs();
        r.check("S17", "oscillating condensate: <w> -> 0 for small oscillations (dust); in FLRW rho a^3 tends to a constant", w_small.abs() < 5e-3 && w_big.abs() < 0.2 && late < early && late < 1e-2,
            format!("<w> = {:.5} (quench to Delta0/2), {:.6} (start at 0.95 Delta0); FLRW: a grows to {:.4} in 60 periods; rho a^3 changes by {:.2e} over periods 0-10 and by {:.2e} over periods 50-60", w_big, w_small, a, early, late));
        r.val("w_quench", format!("{:.5}", w_big));
        r.val("w_small", format!("{:.6}", w_small));
        r.val("a_end", format!("{:.4}", a));
        r.val("rho_a3_early", format!("{:.2e}", early));
        r.val("rho_a3_late", format!("{:.2e}", late));
    }

    // S18 torsion. In the Einstein-Cartan extension of general relativity (and in Lord's gauge theory with an
    // independent connection) the torsion is fixed algebraically by the spin density of the dark spinor, the axial
    // current J5^mu = psi-bar g^mu g5 psi (= chi-bar g^mu g5 chi: the stage-I rotation leaves it unchanged), and
    // eliminating it adds the contact term -(3 pi G/2) J5_mu J5^mu. The source of torsion in the superfluid ground state
    // is <J5^mu>. By the Hellmann-Feynman theorem <chi-dagger X chi> = dOmega/db for h -> h + b X; with X = Sigma_z
    // (spatial component J5^z) and X = g5 (time component J5^0), Omega(b) from the 16 x 16 Nambu-Gorkov matrix
    // (eigenvalue sums on the grid of S10), central differences b = +-1e-4.
    {
        let sigz = mm(&g5, &mm(&g0, &g3)); // Sigma_z = g5 g0 g3
        let xs = [kron(&sigz, &i2), kron(&g5, &i2), id(8)]; // the identity is a control: it must give the density
        let edges: Vec<f64> = {
            let mut e = vec![0.0];
            for i in 1..=8 { e.push((kf - 0.08) * i as f64 / 8.0); }
            for i in 1..=40 { e.push(kf - 0.08 + 0.16 * i as f64 / 40.0); }
            for i in 1..=8 { e.push(kf + 0.08 + (1.0 - kf - 0.08) * i as f64 / 8.0); }
            e
        };
        let mut res = [0.0f64; 3];
        let mut scale = 0.0f64;
        for (ix, xm) in xs.iter().enumerate() {
            let om_b = |b: f64| -> f64 {
                let mut s_ = 0.0;
                for w in edges.windows(2) {
                    let (a0, b0) = (w[0], w[1]);
                    for &(xk, wk) in gl8.iter() {
                        let k = 0.5 * (a0 + b0) + 0.5 * (b0 - a0) * xk;
                        let mut ang = 0.0;
                        for &(xc, wc) in gl8.iter() {
                            let st = (1.0 - xc * xc).sqrt();
                            let kv = [k * st, 0.0, k * xc];
                            let mut bm = bdg(kv, d0);
                            // h(k) -> h(k) + b X in the particle block; -h(-k)^T -> -(h(-k) + b X)^T in the hole block
                            let xt = tr(xm);
                            for i in 0..8 { for j in 0..8 { bm[i][j] = bm[i][j].add(xm[i][j].mul(Z(b, 0.0))); bm[i + 8][j + 8] = bm[i + 8][j + 8].add(xt[i][j].mul(Z(-b, 0.0))); } }
                            let ev = herm_eigs(&bm);
                            let pos: f64 = ev.iter().filter(|x| **x > 0.0).sum();
                            ang += wc * (-0.5 * pos);
                        }
                        s_ += 0.5 * (b0 - a0) * wk * k * k * ang;
                    }
                }
                s_ / (4.0 * PI * PI)
            };
            let hb = 1e-4;
            res[ix] = (om_b(hb) - om_b(-hb)) / (2.0 * hb);
            // for the identity the result is the density of dark spinors minus antiparticles (normal-ordered: the
            // constant (1/2) tr h of the Nambu-Gorkov form, i.e. the filled Dirac sea, is left out); it must equal the
            // BCS density sum_k [2 (1 - (eps - mu)/E_-) - 2 (1 - (eps + mu)/E_+)]
            if ix == 1 { scale = sumk(&|k| 2.0 * (1.0 - (eps(k, &p) - p.mu) / em(k, d0, &p)) - 2.0 * (1.0 - (eps(k, &p) + p.mu) / ep(k, d0, &p)), &p); }
        }
        r.check("S18", "torsion: the axial current (spin density) of the spin-zero superfluid ground state vanishes, <J5^z> = <J5^0> = 0, so the condensate is no source of torsion", res[0].abs() < 1e-9 * scale.max(1e-3) && res[1].abs() < 1e-9 * scale.max(1e-3) && (res[2] / scale - 1.0).abs() < 1e-5,
            format!("<J5^z> = {:.2e}, <J5^0> = {:.2e}; control: the same derivative for the number density gives {:.6e}, the BCS density {:.6e}", res[0], res[1], res[2], scale));
        r.val("n_BCS", format!("{:.4e}", scale));
        r.val("J5z", format!("{:.1e}", res[0]));
        r.val("J50", format!("{:.1e}", res[1]));
    }

    // S19 a static self-gravitating example: a ball of condensed pairs (a Newtonian "boson star", the ground state of the
    // Schroedinger-Poisson system) when the pair-pair interaction is negligible. Units hbar = G = m = 1 (m: mass of a
    // pair): -(1/2) lap f + V f = eps f, lap V = 4 pi f^2; the solution with f(0) = 1, V(0) = 0 and no node is found by
    // shooting on eps (RK4, bisection). Scale invariance (f -> l^2 f, r -> r/l, N -> l N) makes N R99 a pure number:
    // R99 = (N R99) hbar^2/(G M m^2), with N = int f^2 d^3r = M/m and R99 the radius that contains 99 per cent of the mass.
    // Checks: the virial theorem 2K + W = 0 (K = (1/2) int |grad f|^2, W = -int N(r) dN(r)/r).
    {
        let rhs = |r: f64, y: [f64; 4], eps: f64| -> [f64; 4] {
            [y[1], -2.0 / r * y[1] + 2.0 * (y[2] - eps) * y[0], y[3], -2.0 / r * y[3] + 4.0 * PI * y[0] * y[0]]
        };
        let h = 1e-3;
        let run = |eps: f64, keep: bool| -> (i32, Vec<(f64, f64, f64)>) {
            let mut r = 1e-6; let mut y = [1.0, 0.0, 0.0, 0.0];
            let mut prof = vec![];
            while r < 12.0 {
                let k1 = rhs(r, y, eps);
                let y2: Vec<f64> = (0..4).map(|i| y[i] + 0.5 * h * k1[i]).collect();
                let k2 = rhs(r + 0.5 * h, [y2[0], y2[1], y2[2], y2[3]], eps);
                let y3: Vec<f64> = (0..4).map(|i| y[i] + 0.5 * h * k2[i]).collect();
                let k3 = rhs(r + 0.5 * h, [y3[0], y3[1], y3[2], y3[3]], eps);
                let y4: Vec<f64> = (0..4).map(|i| y[i] + h * k3[i]).collect();
                let k4 = rhs(r + h, [y4[0], y4[1], y4[2], y4[3]], eps);
                for i in 0..4 { y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); }
                r += h;
                if keep { prof.push((r, y[0], y[1])); }
                if y[0] < 0.0 { return (-1, prof); }
                if y[0] > 2.0 { return (1, prof); }
                if keep && y[1] > 0.0 && r > 3.0 { return (0, prof); }
            }
            (0, prof)
        };
        let (mut lo, mut hi) = (0.0, 10.0);
        for _ in 0..60 { let mid = 0.5 * (lo + hi); if run(mid, false).0 > 0 { lo = mid } else { hi = mid } }
        let (_, prof) = run(lo, true);
        let (mut n, mut kin, mut w) = (0.0, 0.0, 0.0);
        let mut cum = vec![];
        for &(r, f, fp) in prof.iter() {
            let dn = 4.0 * PI * f * f * r * r * h;
            w -= (n + 0.5 * dn) * dn / r;
            n += dn;
            kin += 0.5 * fp * fp * 4.0 * PI * r * r * h;
            cum.push((r, n));
        }
        let r99 = cum.iter().find(|(_, c)| *c >= 0.99 * n).map(|x| x.0).unwrap_or(f64::NAN);
        let virial = (2.0 * kin + w) / w.abs();
        r.check("S19", "static example: the self-gravitating ball of condensed pairs (Schroedinger-Poisson ground state); N R99 is a pure number; virial theorem", virial.abs() < 2e-3 && (n * r99 - 9.95).abs() < 0.05,
            format!("N R99 = {:.4} (R99 = {:.4} and N = {:.5} for f(0) = 1, units hbar = G = m = 1; the value 9.95 of the literature is the reference), (2K + W)/|W| = {:.1e}", n * r99, r99, n, virial));
        r.val("SP_NR99", format!("{:.3}", n * r99));
        r.val("SP_virial", format!("{:.1e}", virial));
    }

    // curves for the figures
    let mut pot = String::from("Delta\tOmega_HS\tGamma_CJT\tE_KS0\tE_KSlam\n");
    for i in 0..=120 {
        let d = 0.0025 * i as f64;
        pot.push_str(&format!("{:.5}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\n", d, omega_hs(d, g, &p), gamma_cjt(d, g, &p), e_ks(d, g, 0.0, &p), e_ks(d, g, lam, &p)));
    }
    fs::write(dir.join("superfluid_potentials.tsv"), pot).expect("write");
    let mut sp = String::from("k\tE_minus\tE_plus\tE_normal\n");
    for i in 0..=200 { let k = i as f64 / 200.0; sp.push_str(&format!("{:.4}\t{:.10e}\t{:.10e}\t{:.10e}\n", k, em(k, d0, &p), ep(k, d0, &p), (eps(k, &p) - p.mu).abs())); }
    fs::write(dir.join("superfluid_spectrum.tsv"), sp).expect("write");
    let mut gsc = String::from("G\tgap\n");
    for i in 1..=40 { let gg = 0.15 * i as f64; gsc.push_str(&format!("{:.3}\t{:.10e}\n", gg, 2.0 * gap(gg, &p).unwrap_or(0.0))); }
    fs::write(dir.join("superfluid_gapscan.tsv"), gsc).expect("write");

    let verdict = if r.fail == 0 { "ALL PASS".to_string() } else { format!("{} FAILED", r.fail) };
    r.lines.push(format!("verdict: {} of {} checks pass: {}", r.tot - r.fail, r.tot, verdict));
    let txt = r.lines.join("\n") + "\n";
    print!("{}", txt);
    fs::write(&rpath, &txt).expect("report");
    fs::write(&vpath, r.vals.iter().map(|(k, v)| format!("{}\t{}\n", k, v)).collect::<String>()).expect("values");
    if r.fail > 0 { std::process::exit(1); }
}
