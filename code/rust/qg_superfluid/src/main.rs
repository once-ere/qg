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
//! zeugon contribution to G and the screened exchanges of the massive vectors.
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
    let fs_avg = |mass: f64| (1.0 + 4.0 * kf * kf / (mass * mass)).ln() / (8.0 * kf * kf);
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
    r.val("m_W", format!("{}", mw));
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
