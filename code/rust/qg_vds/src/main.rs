//! qg_vds: (A) exact Grassmann checks of the field equations of the dark spinor with the potential Vds, and
//! (B) the stage-I effective potential of Vds in the Hubbard-Stratonovich mean field, with its spontaneous breaking.
//!
//! (A) GRASSMANN ALGEBRA. The 8 components Upsilon_{alpha i} (alpha = spinor index 0..3, i = isospin index 0..1, stored
//! at position 2 alpha + i, the order of a Kronecker product spinor x isospin) and the 8 components of the Dirac
//! adjoint are 16 anticommuting generators. An element of the algebra is a sum of monomials (a set of generators in
//! increasing order, stored as a bit mask) with exact complex rational coefficients. The left derivative d/d theta_k of
//! a monomial removes theta_k with the sign (-1)^(number of generators before it). Checks:
//!   A01  d/d(bar psi_k) (bar psi psi)^2 = 2 (bar psi psi) psi_k                         (the scalar term of Vds)
//!   A02  d/d(bar psi_k) (bar psi i g5 tau3 psi)^2 = 2 (bar psi i g5 tau3 psi) (i g5 tau3 psi)_k (isovector pseudoscalar)
//!   A03  d/d(bar psi_k) (Phi^dagger Phi) = 2 (A bar psi^T)_k Phi, with Phi = psi^T M psi, M = (C g5) x (i s2 s3),
//!        Phi^dagger = bar psi A bar psi^T, A = (g0 x 1) M^dagger (g0 x 1)                 (the pair term)
//!   A04  psi^T ((C g5) x (i s2 s3)) psi = -2 psi_u^T (C g5) psi_d, and psi^T (C x i s2) psi = 0 (a spin-zero pair must be
//!        an isospin triplet).
//! (B) THE STAGE-I POTENTIAL. With auxiliary fields sigma, pi, the mean-field Lagrangian is
//!   bar psi (i g.d - m - sigma - i pi g5) psi - sigma^2/(4 G_S) - pi^2/(4 G_P),
//! and integrating out the dark spinor (two isospin components, N_I = 2, each a Dirac field whose negative-energy sea
//! contributes -2 E_k per momentum) with a sharp cutoff Lambda on the size of the 3-momentum gives
//!   V(sigma, pi) = sigma^2/(4 G_S) + pi^2/(4 G_P) - 2 N_I [I(M) - I(0)],   M^2 = (m + sigma)^2 + pi^2,
//!   I(M) = (1/(2 pi^2)) int_0^Lambda k^2 sqrt(k^2 + M^2) dk  (closed form below).
//! Units: Lambda = 1. Checks:
//!   B01  the closed form of I(M) agrees with a Simpson quadrature to 1e-12;
//!   B02  the critical coupling G_c = pi^2/(N_I Lambda^2): below it the only extremum on the pi axis is pi = 0;
//!   B03  m = 0, G_P = 1.2 G_c > G_S = 0.8 G_c: the minimum lies on the pi axis at pi0 = M0 > 0 with V < 0; the origin is
//!        a maximum along pi (the double well, a Mexican hat tilted toward pi); the sigma direction is stable there;
//!   B04  m = 0.02 Lambda: the minimum (sigma0, pi0) found by Newton's method still has pi0 != 0 (pseudoscalar
//!        condensate, stage I) and is a minimum (positive Hessian);
//!   B05  with G_S and G_P exchanged the minimum lies on the sigma axis (no breaking of SU(2,2)): stage I needs G_P > G_S;
//!   B06  the SU(2,2)-invariant Hermitian form on the six spin pairs (C, C g5, C g^mu g5) is diag(-1, 1, 1, -1, -1, -1):
//!        an invariant pair interaction that attracts in the C g5 channel repels in the C channel;
//!   B07  in the stage-I vacuum psi = exp(-i pi g5 tau3/4) chi: psi-bar i g5 tau3 psi = chi-bar chi; the u-d pairs are unchanged.
//!   B08  in that vacuum W1, W2 couple to axial currents of chi, the zeugon W3 to a vector current.
//!   B09  the mass of W1, W2 at the first breaking: m_W^2 = g_I^2 f_W^2, by the energy of a constant twist and by the closed form.
//!
//! HOW TO RUN (from code/rust):  cargo run --release -p qg_vds -- ../../reports/vds_rust.txt ../../data/vds.tsv
#![allow(non_snake_case)]

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fs;

// ------------------------------------------------------------------------------------------- exact complex rationals
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q(i128, i128);
impl Q {
    fn new(n: i128, d: i128) -> Q {
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q(s * n / g, s * d / g)
    }
    fn add(self, o: Q) -> Q {
        Q::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1)
    }
    fn mul(self, o: Q) -> Q {
        Q::new(self.0 * o.0, self.1 * o.1)
    }
    fn neg(self) -> Q {
        Q(-self.0, self.1)
    }
    fn z(&self) -> bool {
        self.0 == 0
    }
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct C(Q, Q);
impl C {
    fn r(n: i128) -> C {
        C(Q(n, 1), Q(0, 1))
    }
    fn i(n: i128) -> C {
        C(Q(0, 1), Q(n, 1))
    }
    fn add(self, o: C) -> C {
        C(self.0.add(o.0), self.1.add(o.1))
    }
    fn mul(self, o: C) -> C {
        C(self.0.mul(o.0).add(self.1.mul(o.1).neg()), self.0.mul(o.1).add(self.1.mul(o.0)))
    }
    fn conj(self) -> C {
        C(self.0, self.1.neg())
    }
    fn z(&self) -> bool {
        self.0.z() && self.1.z()
    }
}
type M = Vec<Vec<C>>;
fn mm(a: &M, b: &M) -> M {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| (0..n).fold(C::r(0), |s, k| s.add(a[i][k].mul(b[k][j])))).collect()).collect()
}
fn kron(a: &M, b: &M) -> M {
    let (na, nb) = (a.len(), b.len());
    let mut c = vec![vec![C::r(0); na * nb]; na * nb];
    for i in 0..na {
        for j in 0..na {
            for k in 0..nb {
                for l in 0..nb {
                    c[i * nb + k][j * nb + l] = a[i][j].mul(b[k][l]);
                }
            }
        }
    }
    c
}
fn dag(a: &M) -> M {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i].conj()).collect()).collect()
}
fn scal(a: &M, s: C) -> M {
    a.iter().map(|r| r.iter().map(|x| x.mul(s)).collect()).collect()
}

// ------------------------------------------------------------------------------------------- Grassmann algebra
#[derive(Clone, Debug, PartialEq)]
struct Gr(BTreeMap<u32, C>);
impl Gr {
    fn zero() -> Gr {
        Gr(BTreeMap::new())
    }
    fn gen(k: usize) -> Gr {
        let mut m = BTreeMap::new();
        m.insert(1u32 << k, C::r(1));
        Gr(m)
    }
    fn scale(&self, s: C) -> Gr {
        let mut m = BTreeMap::new();
        for (k, v) in &self.0 {
            let w = v.mul(s);
            if !w.z() {
                m.insert(*k, w);
            }
        }
        Gr(m)
    }
    fn add(&self, o: &Gr) -> Gr {
        let mut m = self.0.clone();
        for (k, v) in &o.0 {
            let e = m.entry(*k).or_insert(C::r(0));
            *e = e.add(*v);
        }
        m.retain(|_, v| !v.z());
        Gr(m)
    }
    fn mul(&self, o: &Gr) -> Gr {
        let mut m: BTreeMap<u32, C> = BTreeMap::new();
        for (a, va) in &self.0 {
            for (b, vb) in &o.0 {
                if a & b != 0 {
                    continue;
                }
                // sign of the reordering: number of pairs (i in a, j in b) with i > j
                let mut inv = 0u32;
                let mut bb = *b;
                while bb != 0 {
                    let j = bb.trailing_zeros();
                    inv += (a >> (j + 1)).count_ones();
                    bb &= bb - 1;
                }
                let s = if inv % 2 == 0 { C::r(1) } else { C::r(-1) };
                let e = m.entry(a | b).or_insert(C::r(0));
                *e = e.add(va.mul(*vb).mul(s));
            }
        }
        m.retain(|_, v| !v.z());
        Gr(m)
    }
    /// Left derivative with respect to generator k.
    fn dl(&self, k: usize) -> Gr {
        let mut m = BTreeMap::new();
        for (a, v) in &self.0 {
            if a & (1 << k) != 0 {
                let before = (a & ((1u32 << k) - 1)).count_ones();
                let s = if before % 2 == 0 { C::r(1) } else { C::r(-1) };
                m.insert(a & !(1 << k), v.mul(s));
            }
        }
        Gr(m)
    }
}
fn psi(k: usize) -> Gr {
    Gr::gen(k)
}
fn pbar(k: usize) -> Gr {
    Gr::gen(8 + k)
}
/// bar psi G psi
fn bil(g: &M) -> Gr {
    let mut s = Gr::zero();
    for i in 0..8 {
        for j in 0..8 {
            if !g[i][j].z() {
                s = s.add(&pbar(i).mul(&psi(j)).scale(g[i][j]));
            }
        }
    }
    s
}
/// psi^T M psi
fn pair(m: &M) -> Gr {
    let mut s = Gr::zero();
    for i in 0..8 {
        for j in 0..8 {
            if !m[i][j].z() {
                s = s.add(&psi(i).mul(&psi(j)).scale(m[i][j]));
            }
        }
    }
    s
}
/// bar psi A bar psi^T
fn pairbar(a: &M) -> Gr {
    let mut s = Gr::zero();
    for i in 0..8 {
        for j in 0..8 {
            if !a[i][j].z() {
                s = s.add(&pbar(i).mul(&pbar(j)).scale(a[i][j]));
            }
        }
    }
    s
}

// ------------------------------------------------------------------------------------------- the stage-I potential
const NI: f64 = 2.0;
fn i_m(m: f64) -> f64 {
    // (1/(2 pi^2)) int_0^1 k^2 sqrt(k^2 + m^2) dk, closed form; the M^4 log term vanishes at M = 0
    let s = (1.0 + m * m).sqrt();
    let lg = if m > 0.0 { m.powi(4) * ((1.0 + s) / m).ln() } else { 0.0 };
    ((2.0 + m * m) * s - lg) / (16.0 * PI * PI)
}
fn j_m(m: f64) -> f64 {
    // (1/(2 pi^2)) int_0^1 k^2 / sqrt(k^2 + m^2) dk
    let s = (1.0 + m * m).sqrt();
    let lg = if m > 0.0 { m * m * ((1.0 + s) / m).ln() } else { 0.0 };
    (s - lg) / (4.0 * PI * PI)
}
fn simpson(f: &dyn Fn(f64) -> f64, n: usize) -> f64 {
    let h = 1.0 / n as f64;
    let mut s = f(0.0) + f(1.0);
    for k in 1..n {
        s += f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}
fn vpot(sg: f64, pi: f64, m: f64, gs: f64, gp: f64) -> f64 {
    let mm = ((m + sg) * (m + sg) + pi * pi).sqrt();
    sg * sg / (4.0 * gs) + pi * pi / (4.0 * gp) - 2.0 * NI * (i_m(mm) - i_m(0.0))
}
fn grad(sg: f64, pi: f64, m: f64, gs: f64, gp: f64) -> (f64, f64) {
    let mm = ((m + sg) * (m + sg) + pi * pi).sqrt();
    let j = j_m(mm);
    (sg / (2.0 * gs) - 2.0 * NI * (m + sg) * j, pi / (2.0 * gp) - 2.0 * NI * pi * j)
}
fn hess(sg: f64, pi: f64, m: f64, gs: f64, gp: f64) -> [[f64; 2]; 2] {
    let h = 1e-6;
    let (a1, b1) = grad(sg + h, pi, m, gs, gp);
    let (a0, b0) = grad(sg - h, pi, m, gs, gp);
    let (a3, b3) = grad(sg, pi + h, m, gs, gp);
    let (a2, b2) = grad(sg, pi - h, m, gs, gp);
    [[(a1 - a0) / (2.0 * h), (a3 - a2) / (2.0 * h)], [(b1 - b0) / (2.0 * h), (b3 - b2) / (2.0 * h)]]
}
fn newton(mut sg: f64, mut pi: f64, m: f64, gs: f64, gp: f64) -> (f64, f64) {
    for _ in 0..200 {
        let (g1, g2) = grad(sg, pi, m, gs, gp);
        let hh = hess(sg, pi, m, gs, gp);
        let det = hh[0][0] * hh[1][1] - hh[0][1] * hh[1][0];
        let ds = (hh[1][1] * g1 - hh[0][1] * g2) / det;
        let dp = (-hh[1][0] * g1 + hh[0][0] * g2) / det;
        sg -= ds;
        pi -= dp;
        if ds.abs() + dp.abs() < 1e-15 {
            break;
        }
    }
    (sg, pi)
}
/// Root of 1/(2 G) = 2 N_I J(M) by bisection on (0, 1].
fn gap_root(g: f64) -> Option<f64> {
    let f = |m: f64| 1.0 / (2.0 * g) - 2.0 * NI * j_m(m);
    let (mut lo, mut hi) = (1e-14, 1.0);
    if f(lo) * f(hi) > 0.0 {
        return None;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(lo) * f(mid) <= 0.0 { hi = mid } else { lo = mid }
    }
    Some(0.5 * (lo + hi))
}

struct Rep {
    lines: Vec<String>,
    vals: Vec<(String, String)>,
    fail: usize,
    tot: usize,
}
impl Rep {
    fn check(&mut self, id: &str, what: &str, ok: bool, d: String) {
        self.tot += 1;
        if !ok {
            self.fail += 1;
        }
        self.lines.push(format!("{} {}: {} ({})", id, what, if ok { "PASS" } else { "FAIL" }, d));
    }
    fn val(&mut self, k: &str, v: String) {
        self.vals.push((k.into(), v));
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rpath = a.get(1).cloned().unwrap_or("vds_rust.txt".into());
    let vpath = a.get(2).cloned().unwrap_or("vds.tsv".into());
    let mut r = Rep { lines: vec!["qg_vds: field equations (Grassmann) and the stage-I potential of Vds".into()], vals: vec![], fail: 0, tot: 0 };

    // Dirac matrices (chiral basis), g5, C
    let z = C::r(0);
    let o = C::r(1);
    let s1: M = vec![vec![z, o], vec![o, z]];
    let s2: M = vec![vec![z, C::i(-1)], vec![C::i(1), z]];
    let s3: M = vec![vec![o, z], vec![z, C::r(-1)]];
    let id2: M = vec![vec![o, z], vec![z, o]];
    let blk = |a: &M, b: &M| -> M {
        let mut g = vec![vec![z; 4]; 4];
        for i in 0..2 {
            for j in 0..2 {
                g[i][j + 2] = a[i][j];
                g[i + 2][j] = b[i][j];
            }
        }
        g
    };
    let neg = |m: &M| scal(m, C::r(-1));
    let g0 = blk(&id2, &id2);
    let g1 = blk(&s1, &neg(&s1));
    let g2 = blk(&s2, &neg(&s2));
    let g3 = blk(&s3, &neg(&s3));
    let g5 = scal(&mm(&mm(&g0, &g1), &mm(&g2, &g3)), C::i(1));
    let cc = scal(&mm(&g2, &g0), C::i(1));
    let id8 = kron(&kron(&id2, &id2), &id2);
    let isym = mm(&scal(&s2, C::i(1)), &s3); // i s2 s3
    let ianti = scal(&s2, C::i(1)); // i s2

    // A01
    let s = bil(&id8);
    let ok1 = (0..8).all(|k| s.mul(&s).dl(8 + k) == s.mul(&psi(k)).scale(C::r(2)));
    r.check("A01", "d/d(bar psi) (bar psi psi)^2 = 2 (bar psi psi) psi", ok1, "8 components, exact Grassmann algebra".into());
    // A02
    let ig5 = kron(&scal(&g5, C::i(1)), &s3); // the isovector pseudoscalar density i g5 (x) tau3 (stage I)
    let p = bil(&ig5);
    let ok2 = (0..8).all(|k| {
        let mut rhs = Gr::zero();
        for j in 0..8 {
            if !ig5[k][j].z() {
                rhs = rhs.add(&p.mul(&psi(j)).scale(ig5[k][j]));
            }
        }
        p.mul(&p).dl(8 + k) == rhs.scale(C::r(2))
    });
    r.check("A02", "d/d(bar psi) (bar psi i g5 tau3 psi)^2 = 2 (bar psi i g5 tau3 psi) (i g5 tau3 psi)", ok2, "8 components".into());
    // A03
    let mpair = kron(&mm(&cc, &g5), &isym);
    let g0x = kron(&g0, &id2);
    let amat = mm(&mm(&g0x, &dag(&mpair)), &g0x);
    let phi = pair(&mpair);
    let phib = pairbar(&amat);
    let ok3 = (0..8).all(|k| {
        let mut col = Gr::zero();
        for j in 0..8 {
            if !amat[k][j].z() {
                col = col.add(&pbar(j).scale(amat[k][j]));
            }
        }
        phib.mul(&phi).dl(8 + k) == col.mul(&phi).scale(C::r(2))
    });
    let anti_a = (0..8).all(|i| (0..8).all(|j| amat[i][j].add(amat[j][i]).z()));
    r.check("A03", "d/d(bar psi) (Phi^dagger Phi) = 2 (A bar psi^T) Phi for the pair (C g5) x (i s2 s3)", ok3 && anti_a,
        format!("A antisymmetric: {}", anti_a));
    // A04
    let mut ud = Gr::zero();
    let cg5 = mm(&cc, &g5);
    for al in 0..4 {
        for be in 0..4 {
            if !cg5[al][be].z() {
                ud = ud.add(&psi(2 * al).mul(&psi(2 * be + 1)).scale(cg5[al][be]));
            }
        }
    }
    let ok4 = phi == ud.scale(C::r(-2)) && pair(&kron(&cc, &ianti)) == Gr::zero() && phi != Gr::zero();
    r.check("A04", "psi^T((C g5) x i s2 s3)psi = -2 psi_u^T (C g5) psi_d; psi^T (C x i s2) psi = 0", ok4, "spin-zero pairs are isospin triplets".into());

    // B01
    let mut err: f64 = 0.0;
    for &m in &[0.0, 0.1, 0.3, 0.7, 1.5] {
        let num = simpson(&|k: f64| k * k * (k * k + m * m).sqrt() / (2.0 * PI * PI), 20000);
        let numj = simpson(&|k: f64| if k == 0.0 && m == 0.0 { 0.0 } else { k * k / (k * k + m * m).sqrt() / (2.0 * PI * PI) }, 20000);
        err = err.max((num - i_m(m)).abs()).max((numj - j_m(m)).abs());
    }
    r.check("B01", "closed forms of I(M) and J(M) agree with Simpson quadrature", err < 1e-12, format!("largest difference {:.2e}", err));
    // B02
    let gc = PI * PI / NI;
    r.val("G_c", format!("{:.10}", gc));
    let below = gap_root(0.9 * gc).is_none();
    r.check("B02", "critical coupling G_c = pi^2/(N_I Lambda^2); no non-zero root below it", below && (j_m(0.0) - 1.0 / (4.0 * PI * PI)).abs() < 1e-15,
        format!("G_c Lambda^2 = {:.10}", gc));
    // B03
    let (gp, gs) = (1.2 * gc, 0.8 * gc);
    r.val("G_P", format!("{:.10}", gp));
    r.val("G_S", format!("{:.10}", gs));
    let m0 = gap_root(gp).unwrap_or(f64::NAN);
    let vmin = vpot(0.0, m0, 0.0, gs, gp);
    let h0 = hess(0.0, m0, 0.0, gs, gp);
    let h_origin = hess(0.0, 1e-7, 0.0, gs, gp);
    let ok_b3 = m0 > 0.0 && vmin < 0.0 && h0[0][0] > 0.0 && h0[1][1] > 0.0 && h_origin[1][1] < 0.0;
    r.check("B03", "m = 0, G_P > G_c > G_S: minimum on the pi axis, V < 0, origin a maximum along pi", ok_b3,
        format!("pi0 = M0 = {:.10}, V_min = {:.6e}, V_ss = {:.6}, V_pp = {:.6}, V_pp(origin) = {:.6}", m0, vmin, h0[0][0], h0[1][1], h_origin[1][1]));
    r.val("M0", format!("{:.10}", m0));
    r.val("Vmin", format!("{:.6e}", vmin));
    r.val("Vss", format!("{:.6}", h0[0][0]));
    r.val("Vpp", format!("{:.6}", h0[1][1]));
    r.val("Vpp_origin", format!("{:.6}", h_origin[1][1]));
    r.val("cond_pi", format!("{:.6e}", -m0 / (2.0 * gp)));
    // B04
    let mexp = 0.02;
    let (sg4, pi4) = newton(0.0, m0, mexp, gs, gp);
    let h4 = hess(sg4, pi4, mexp, gs, gp);
    let det4 = h4[0][0] * h4[1][1] - h4[0][1] * h4[1][0];
    let (g4a, g4b) = grad(sg4, pi4, mexp, gs, gp);
    let ok4b = pi4.abs() > 1e-3 && det4 > 0.0 && h4[0][0] > 0.0 && g4a.abs() + g4b.abs() < 1e-12;
    r.check("B04", "m = 0.02: Newton minimum keeps pi0 != 0 and is a minimum", ok4b,
        format!("sigma0 = {:.10}, pi0 = {:.10}, M = {:.10}, V = {:.6e}", sg4, pi4, ((mexp + sg4).powi(2) + pi4 * pi4).sqrt(), vpot(sg4, pi4, mexp, gs, gp)));
    r.val("sigma0_m", format!("{:.10}", sg4));
    r.val("pi0_m", format!("{:.10}", pi4));
    r.val("m_c", format!("{:.10}", m0 * (1.0 - gs / gp)));
    r.val("m_exp", format!("{:.2}", mexp));
    // B05
    let m5 = gap_root(gp).unwrap();
    let v_sigma = vpot(m5, 0.0, 0.0, gp, gs); // sigma axis with G_S <-> G_P exchanged
    let v_pi = vpot(0.0, gap_root(gs).unwrap_or(0.0), 0.0, gp, gs);
    let hs = hess(m5, 0.0, 0.0, gp, gs);
    let ok5 = v_sigma < v_pi && hs[1][1] > 0.0 && hs[0][0] > 0.0;
    r.check("B05", "with G_S > G_P the minimum is on the sigma axis (stage I needs G_P > G_S)", ok5,
        format!("V(sigma axis) = {:.6e} < V(pi axis) = {:.6e}", v_sigma, v_pi));

    // B06 the SU(2,2)-invariant Hermitian form on the six pair channels. A pair matrix M goes to X^T M + M X under the
    // generator X; in the basis b = (C, C g5, C g^0 g5, C g^1 g5, C g^2 g5, C g^3 g5), which is orthogonal for
    // tr(A^dagger B) with norm 4, its matrix is rho(X)_{jk} = tr(b_j^dagger (X^T b_k + b_k X))/4. The form
    // H = diag(-1, 1, 1, -1, -1, -1) is invariant: rho(X)^dagger H + H rho(X) = 0 for all 15 generators of su(2,2).
    {
        let id4 = vec![vec![o, z, z, z], vec![z, o, z, z], vec![z, z, o, z], vec![z, z, z, o]];
        let half = C(Q(1, 2), Q(0, 1));
        let sub = |a: &M, b: &M| -> M { a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.add(q.mul(C::r(-1)))).collect()).collect() };
        let addm = |a: &M, b: &M| -> M { a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.add(*q)).collect()).collect() };
        let tr = |a: &M| -> M { (0..a.len()).map(|i| (0..a.len()).map(|j| a[j][i]).collect()).collect() };
        let trace = |a: &M| -> C { (0..a.len()).fold(C::r(0), |s, k| s.add(a[k][k])) };
        let pmin = scal(&sub(&id4, &g5), half);
        let pplus = scal(&addm(&id4, &g5), half);
        let gl = [g0.clone(), g1.clone(), g2.clone(), g3.clone()];
        let mut gens: Vec<M> = vec![];
        for a in 0..4 {
            for b in (a + 1)..4 {
                gens.push(scal(&sub(&mm(&gl[a], &gl[b]), &mm(&gl[b], &gl[a])), C(Q(1, 4), Q(0, 1))));
            }
        }
        for a in 0..4 {
            gens.push(scal(&mm(&gl[a], &pmin), C::i(1)));
            gens.push(scal(&mm(&gl[a], &pplus), C::i(1)));
        }
        gens.push(scal(&g5, half));
        let mut basis = vec![cc.clone(), mm(&cc, &g5)];
        for a in 0..4 {
            basis.push(mm(&mm(&cc, &gl[a]), &g5));
        }
        let hdiag = [-1i128, 1, 1, -1, -1, -1];
        let mut inv = true;
        for x in &gens {
            let rho: Vec<Vec<C>> = (0..6)
                .map(|j| (0..6).map(|k| trace(&mm(&dag(&basis[j]), &addm(&mm(&tr(x), &basis[k]), &mm(&basis[k], x)))).mul(C(Q(1, 4), Q(0, 1)))).collect())
                .collect();
            for j in 0..6 {
                for k in 0..6 {
                    // (rho^dagger H)_{jk} + (H rho)_{jk} = conj(rho_{kj}) h_k + h_j rho_{jk}
                    let v = rho[k][j].conj().mul(C::r(hdiag[k])).add(C::r(hdiag[j]).mul(rho[j][k]));
                    inv &= v.z();
                }
            }
        }
        r.check("B06", "the Hermitian form diag(-1,1,1,-1,-1,-1) on the pairs (C, C g5, C g^mu g5) is invariant under su(2,2)", inv,
            "C and C g5 have opposite signs; C + C g5 is null".into());
    }

    // B07 the stage-I vacuum in the variables of ordinary mass: psi = R chi with R = exp(-i pi (g5 x s3)/4)
    // = (1 - i g5 x s3)/sqrt 2 (the u member is rotated one way, the d member the other). With R' = 1 - i g5 x s3
    // (R = R'/sqrt 2; R' is symmetric, R'^T = R'):
    //   R'^dagger (g0 x 1)(i g5 x s3) R' = 2 (g0 x 1)   (psi-bar i g5 tau3 psi = chi-bar chi: an ordinary mass for u and d)
    //   R' (C g5 x i s2 s3) R' = 2 (C g5 x i s2 s3)       (the u-d pair is unchanged: it is the s-wave pair of chi)
    //   R' (C x i s2 s3) R' = 2 (C x i s2 s3)
    {
        let rp: M = {
            let gs = kron(&g5, &s3);
            let i8 = kron(&kron(&id2, &id2), &id2);
            i8.iter().zip(scal(&gs, C::i(-1)).iter()).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x.add(*y)).collect()).collect()
        };
        let g0x2 = kron(&g0, &id2);
        let lhs1 = mm(&mm(&dag(&rp), &mm(&g0x2, &ig5)), &rp);
        let mp = kron(&mm(&cc, &g5), &isym);
        let ms = kron(&cc, &isym);
        let ok7 = lhs1 == scal(&g0x2, C::r(2)) && mm(&mm(&rp, &mp), &rp) == scal(&mp, C::r(2)) && mm(&mm(&rp, &ms), &rp) == scal(&ms, C::r(2));
        r.check("B07", "stage-I vacuum: psi = exp(-i pi g5 tau3/4) chi turns psi-bar i g5 tau3 psi into chi-bar chi and leaves the u-d pairs unchanged", ok7,
            "exact, with R' = 1 - i g5 x tau3".into());
    }

    // B08 the gauge bosons in the stage-I vacuum: with psi = R chi, R' = 1 - i g5 x s3 (R = R'/sqrt 2), the isospin
    // currents become  psi-bar g^mu tau1 psi = -chi-bar g^mu g5 tau2 chi,  psi-bar g^mu tau2 psi = +chi-bar g^mu g5 tau1 chi,
    // psi-bar g^mu tau3 psi = chi-bar g^mu tau3 chi: W1 and W2 couple to AXIAL currents of the massive chi (broken by the
    // mass: W1, W2 acquire a mass), the zeugon W3 to a VECTOR current (conserved: the zeugon stays massless).
    {
        let rp: M = {
            let gs = kron(&g5, &s3);
            id8.iter().zip(scal(&gs, C::i(-1)).iter()).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x.add(*y)).collect()).collect()
        };
        let g0x2 = kron(&g0, &id2);
        let gam = [&g0, &g1, &g2, &g3];
        let mut ok8 = true;
        for gm in gam.iter() {
            let t = |tau: &M| mm(&mm(&dag(&rp), &mm(&g0x2, &kron(gm, tau))), &rp);
            let g5m = mm(gm, &g5);
            ok8 &= t(&s1) == scal(&mm(&g0x2, &kron(&g5m, &s2)), C::r(-2));
            ok8 &= t(&s2) == scal(&mm(&g0x2, &kron(&g5m, &s1)), C::r(2));
            ok8 &= t(&s3) == scal(&mm(&g0x2, &kron(gm, &s3)), C::r(2));
        }
        r.check("B08", "stage-I vacuum: W1, W2 couple to the axial currents chi-bar g^mu g5 tau2,1 chi, the zeugon W3 to the vector current chi-bar g^mu tau3 chi", ok8,
            "exact, four values of mu".into());
    }
    // B09 the mass of W1 and W2 at the first breaking (first Higgs mechanism). A constant gauge potential A_z of W1
    // with coupling g_I couples as -(g_I A_z/2) chi-bar g^3 g5 tau2 chi; in the Hamiltonian this is q Sigma_z tau2 with
    // q = g_I A_z/2. For each eigenvalue t = +-1 of tau2 and each momentum, the Dirac Hamiltonian alpha.p + beta M + t q
    // Sigma_z has the positive eigenvalues E = sqrt(p_perp^2 + (sqrt(M^2 + p_z^2) +- q)^2). The vacuum energy density is
    // Omega(q) = -sum_{t, +-} int_{|p|<1} d^3p/(2 pi)^3 E. The same with a VECTOR potential (q alpha_z tau2; E =
    // sqrt(p_perp^2 + (p_z +- q)^2 + M^2)) must give no mass; with a sharp cutoff it does not vanish, and its value is the
    // cutoff artifact, subtracted. Then F = d^2[Omega_A - Omega_V]/dq^2 at q = 0, the energy is (1/2) F q^2 = (1/2)(F/4)
    // g_I^2 A^2, so m_W^2 = g_I^2 f_W^2 with f_W^2 = F/4, and it must equal the closed form
    // f_W^2 = M^2/(2 pi^2) int_0^1 k^2/E_k^3 dk = M^2/(2 pi^2) [asinh(1/M) - 1/sqrt(1 + M^2)].
    {
        let mq = m0;
        let n = 400usize;
        let omega = |q: f64, axial: bool| -> f64 {
            let (hp, hc) = (1.0 / n as f64, 2.0 / n as f64);
            let wgt = |i: usize| if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
            let mut tot = 0.0;
            for i in 0..=n {
                let p = i as f64 * hp;
                let mut row = 0.0;
                for j in 0..=n {
                    let c = -1.0 + j as f64 * hc;
                    let pz = p * c;
                    let pp2 = p * p - pz * pz;
                    let mut e = 0.0;
                    for sg in [1.0, -1.0] {
                        if axial {
                            let a = (mq * mq + pz * pz).sqrt();
                            e += 2.0 * (pp2 + (a + sg * q).powi(2)).sqrt();
                        } else {
                            e += 2.0 * (pp2 + (pz + sg * q).powi(2) + mq * mq).sqrt();
                        }
                    }
                    row += wgt(j) * e;
                }
                tot += wgt(i) * p * p * row * hc / 3.0;
            }
            -tot * hp / 3.0 * 2.0 * PI / (8.0 * PI * PI * PI)
        };
        let fq = |q: f64| 2.0 * ((omega(q, true) - omega(0.0, true)) - (omega(q, false) - omega(0.0, false))) / (q * q);
        let (q1, q2) = (0.02, 0.01);
        let f_big = (4.0 * fq(q2) - fq(q1)) / 3.0; // Richardson: removes the q^2 term
        let f2_twist = f_big / 4.0;
        let f2_closed = mq * mq / (2.0 * PI * PI) * ((1.0 / mq).asinh() - 1.0 / (1.0 + mq * mq).sqrt());
        let g_i = 1.0;
        r.check("B09", "mass of W1, W2 at the first breaking: twist energy (axial minus vector) = closed form f_W^2 = M^2/(2 pi^2) int k^2/E^3", (f2_twist / f2_closed - 1.0).abs() < 1e-5,
            format!("f_W^2 twist = {:.8e}, closed form = {:.8e}; f_W = {:.6}; m_W1 = m_W2 = g_I f_W = {:.6} (g_I = 1)", f2_twist, f2_closed, f2_closed.sqrt(), g_i * f2_closed.sqrt()));
        r.val("f2_W", format!("{:.6e}", f2_closed));
        r.val("f_W", format!("{:.6}", f2_closed.sqrt()));
        r.val("m_W_stage1", format!("{:.6}", g_i * f2_closed.sqrt()));
    }

    // the curves for the figures: V(0, pi) and V(sigma, 0) on [-0.8, 0.8]
    let mut curve = String::from("x\tV_pi_axis\tV_sigma_axis\n");
    for k in 0..=160 {
        let x = -0.8 + 0.01 * k as f64;
        curve.push_str(&format!("{:.4}\t{:.10e}\t{:.10e}\n", x, vpot(0.0, x, 0.0, gs, gp), vpot(x, 0.0, 0.0, gs, gp)));
    }
    let cpath = std::path::Path::new(&vpath).with_file_name("vds_curves.tsv");
    fs::write(&cpath, curve).expect("write curves");

    let verdict = if r.fail == 0 { "ALL PASS".to_string() } else { format!("{} FAILED", r.fail) };
    r.lines.push(format!("verdict: {} of {} checks pass: {}", r.tot - r.fail, r.tot, verdict));
    let txt = r.lines.join("\n") + "\n";
    print!("{}", txt);
    fs::write(&rpath, &txt).expect("report");
    fs::write(&vpath, r.vals.iter().map(|(k, v)| format!("{}\t{}\n", k, v)).collect::<String>()).expect("values");
    if r.fail > 0 {
        std::process::exit(1);
    }
}
