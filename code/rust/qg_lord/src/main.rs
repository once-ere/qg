//! qg_lord: exact checks of Section 4 of E. A. Lord, "General relativity from gauge invariance",
//! Proc. Camb. Phil. Soc. 69, 423 (1971), against Lord's own definitions.
//!
//! METHOD. A field on space-time is represented by its 2-jet at one rational point x*: its value, its four first
//! partial derivatives and its sixteen second partial derivatives, all exact complex rational numbers. Sums and
//! products of jets obey the Leibniz rule exactly; the inverse of a matrix-valued jet is computed exactly from
//! the inverse of its value. Every field used is a polynomial in the coordinates with rational coefficients, so the
//! jets are exact. A derivative of a jet loses its second derivatives (they would need third derivatives), and the
//! program only uses such a derivative where its value and first derivatives suffice.
//!
//! Lord's conventions are used (not the project's): eta = diag(1,-1,-1,-1), sigma^mu = (1, sigma),
//! sigma-bar^mu = (1, -sigma), epsilon = [[0,1],[-1,0]], gamma^mu = [[0, sigma^mu], [sigma-bar^mu, 0]],
//! gamma_{ab} = (gamma_a gamma_b - gamma_b gamma_a)/2, D_a psi = d_a psi - Gamma_a psi, Gamma_a = (g/2) a_{abc} gamma^{bc},
//! D_nu v_rho = d_nu v_rho - Gamma_{rho nu}^sigma v_sigma (first index of Gamma: slot; second: direction).
//!
//! CHECKS (each states a fact; PASS means the fact was verified):
//!   R01 (4.3) gives sigma-bar = (1, -sigma);
//!   R02 (4.4), (4.5) hold, as jets, for a polynomial unimodular S(x);
//!   R03 arbitrary Hermitian sigma^a obey the Clifford relation with a metric G that is not eta;
//!   R04 (1.13) Lord's gamma5 = diag(1,1,-1,-1);
//!   R05 (4.31) as printed does not make D_a psi covariant; + (d_a S) S^-1 does;
//!   R06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc;
//!   R07 (4.32) as printed is wrong; a -> a - (1/(4g)) tr[gamma'_bc (d_a S) S^-1] (transformed gammas) is right;
//!   R08 (4.19)-(4.20): C_ba^e = 2 g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e]; the printed (4.20) differs;
//!   R09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0;
//!   R10 (4.43) the symmetric part of a metric connection with torsion is as printed;
//!   R11 (4.45)-(4.46) hold as printed (for a polynomial connection and covector);
//!   R12 (4.47)-(4.48): D gamma = 0 needs Gamma_mu = -(1/4) omega_{mu ab} gamma^{ab}; the curvature of Gamma_mu equals
//!       (1/4) R_{mu nu rho sigma} gamma^{rho sigma} summed over all rho, sigma (Lord's 1/2 needs rho < sigma).
//!
//! HOW TO RUN (from the folder code/rust):  cargo run --release -p qg_lord -- ../../reports/lord_rust.txt
#![allow(non_snake_case)]

use std::fmt;
use std::fs;

// ----------------------------------------------------------------------------------------------- rationals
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
struct Q {
    n: i128,
    d: i128,
}
fn mul_ck(a: i128, b: i128) -> i128 {
    a.checked_mul(b).expect("integer overflow in exact arithmetic")
}
impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0);
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * n / g, d: s * d / g }
    }
    fn i(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn z(&self) -> bool {
        self.n == 0
    }
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d).max(1);
        Q::new(mul_ck(self.n, o.d / g) + mul_ck(o.n, self.d / g), mul_ck(self.d, o.d / g))
    }
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
    fn sub(self, o: Q) -> Q {
        self.add(o.neg())
    }
    fn mul(self, o: Q) -> Q {
        let g1 = gcd(self.n, o.d).max(1);
        let g2 = gcd(o.n, self.d).max(1);
        Q::new(mul_ck(self.n / g1, o.n / g2), mul_ck(self.d / g2, o.d / g1))
    }
    fn div(self, o: Q) -> Q {
        self.mul(Q::new(o.d, o.n))
    }
}
impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.d == 1 { write!(f, "{}", self.n) } else { write!(f, "{}/{}", self.n, self.d) }
    }
}

// ----------------------------------------------------------------------------------------------- complex
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct C {
    re: Q,
    im: Q,
}
impl C {
    fn q(re: Q, im: Q) -> C {
        C { re, im }
    }
    fn r(n: i128) -> C {
        C::q(Q::i(n), Q::i(0))
    }
    fn rq(n: i128, d: i128) -> C {
        C::q(Q::new(n, d), Q::i(0))
    }
    fn im(n: i128) -> C {
        C::q(Q::i(0), Q::i(n))
    }
    fn zero() -> C {
        C::r(0)
    }
    fn z(&self) -> bool {
        self.re.z() && self.im.z()
    }
    fn add(self, o: C) -> C {
        C::q(self.re.add(o.re), self.im.add(o.im))
    }
    fn sub(self, o: C) -> C {
        C::q(self.re.sub(o.re), self.im.sub(o.im))
    }
    fn mul(self, o: C) -> C {
        C::q(self.re.mul(o.re).sub(self.im.mul(o.im)), self.re.mul(o.im).add(self.im.mul(o.re)))
    }
    fn conj(self) -> C {
        C::q(self.re, self.im.neg())
    }
    fn inv(self) -> C {
        let n = self.re.mul(self.re).add(self.im.mul(self.im));
        C::q(self.re.div(n), self.im.neg().div(n))
    }
}

// ----------------------------------------------------------------------------------------------- matrices
type M = Vec<Vec<C>>;
fn zm(r: usize, c: usize) -> M {
    vec![vec![C::zero(); c]; r]
}
fn idm(n: usize) -> M {
    let mut m = zm(n, n);
    for k in 0..n {
        m[k][k] = C::r(1);
    }
    m
}
fn mmul(a: &M, b: &M) -> M {
    let (r, k, c) = (a.len(), b.len(), b[0].len());
    let mut o = zm(r, c);
    for i in 0..r {
        for j in 0..c {
            let mut s = C::zero();
            for t in 0..k {
                if !a[i][t].z() && !b[t][j].z() {
                    s = s.add(a[i][t].mul(b[t][j]));
                }
            }
            o[i][j] = s;
        }
    }
    o
}
fn madd(a: &M, b: &M) -> M {
    a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.add(*q)).collect()).collect()
}
fn msub(a: &M, b: &M) -> M {
    a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.sub(*q)).collect()).collect()
}
fn msc(a: &M, s: C) -> M {
    a.iter().map(|x| x.iter().map(|p| p.mul(s)).collect()).collect()
}
fn mtr(a: &M) -> M {
    (0..a[0].len()).map(|j| (0..a.len()).map(|i| a[i][j]).collect()).collect()
}
fn mconj(a: &M) -> M {
    a.iter().map(|x| x.iter().map(|p| p.conj()).collect()).collect()
}
fn trace(a: &M) -> C {
    (0..a.len()).fold(C::zero(), |s, k| s.add(a[k][k]))
}
fn mzero(a: &M) -> bool {
    a.iter().all(|r| r.iter().all(|x| x.z()))
}
fn minv(a: &M) -> M {
    let n = a.len();
    let mut w: Vec<Vec<C>> = a.iter().map(|r| r.clone()).collect();
    let mut inv = idm(n);
    for c in 0..n {
        let p = (c..n).find(|&i| !w[i][c].z()).expect("singular matrix");
        w.swap(c, p);
        inv.swap(c, p);
        let f = w[c][c].inv();
        for k in 0..n {
            w[c][k] = w[c][k].mul(f);
            inv[c][k] = inv[c][k].mul(f);
        }
        for i in 0..n {
            if i != c && !w[i][c].z() {
                let g = w[i][c];
                for k in 0..n {
                    w[i][k] = w[i][k].sub(g.mul(w[c][k]));
                    inv[i][k] = inv[i][k].sub(g.mul(inv[c][k]));
                }
            }
        }
    }
    inv
}
fn block(a: &M, b: &M, c: &M, d: &M) -> M {
    let n = a.len();
    let mut o = zm(2 * n, 2 * n);
    for i in 0..n {
        for j in 0..n {
            o[i][j] = a[i][j];
            o[i][j + n] = b[i][j];
            o[i + n][j] = c[i][j];
            o[i + n][j + n] = d[i][j];
        }
    }
    o
}

// ----------------------------------------------------------------------------------------------- jets
/// The 2-jet of a matrix-valued field at the point: value v, first derivatives d[k], second derivatives dd[k][l].
#[derive(Clone)]
struct J {
    v: M,
    d: Vec<M>,
    dd: Vec<Vec<M>>,
}
impl J {
    fn cst(m: &M) -> J {
        let z = zm(m.len(), m[0].len());
        J { v: m.clone(), d: vec![z.clone(); 4], dd: vec![vec![z; 4]; 4] }
    }
    /// The coordinate x^k as a 1 x 1 jet at the point p.
    fn coord(k: usize, p: &[C; 4]) -> J {
        let mut j = J::cst(&vec![vec![p[k]]]);
        j.d[k] = vec![vec![C::r(1)]];
        j
    }
    fn add(&self, o: &J) -> J {
        J {
            v: madd(&self.v, &o.v),
            d: (0..4).map(|k| madd(&self.d[k], &o.d[k])).collect(),
            dd: (0..4).map(|k| (0..4).map(|l| madd(&self.dd[k][l], &o.dd[k][l])).collect()).collect(),
        }
    }
    fn sub(&self, o: &J) -> J {
        self.add(&o.sc(C::r(-1)))
    }
    fn sc(&self, s: C) -> J {
        J {
            v: msc(&self.v, s),
            d: self.d.iter().map(|m| msc(m, s)).collect(),
            dd: self.dd.iter().map(|r| r.iter().map(|m| msc(m, s)).collect()).collect(),
        }
    }
    /// Matrix product with the Leibniz rule.
    fn mul(&self, o: &J) -> J {
        let v = mmul(&self.v, &o.v);
        let d = (0..4).map(|k| madd(&mmul(&self.d[k], &o.v), &mmul(&self.v, &o.d[k]))).collect();
        let dd = (0..4)
            .map(|k| {
                (0..4)
                    .map(|l| {
                        let a = madd(&mmul(&self.dd[k][l], &o.v), &mmul(&self.v, &o.dd[k][l]));
                        let b = madd(&mmul(&self.d[k], &o.d[l]), &mmul(&self.d[l], &o.d[k]));
                        madd(&a, &b)
                    })
                    .collect()
            })
            .collect();
        J { v, d, dd }
    }
    /// A 1 x 1 jet (a scalar field) times a matrix jet.
    fn smul(&self, o: &J) -> J {
        let n = o.v.len();
        let m = o.v[0].len();
        let s = |x: &M| -> M { let mut r = zm(n, m); for i in 0..n { for j in 0..m { r[i][j] = x[0][0]; } } r };
        let had = |a: &M, b: &M| -> M { a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.mul(*q)).collect()).collect() };
        let sv = s(&self.v);
        let sd: Vec<M> = self.d.iter().map(|x| s(x)).collect();
        let v = had(&sv, &o.v);
        let d = (0..4).map(|k| madd(&had(&sd[k], &o.v), &had(&sv, &o.d[k]))).collect();
        let dd = (0..4)
            .map(|k| {
                (0..4)
                    .map(|l| {
                        let a = madd(&had(&s(&self.dd[k][l]), &o.v), &had(&sv, &o.dd[k][l]));
                        let b = madd(&had(&sd[k], &o.d[l]), &had(&sd[l], &o.d[k]));
                        madd(&a, &b)
                    })
                    .collect()
            })
            .collect();
        J { v, d, dd }
    }
    /// The partial derivative d/dx^k; its second derivatives are unknown and are set to zero (see the header).
    fn der(&self, k: usize) -> J {
        let z = zm(self.v.len(), self.v[0].len());
        J { v: self.d[k].clone(), d: (0..4).map(|l| self.dd[k][l].clone()).collect(), dd: vec![vec![z; 4]; 4] }
    }
    fn inv(&self) -> J {
        let ai = minv(&self.v);
        let d: Vec<M> = (0..4).map(|k| msc(&mmul(&mmul(&ai, &self.d[k]), &ai), C::r(-1))).collect();
        let dd = (0..4)
            .map(|k| {
                (0..4)
                    .map(|l| {
                        let t1 = mmul(&mmul(&self.d[k], &ai), &self.d[l]);
                        let t2 = mmul(&mmul(&self.d[l], &ai), &self.d[k]);
                        mmul(&mmul(&ai, &msub(&madd(&t1, &t2), &self.dd[k][l])), &ai)
                    })
                    .collect()
            })
            .collect();
        J { v: ai, d, dd }
    }
    fn dag(&self) -> J {
        J {
            v: mtr(&mconj(&self.v)),
            d: self.d.iter().map(|m| mtr(&mconj(m))).collect(),
            dd: self.dd.iter().map(|r| r.iter().map(|m| mtr(&mconj(m))).collect()).collect(),
        }
    }
    fn tr(&self) -> J {
        J {
            v: mtr(&self.v),
            d: self.d.iter().map(mtr).collect(),
            dd: self.dd.iter().map(|r| r.iter().map(mtr).collect()).collect(),
        }
    }
    /// True when the value and the first and second derivatives vanish.
    fn zero2(&self) -> bool {
        mzero(&self.v) && self.d.iter().all(mzero) && self.dd.iter().all(|r| r.iter().all(mzero))
    }
}
/// Build the 2 x 2 block jet [[a, b], [c, d]] from four jets of equal size.
fn jblock(a: &J, b: &J, c: &J, d: &J) -> J {
    J {
        v: block(&a.v, &b.v, &c.v, &d.v),
        d: (0..4).map(|k| block(&a.d[k], &b.d[k], &c.d[k], &d.d[k])).collect(),
        dd: (0..4).map(|k| (0..4).map(|l| block(&a.dd[k][l], &b.dd[k][l], &c.dd[k][l], &d.dd[k][l])).collect()).collect(),
    }
}
/// A scalar polynomial: sum of coefficients times monomials x^e (exponents e[0..4]) as a 1 x 1 jet.
fn poly(terms: &[(C, [u32; 4])], p: &[C; 4]) -> J {
    let mut s = J::cst(&vec![vec![C::zero()]]);
    for (c, e) in terms {
        let mut t = J::cst(&vec![vec![*c]]);
        for k in 0..4 {
            for _ in 0..e[k] {
                t = t.mul(&J::coord(k, p));
            }
        }
        s = s.add(&t);
    }
    s
}

// ----------------------------------------------------------------------------------------------- Lord's objects
fn pauli() -> Vec<M> {
    let c = |re: [[i128; 2]; 2], im: [[i128; 2]; 2]| -> M {
        (0..2).map(|a| (0..2).map(|b| C::q(Q::i(re[a][b]), Q::i(im[a][b]))).collect()).collect()
    };
    vec![
        idm(2),
        c([[0, 1], [1, 0]], [[0, 0], [0, 0]]),
        c([[0, 0], [0, 0]], [[0, -1], [1, 0]]),
        c([[1, 0], [0, -1]], [[0, 0], [0, 0]]),
    ]
}
fn eps2() -> M {
    vec![vec![C::r(0), C::r(1)], vec![C::r(-1), C::r(0)]]
}
fn bar(s: &M) -> M {
    msc(&mmul(&mmul(&eps2(), &mtr(s)), &eps2()), C::r(-1))
}
fn barj(s: &J) -> J {
    let e = J::cst(&eps2());
    e.mul(&s.tr()).mul(&e).sc(C::r(-1))
}
fn gam_of(s: &J) -> J {
    let z = J::cst(&zm(2, 2));
    jblock(&z, s, &barj(s), &z)
}
const ETA: [i128; 4] = [1, -1, -1, -1];

struct Report {
    lines: Vec<String>,
    failed: usize,
    total: usize,
}
impl Report {
    fn check(&mut self, id: &str, what: &str, ok: bool, detail: String) {
        self.total += 1;
        if !ok {
            self.failed += 1;
        }
        self.lines.push(format!("{} {}: {} ({})", id, what, if ok { "PASS" } else { "FAIL" }, detail));
        eprintln!("{}", self.lines.last().unwrap());
    }
}

fn main() {
    let out = std::env::args().nth(1).unwrap_or_else(|| "lord_rust.txt".to_string());
    let mut r = Report { lines: vec!["qg_lord: Lord's Section 4 against Lord's definitions (exact 2-jets)".into()], failed: 0, total: 0 };
    let p: [C; 4] = [C::r(1), C::r(-1), C::r(2), C::r(1)];
    let sig = pauli();
    let id2 = idm(2);
    let gconst = C::rq(3, 2); // the coupling g of (4.15), a fixed rational number

    // R01
    let ok1 = bar(&sig[0]) == id2 && (1..4).all(|k| bar(&sig[k]) == msc(&sig[k], C::r(-1)));
    r.check("R01", "(4.3) gives sigma-bar = (1, -sigma)", ok1, "Lord's sigma^a".into());

    // S(x) = [[1, f],[0,1]] [[1,0],[h,1]] [[1,k],[0,1]] with polynomial f, h, k: unimodular exactly
    let one = J::cst(&vec![vec![C::r(1)]]);
    let zer = J::cst(&vec![vec![C::r(0)]]);
    let f = poly(&[(C::r(1), [1, 0, 0, 0]), (C::r(2), [0, 2, 0, 0]), (C::im(1), [0, 0, 1, 0])], &p);
    let h = poly(&[(C::r(3), [0, 0, 0, 1]), (C::im(-1), [1, 1, 0, 0])], &p);
    let k = poly(&[(C::r(1), [0, 0, 1, 1]), (C::q(Q::i(0), Q::new(1, 2)), [0, 0, 0, 0])], &p);
    let e1 = jblock(&one, &f, &zer, &one);
    let e2 = jblock(&one, &zer, &h, &one);
    let e3 = jblock(&one, &k, &zer, &one);
    let S = e1.mul(&e2).mul(&e3);
    let Sd = S.dag();
    let Si = S.inv();
    let Sdi = Sd.inv();
    let z2 = J::cst(&zm(2, 2));
    let S4 = jblock(&S, &z2, &z2, &Sdi);
    let S4i = S4.inv();
    let sigj: Vec<J> = sig.iter().map(J::cst).collect();
    let sigx: Vec<J> = sigj.iter().map(|s| S.mul(s).mul(&Sd)).collect();
    let ok2a = (0..4).all(|a| barj(&sigx[a]).sub(&Sdi.mul(&barj(&sigj[a])).mul(&Si)).zero2());
    let g0: Vec<J> = sigj.iter().map(gam_of).collect();
    let gx: Vec<J> = sigx.iter().map(gam_of).collect();
    let ok2b = (0..4).all(|a| gx[a].sub(&S4.mul(&g0[a]).mul(&S4i)).zero2());
    let det = S.v[0][0].mul(S.v[1][1]).sub(S.v[0][1].mul(S.v[1][0]));
    r.check("R02", "(4.4)-(4.5) transformation laws, as jets", ok2a && ok2b && det == C::r(1), "value, first and second derivatives".into());

    // R03 arbitrary Hermitian sigma
    let hm = |a: [[i128; 2]; 2], b: [[i128; 2]; 2]| -> M { (0..2).map(|i| (0..2).map(|j| C::q(Q::i(a[i][j]), Q::i(b[i][j]))).collect()).collect() };
    let sg = vec![hm([[2, 1], [1, 1]], [[0, 0], [0, 0]]), hm([[0, 0], [0, 1]], [[0, 1], [-1, 0]]), hm([[1, 0], [0, 3]], [[0, 0], [0, 0]]), hm([[1, 2], [2, 0]], [[0, 0], [0, 0]])];
    let mut prop = true;
    let mut gm = vec![vec![Q::i(0); 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            let m = madd(&mmul(&sg[a], &bar(&sg[b])), &mmul(&sg[b], &bar(&sg[a])));
            prop &= m[0][1].z() && m[1][0].z() && m[0][0] == m[1][1];
            gm[a][b] = m[0][0].re.div(Q::i(2));
        }
    }
    let not_eta = (0..4).any(|a| (0..4).any(|b| gm[a][b] != Q::i(if a == b { ETA[a] } else { 0 })));
    r.check("R03", "arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta", prop && not_eta,
        format!("G row 1 = ({}, {}, {}, {})", gm[0][0], gm[0][1], gm[0][2], gm[0][3]));

    // R04 Lord's gamma5
    let g0v: Vec<M> = g0.iter().map(|j| j.v.clone()).collect();
    let g5 = msc(&mmul(&mmul(&g0v[0], &g0v[1]), &mmul(&g0v[2], &g0v[3])), C::im(-1));
    let mut want = zm(4, 4);
    for (i, s) in [1, 1, -1, -1].iter().enumerate() {
        want[i][i] = C::r(*s);
    }
    r.check("R04", "(1.13) Lord's gamma5 = diag(1,1,-1,-1)", g5 == want, "opposite sign to the project's gamma5".into());

    // R05 covariance of D psi = d psi - Gamma psi under psi -> S psi (S = S4)
    let col = |c: [C; 4]| -> M { c.iter().map(|x| vec![*x]).collect() };
    let psi = {
        let a = poly(&[(C::r(1), [0, 0, 0, 0]), (C::r(2), [1, 0, 0, 0]), (C::im(1), [0, 1, 1, 0])], &p);
        let b = poly(&[(C::rq(1, 3), [0, 0, 1, 0]), (C::r(-1), [0, 0, 0, 2])], &p);
        let c = poly(&[(C::im(2), [1, 0, 0, 1]), (C::r(1), [0, 0, 0, 0])], &p);
        let d = poly(&[(C::r(5), [0, 1, 0, 0]), (C::rq(-2, 3), [1, 1, 0, 0])], &p);
        let e = |i: usize| -> J { let mut m = col([C::zero(); 4]); m[i][0] = C::r(1); J::cst(&m) };
        a.smul(&e(0)).add(&b.smul(&e(1))).add(&c.smul(&e(2))).add(&d.smul(&e(3)))
    };
    // Gamma_a: arbitrary constant 4x4 matrices with small integer entries
    let gam_a: Vec<J> = (0..4)
        .map(|a| {
            let m: M = (0..4).map(|i| (0..4).map(|j| C::q(Q::i(((3 * a + 5 * i + 7 * j) % 5) as i128 - 2), Q::i(((a + i * j) % 3) as i128 - 1))).collect()).collect();
            J::cst(&m)
        })
        .collect();
    let cov = |newg: &Vec<J>| -> bool {
        (0..4).all(|a| {
            let sp = S4.mul(&psi);
            let lhs = sp.der(a).sub(&newg[a].mul(&sp));
            let rhs = S4.mul(&psi.der(a).sub(&gam_a[a].mul(&psi)));
            mzero(&msub(&lhs.v, &rhs.v))
        })
    };
    let printed: Vec<J> = (0..4).map(|a| S4.mul(&gam_a[a]).mul(&S4i).add(&S4.mul(&S4i.der(a)))).collect();
    let corrected: Vec<J> = (0..4).map(|a| S4.mul(&gam_a[a]).mul(&S4i).add(&S4.der(a).mul(&S4i))).collect();
    let (cp, cc) = (cov(&printed), cov(&corrected));
    r.check("R05", "(4.31) as printed not covariant; + (d S) S^-1 covariant", !cp && cc, format!("printed {}, corrected {}", cp, cc));

    // R06-R09 with x-dependent gammas gamma^a(x) = S4 gamma^a S4^-1 (values and first derivatives are needed)
    let gU: Vec<J> = gx.clone();
    let gL: Vec<J> = (0..4).map(|a| gU[a].sc(C::r(ETA[a]))).collect();
    let gUU = |b: usize, c: usize| -> J { gU[b].mul(&gU[c]).sub(&gU[c].mul(&gU[b])).sc(C::rq(1, 2)) };
    let gLL = |b: usize, c: usize| -> J { gL[b].mul(&gL[c]).sub(&gL[c].mul(&gL[b])).sc(C::rq(1, 2)) };
    let mut aa = vec![vec![vec![0i128; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in (b + 1)..4 {
                let v = ((7 * a + 3 * b + 5 * c) % 7) as i128 - 3;
                aa[a][b][c] = v;
                aa[a][c][b] = -v;
            }
        }
    }
    let gamma_of = |a3: &Vec<Vec<Vec<Q>>>, gl: &dyn Fn(usize, usize) -> M| -> Vec<M> {
        (0..4)
            .map(|a| {
                let mut s = zm(4, 4);
                for b in 0..4 {
                    for c in 0..4 {
                        if !a3[a][b][c].z() {
                            s = madd(&s, &msc(&gl(b, c), C::q(a3[a][b][c], Q::i(0)).mul(gconst).mul(C::rq(1, 2))));
                        }
                    }
                }
                s
            })
            .collect()
    };
    let gamJ: Vec<J> = (0..4)
        .map(|a| {
            let mut s = J::cst(&zm(4, 4));
            for b in 0..4 {
                for c in 0..4 {
                    if aa[a][b][c] != 0 {
                        s = s.add(&gUU(b, c).sc(C::r(aa[a][b][c]).mul(gconst).mul(C::rq(1, 2))));
                    }
                }
            }
            s
        })
        .collect();
    let mut ok6 = true;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let t = trace(&mmul(&gLL(b, c).v, &gamJ[a].v));
                ok6 &= t == C::r(-4 * aa[a][b][c]).mul(gconst);
            }
        }
    }
    r.check("R06", "(4.15) tr(gamma_bc Gamma_a) = -4 g a_abc", ok6, "64 components".into());

    // R07: transform Gamma with the correct law, recover a' with the inverse of (4.15) using the transformed
    // gammas, and compare with the two candidate laws
    let gUn: Vec<M> = gU.iter().map(|g| mmul(&mmul(&S4.v, &g.v), &S4i.v)).collect();
    let gLn: Vec<M> = (0..4).map(|a| msc(&gUn[a], C::r(ETA[a]))).collect();
    let gUUn = |b: usize, c: usize| -> M { msc(&msub(&mmul(&gUn[b], &gUn[c]), &mmul(&gUn[c], &gUn[b])), C::rq(1, 2)) };
    let gLLn = |b: usize, c: usize| -> M { msc(&msub(&mmul(&gLn[b], &gLn[c]), &mmul(&gLn[c], &gLn[b])), C::rq(1, 2)) };
    let gam_new: Vec<M> = (0..4).map(|a| madd(&mmul(&mmul(&S4.v, &gamJ[a].v), &S4i.v), &mmul(&S4.d[a], &S4i.v))).collect();
    let m4g = C::rq(-1, 4).mul(gconst.inv());
    let mut a_true = vec![vec![vec![Q::i(0); 4]; 4]; 4];
    let mut ok7c = true;
    let mut ok7p = true;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let t = trace(&mmul(&gLLn(b, c), &gam_new[a])).mul(m4g);
                ok7c &= t.im.z();
                a_true[a][b][c] = t.re;
                let corr = C::r(aa[a][b][c]).add(trace(&mmul(&gLLn(b, c), &mmul(&S4.d[a], &S4i.v))).mul(m4g));
                let prnt = C::r(aa[a][b][c]).sub(trace(&mmul(&gLLn(b, c), &mmul(&S4.v, &S4i.d[a]))).mul(gconst.inv()));
                ok7c &= corr == t;
                ok7p &= prnt == t;
            }
        }
    }
    let rebuilt = gamma_of(&a_true, &|b, c| gUUn(b, c));
    let reprod = (0..4).all(|a| rebuilt[a] == gam_new[a]);
    r.check("R07", "(4.32) as printed wrong; -(1/(4g)) tr[gamma'_bc (d S) S^-1] right", reprod && ok7c && !ok7p,
        format!("a' rebuilds Gamma': {}, corrected law: {}, printed law: {}", reprod, ok7c, ok7p));

    // R08: C_ba^e from (4.19) by projection, compared with the printed (4.20) and the corrected form
    let mut cd = vec![vec![vec![C::zero(); 4]; 4]; 4]; // [b][a][e]
    let mut in_span = true;
    let mut ok_c = true;
    let mut ok_p = true;
    for a in 0..4 {
        for b in 0..4 {
            let lhs = msub(&gL[b].d[a], &msub(&mmul(&gamJ[a].v, &gL[b].v), &mmul(&gL[b].v, &gamJ[a].v)));
            let mut rec = zm(4, 4);
            for e in 0..4 {
                cd[b][a][e] = trace(&mmul(&lhs, &gU[e].v)).mul(C::rq(1, 4));
                rec = madd(&rec, &msc(&gL[e].v, cd[b][a][e]));
                let a_mixed = C::r(aa[a][b][e] * ETA[e]);
                let tr_term = trace(&mmul(&gL[b].d[a], &gU[e].v));
                let corr = C::r(2).mul(gconst).mul(a_mixed).add(tr_term.mul(C::rq(1, 4)));
                let prnt = gconst.mul(a_mixed).add(tr_term.mul(C::rq(1, 2)));
                ok_c &= corr == cd[b][a][e];
                ok_p &= prnt == cd[b][a][e];
            }
            in_span &= rec == lhs;
        }
    }
    r.check("R08", "(4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs", in_span && ok_c && !ok_p,
        format!("projection exact: {}, corrected: {}, printed: {}", in_span, ok_c, ok_p));

    // R09
    let low = |b: usize, a: usize, e: usize| -> C { cd[b][a][e].mul(C::r(ETA[e])) };
    let anti = (0..4).all(|b| (0..4).all(|a| (0..4).all(|e| low(b, a, e).add(low(e, a, b)).z())));
    let trc = (0..4).all(|e| (0..4).fold(C::zero(), |s, f| s.add(cd[f][e][f])).z());
    r.check("R09", "(4.24) C_bae = -C_eab and (4.25) C_fe^f = 0", anti && trc, "for the C of R08".into());

    // R10 (4.43): metric jet g(x), torsion T (lowered last index), solve metricity + torsion for Gamma (lowered last)
    let pq: [C; 4] = [C::r(1), C::r(-1), C::r(0), C::r(2)];
    let met = |i: usize, j: usize| -> J {
        let t: Vec<(C, [u32; 4])> = match (i.min(j), i.max(j)) {
            (0, 0) => vec![(C::r(1), [0, 0, 0, 0]), (C::rq(1, 3), [1, 0, 0, 0]), (C::rq(1, 5), [0, 2, 0, 0])],
            (0, 1) => vec![(C::rq(1, 7), [0, 0, 1, 0])],
            (0, 3) => vec![(C::rq(1, 11), [0, 0, 0, 1])],
            (1, 1) => vec![(C::r(-1), [0, 0, 0, 0]), (C::rq(1, 2), [1, 0, 0, 1])],
            (1, 2) => vec![(C::rq(1, 9), [0, 1, 0, 0])],
            (2, 2) => vec![(C::r(-1), [0, 0, 0, 0]), (C::rq(-1, 4), [0, 0, 1, 0])],
            (2, 3) => vec![(C::rq(1, 13), [1, 0, 0, 0])],
            (3, 3) => vec![(C::r(-1), [0, 0, 0, 0]), (C::rq(1, 3), [0, 1, 1, 0])],
            _ => vec![],
        };
        poly(&t, &pq)
    };
    let gmet: Vec<Vec<J>> = (0..4).map(|i| (0..4).map(|j| met(i, j)).collect()).collect();
    let dg = |n: usize, i: usize, j: usize| -> Q { gmet[i][j].d[n][0][0].re };
    let mut tl = vec![vec![vec![Q::i(0); 4]; 4]; 4];
    for m in 0..4 {
        for n in (m + 1)..4 {
            for s in 0..4 {
                let v = ((5 * m + 3 * n + 7 * s) % 9) as i128 - 4;
                tl[m][n][s] = Q::i(v);
                tl[n][m][s] = Q::i(-v);
            }
        }
    }
    let idx = |m: usize, n: usize, s: usize| m * 16 + n * 4 + s;
    let mut rows: Vec<Vec<Q>> = vec![];
    for n in 0..4 {
        for rr in 0..4 {
            for s in 0..4 {
                let mut row = vec![Q::i(0); 65];
                row[idx(rr, n, s)] = row[idx(rr, n, s)].add(Q::i(1));
                row[idx(s, n, rr)] = row[idx(s, n, rr)].add(Q::i(1));
                row[64] = dg(n, rr, s);
                rows.push(row);
            }
        }
    }
    for m in 0..4 {
        for n in 0..4 {
            for s in 0..4 {
                let mut row = vec![Q::i(0); 65];
                row[idx(m, n, s)] = row[idx(m, n, s)].add(Q::i(1));
                row[idx(n, m, s)] = row[idx(n, m, s)].sub(Q::i(1));
                row[64] = tl[m][n][s];
                rows.push(row);
            }
        }
    }
    let sol = solve(rows, 64);
    let ok10 = match &sol {
        None => false,
        Some(gs) => {
            let mut ok = true;
            for m in 0..4 {
                for n in 0..4 {
                    for s in 0..4 {
                        let sym = gs[idx(m, n, s)].add(gs[idx(n, m, s)]).div(Q::i(2));
                        let pr = dg(n, s, m).add(dg(m, n, s)).sub(dg(s, m, n)).add(tl[n][s][m]).add(tl[m][s][n]).div(Q::i(2));
                        ok &= sym == pr;
                    }
                }
            }
            ok
        }
    };
    r.check("R10", "(4.43) symmetric part of a metric connection with torsion, as printed", ok10, "unique solution; last index lowered".into());

    // R11 (4.45)-(4.46): polynomial connection Gamma_{m n}^r(x) (degree 1) and covector v_r(x) (degree 2)
    let gs: Vec<Vec<Vec<J>>> = (0..4)
        .map(|m| (0..4).map(|n| (0..4).map(|s| {
            let c0 = ((m + 2 * n + 3 * s) % 5) as i128 - 2;
            let c1 = ((3 * m + n + s) % 4) as i128 - 1;
            poly(&[(C::r(c0), [0, 0, 0, 0]), (C::rq(c1, 2), [((m + s) % 2) as u32, ((n + 1) % 2) as u32, 0, (s % 2) as u32])], &pq)
        }).collect()).collect())
        .collect();
    let vv: Vec<J> = (0..4)
        .map(|s| poly(&[(C::r(s as i128 + 1), [0, 0, 0, 0]), (C::rq(1, 2), [1, 0, 1, 0]), (C::r(-(s as i128)), [0, 1, 0, 1]), (C::rq(1, 3), [0, 0, 2, 0])], &pq))
        .collect();
    let w: Vec<Vec<J>> = (0..4).map(|n| (0..4).map(|rr| {
        let mut x = vv[rr].der(n);
        for s in 0..4 {
            x = x.sub(&gs[rr][n][s].mul(&vv[s]));
        }
        x
    }).collect()).collect();
    let dw = |m: usize, n: usize, rr: usize| -> C {
        let mut x = w[n][rr].d[m][0][0];
        for s in 0..4 {
            x = x.sub(gs[n][m][s].v[0][0].mul(w[s][rr].v[0][0]));
            x = x.sub(gs[rr][m][s].v[0][0].mul(w[n][s].v[0][0]));
        }
        x
    };
    let riem = |m: usize, n: usize, rr: usize, s: usize| -> C {
        let mut x = gs[rr][m][s].d[n][0][0].sub(gs[rr][n][s].d[m][0][0]);
        for l in 0..4 {
            x = x.add(gs[rr][m][l].v[0][0].mul(gs[l][n][s].v[0][0])).sub(gs[rr][n][l].v[0][0].mul(gs[l][m][s].v[0][0]));
        }
        x
    };
    let mut ok11 = true;
    for m in 0..4 {
        for n in 0..4 {
            for rr in 0..4 {
                let lhs = dw(m, n, rr).sub(dw(n, m, rr));
                let mut rhs = C::zero();
                for s in 0..4 {
                    let tor = gs[m][n][s].v[0][0].sub(gs[n][m][s].v[0][0]);
                    rhs = rhs.add(riem(m, n, rr, s).mul(vv[s].v[0][0])).add(tor.mul(w[s][rr].v[0][0]));
                }
                ok11 &= lhs == rhs;
            }
        }
    }
    r.check("R11", "(4.45)-(4.46) as printed", ok11, "polynomial connection and covector, 64 components".into());

    // R12: tetrad e^a_rho(x), spin connection omega_{mu ab}(x), affine connection from the tetrad postulate
    let gUc: Vec<M> = g0v.clone();
    let gLc: Vec<M> = (0..4).map(|a| msc(&gUc[a], C::r(ETA[a]))).collect();
    let gUUc = |a: usize, b: usize| -> M { msc(&msub(&mmul(&gUc[a], &gUc[b]), &mmul(&gUc[b], &gUc[a])), C::rq(1, 2)) };
    let pt3: [C; 4] = [C::r(1), C::r(0), C::r(-1), C::r(1)];
    let ecomp = |a: usize, rho: usize| -> J {
        let mut t = if a == rho { vec![(C::r(1), [0u32, 0, 0, 0])] } else { vec![] };
        let c = ((a + 2 * rho) % 5) as i128 - 2;
        if c != 0 {
            let mut ex = [0u32; 4];
            ex[(a + rho) % 4] += 1;
            ex[(a * rho + 1) % 4] += ((a + rho) % 2) as u32;
            t.push((C::rq(c, 7), ex));
        }
        poly(&t, &pt3)
    };
    let e_mat: Vec<Vec<J>> = (0..4).map(|a| (0..4).map(|rho| ecomp(a, rho)).collect()).collect();
    let mut ej = J::cst(&zm(4, 4));
    for a in 0..4 {
        for rho in 0..4 {
            let mut unit = zm(4, 4);
            unit[a][rho] = C::r(1);
            ej = ej.add(&e_mat[a][rho].smul(&J::cst(&unit)));
        }
    }
    let eij = ej.inv(); // eij[rho][a] = e_a^rho
    let comp = |m: &J, i: usize, j: usize| -> J {
        J { v: vec![vec![m.v[i][j]]], d: m.d.iter().map(|x| vec![vec![x[i][j]]]).collect(), dd: m.dd.iter().map(|r| r.iter().map(|x| vec![vec![x[i][j]]]).collect()).collect() }
    };
    let mut om = vec![vec![vec![J::cst(&vec![vec![C::zero()]]); 4]; 4]; 4]; // omega_{mu a b}
    for mu in 0..4 {
        for a in 0..4 {
            for b in (a + 1)..4 {
                let c0 = ((mu + 3 * a + 5 * b) % 7) as i128 - 3;
                let c1 = ((2 * mu + a + b) % 5) as i128 - 2;
                let mut ex = [0u32; 4];
                ex[(mu + a + b) % 4] = 1;
                let j = poly(&[(C::r(c0), [0, 0, 0, 0]), (C::r(c1), ex)], &pt3);
                om[mu][a][b] = j.clone();
                om[mu][b][a] = j.sc(C::r(-1));
            }
        }
    }
    let gaff: Vec<Vec<Vec<J>>> = (0..4).map(|rho| (0..4).map(|mu| (0..4).map(|s| {
        let mut x = J::cst(&vec![vec![C::zero()]]);
        for a in 0..4 {
            let mut inner = e_mat[a][rho].der(mu);
            for b in 0..4 {
                inner = inner.add(&om[mu][a][b].sc(C::r(ETA[a])).mul(&e_mat[b][rho]));
            }
            x = x.add(&comp(&eij, s, a).mul(&inner));
        }
        x
    }).collect()).collect()).collect();
    let gsp: Vec<J> = (0..4).map(|mu| {
        let mut x = J::cst(&zm(4, 4));
        for a in 0..4 {
            for b in 0..4 {
                x = x.add(&om[mu][a][b].smul(&J::cst(&gUUc(a, b))).sc(C::rq(-1, 4)));
            }
        }
        x
    }).collect();
    let gco: Vec<J> = (0..4).map(|rho| {
        let mut x = J::cst(&zm(4, 4));
        for a in 0..4 {
            x = x.add(&e_mat[a][rho].smul(&J::cst(&gLc[a])));
        }
        x
    }).collect();
    let mut dgam0 = true;
    for mu in 0..4 {
        for rho in 0..4 {
            let mut x = msub(&gco[rho].d[mu], &msub(&mmul(&gsp[mu].v, &gco[rho].v), &mmul(&gco[rho].v, &gsp[mu].v)));
            for s in 0..4 {
                x = msub(&x, &msc(&gco[s].v, gaff[rho][mu][s].v[0][0]));
            }
            dgam0 &= mzero(&x);
        }
    }
    let ev: M = ej.v.clone();
    let mut gmv = zm(4, 4);
    for rr in 0..4 {
        for s in 0..4 {
            let mut x = C::zero();
            for a in 0..4 {
                x = x.add(ev[a][rr].mul(C::r(ETA[a])).mul(ev[a][s]));
            }
            gmv[rr][s] = x;
        }
    }
    let gmi = minv(&gmv);
    let gup: Vec<M> = (0..4).map(|rr| (0..4).fold(zm(4, 4), |acc, s| madd(&acc, &msc(&gco[s].v, gmi[rr][s])))).collect();
    let gcoUU = |a: usize, b: usize| -> M { msc(&msub(&mmul(&gup[a], &gup[b]), &mmul(&gup[b], &gup[a])), C::rq(1, 2)) };
    let mut ok12 = true;
    let mut half_fails = true;
    for (m0, n0) in [(0usize, 2usize), (0, 3), (1, 2), (1, 3)] {
        let omg = madd(&msub(&gsp[m0].d[n0], &gsp[n0].d[m0]), &msub(&mmul(&gsp[m0].v, &gsp[n0].v), &mmul(&gsp[n0].v, &gsp[m0].v)));
        let rie = |rr: usize, s: usize| -> C {
            let mut x = gaff[rr][m0][s].d[n0][0][0].sub(gaff[rr][n0][s].d[m0][0][0]);
            for l in 0..4 {
                x = x.add(gaff[rr][m0][l].v[0][0].mul(gaff[l][n0][s].v[0][0])).sub(gaff[rr][n0][l].v[0][0].mul(gaff[l][m0][s].v[0][0]));
            }
            x
        };
        let mut rhs = zm(4, 4);
        for rr in 0..4 {
            for s in 0..4 {
                let mut rl = C::zero();
                for s2 in 0..4 {
                    rl = rl.add(rie(rr, s2).mul(gmv[s2][s]));
                }
                rhs = madd(&rhs, &msc(&gcoUU(rr, s), rl));
            }
        }
        ok12 &= omg == msc(&rhs, C::rq(1, 4));
        half_fails &= omg != msc(&rhs, C::rq(1, 2));
    }
    r.check("R12", "(4.47)-(4.48): Gamma_mu = -(1/4) omega gamma; curvature factor 1/4 with the full sum", dgam0 && ok12 && half_fails,
        format!("D gamma = 0: {}, factor 1/4: {}, factor 1/2 fails: {}", dgam0, ok12, half_fails));

    let verdict = if r.failed == 0 { "ALL PASS".to_string() } else { format!("{} FAILED", r.failed) };
    r.lines.push(format!("verdict: {} of {} checks pass: {}", r.total - r.failed, r.total, verdict));
    let text = r.lines.join("\n") + "\n";
    print!("{}", text);
    fs::write(&out, &text).expect("cannot write the report");
    if r.failed > 0 {
        std::process::exit(1);
    }
}

/// Solve a linear system given as augmented rows [coefficients..., right-hand side] with n unknowns exactly;
/// returns the unique solution or None (inconsistent or not unique).
fn solve(mut a: Vec<Vec<Q>>, n: usize) -> Option<Vec<Q>> {
    let rows = a.len();
    let mut piv = vec![];
    let mut r = 0;
    for c in 0..n {
        let Some(p) = (r..rows).find(|&i| !a[i][c].z()) else { continue };
        a.swap(r, p);
        let inv = Q::i(1).div(a[r][c]);
        for k in 0..=n {
            a[r][k] = a[r][k].mul(inv);
        }
        for i in 0..rows {
            if i != r && !a[i][c].z() {
                let f = a[i][c];
                for k in 0..=n {
                    a[i][k] = a[i][k].sub(f.mul(a[r][k]));
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    if piv.len() != n || (r..rows).any(|i| !a[i][n].z()) {
        return None;
    }
    let mut x = vec![Q::i(0); n];
    for (row, &c) in piv.iter().enumerate() {
        x[c] = a[row][n];
    }
    Some(x)
}
