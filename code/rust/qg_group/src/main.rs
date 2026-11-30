//! qg_group: exact checks of the gauge group of the dark spinor, cg x ncg with
//!     cg  = SU(2)_I x U(1)_N   (compact: isospin and fermion number),
//!     ncg = SU(2,2)            (non-compact: the spin group of the conformal group of M31; it contains the
//!                               Poincare group of M31).
//!
//! Every number is exact: a complex number is a pair of rational numbers (numerator and denominator are 128-bit
//! integers, reduced at every step), so no rounding error can enter.
//!
//! WHAT IS CHECKED (each check prints PASS or FAIL; the last line is the verdict):
//!   G01  the Dirac matrices obey the Clifford relations g^a g^b + g^b g^a = 2 eta^{ab} (eta = diag(1,-1,-1,-1));
//!   G02  g5 = i g^0 g^1 g^2 g^3 = diag(-1,-1,1,1) in the chiral basis (left-handed components on top);
//!   G03  the 15 generators of ncg (6 Lorentz, 4 translations, 4 special conformal, 1 dilation) keep the form
//!        psi-bar psi = psi^dagger g^0 psi invariant (X^dagger g^0 + g^0 X = 0) and have trace 0;
//!   G04  they are linearly independent over the real numbers (so they span su(2,2), of dimension 15);
//!   G05  the commutator of any two of them is a real combination of the 15 (they close into a Lie algebra);
//!   G06  the Lorentz generators and the 4 translations close into a 10-dimensional subalgebra in which the
//!        translations commute with one another and turn as a vector: the Poincare algebra is inside ncg;
//!   G07  the trace form tr(XY) is indefinite on ncg (8 positive, 7 negative directions: ncg is not compact) and
//!        negative definite on cg (cg is compact);
//!   G08  the 6 antisymmetric 4 x 4 matrices C, C g5, C g^m g5 (C = i g^2 g^0) are independent and carry a
//!        representation of ncg (X^T M + M X is again a complex combination of them);
//!   G09  C and C g5 are invariant under the Lorentz generators (pairs of spin zero, S = 0);
//!   G10  a pair psi^T M psi of anticommuting (Grassmann) components survives only if the 8 x 8 matrix M is
//!        antisymmetric: (antisymmetric spinor matrix) x (symmetric isospin matrix) survives,
//!        (antisymmetric spinor matrix) x (antisymmetric isospin matrix) does not;
//!   G11  the dimension of the unbroken algebra (the generators X of cg x ncg with X^T M + M X = 0) for six
//!        condensates M; the one chosen, (C + i C g5) x (polar isovector along 3), leaves dimension 7;
//!   G12  for the chosen condensate the unbroken algebra is exactly the 6 Lorentz generators and T3:
//!        cg x ncg breaks to SL(2,C) x U(1)_T3;
//!   G13  in the isospin-triplet pair with T3 = 0 the products of the isospin charges of the two dark spinors are
//!        <t1 t1> = <t2 t2> = +1/4 and <t3 t3> = -1/4: only the exchange of the T3 boson attracts;
//!   G14  the discrete unbroken element g = i (1 x i s1) (isospin rotation by pi about axis 1 times the phase i of
//!        fermion number) keeps the chosen condensate, reverses T3, and satisfies g^2 = +1 (a group Z2);
//!   G15  stage I of the two-stage breaking: the isovector pseudoscalar density <psi-bar i g5 tau3 psi> leaves
//!        Lorentz + D + T3 + N (dimension 9), while psi-bar psi leaves all 19 generators;
//!   G16  stage I + stage II (the pair (C g5) x (i s2 s3)): the unbroken algebra is Lorentz + T3 (dimension 7).
//!
//! HOW TO RUN (from the folder code/rust of the repository):
//!     cargo run --release -p qg_group -- ../../reports/group_rust.txt ../../data/group.tsv
//! The first argument is the report, the second the file of named values (KEY<TAB>VALUE) that the documents read.
#![allow(non_snake_case)]

use std::fmt;
use std::fs;

// ---------------------------------------------------------------------------------------------------------------
// Exact rational numbers
// ---------------------------------------------------------------------------------------------------------------

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// A rational number n/d with d > 0 and gcd(n, d) = 1.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q {
    n: i128,
    d: i128,
}

impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "division by zero");
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * n / g, d: s * d / g }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn zero() -> Q {
        Q::int(0)
    }
    fn is_zero(&self) -> bool {
        self.n == 0
    }
    fn add(self, o: Q) -> Q {
        Q::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
    fn sub(self, o: Q) -> Q {
        Q::new(self.n * o.d - o.n * self.d, self.d * o.d)
    }
    fn mul(self, o: Q) -> Q {
        Q::new(self.n * o.n, self.d * o.d)
    }
    fn div(self, o: Q) -> Q {
        Q::new(self.n * o.d, self.d * o.n)
    }
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
}

impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Exact complex numbers re + i im with rational re, im
// ---------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct C {
    re: Q,
    im: Q,
}

impl C {
    fn new(re: Q, im: Q) -> C {
        C { re, im }
    }
    fn r(n: i128) -> C {
        C::new(Q::int(n), Q::zero())
    }
    fn i(n: i128) -> C {
        C::new(Q::zero(), Q::int(n))
    }
    fn zero() -> C {
        C::r(0)
    }
    fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    fn add(self, o: C) -> C {
        C::new(self.re.add(o.re), self.im.add(o.im))
    }
    fn sub(self, o: C) -> C {
        C::new(self.re.sub(o.re), self.im.sub(o.im))
    }
    fn mul(self, o: C) -> C {
        C::new(self.re.mul(o.re).sub(self.im.mul(o.im)), self.re.mul(o.im).add(self.im.mul(o.re)))
    }
    fn conj(self) -> C {
        C::new(self.re, self.im.neg())
    }
    fn scale(self, q: Q) -> C {
        C::new(self.re.mul(q), self.im.mul(q))
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Square complex matrices
// ---------------------------------------------------------------------------------------------------------------

type M = Vec<Vec<C>>;

fn zeros(n: usize) -> M {
    vec![vec![C::zero(); n]; n]
}
fn ident(n: usize) -> M {
    let mut m = zeros(n);
    for k in 0..n {
        m[k][k] = C::r(1);
    }
    m
}
fn from_ints(re: &[&[i128]], im: &[&[i128]]) -> M {
    let n = re.len();
    (0..n).map(|a| (0..n).map(|b| C::new(Q::int(re[a][b]), Q::int(im[a][b]))).collect()).collect()
}
fn mm(a: &M, b: &M) -> M {
    let n = a.len();
    let mut c = zeros(n);
    for i in 0..n {
        for j in 0..n {
            let mut s = C::zero();
            for k in 0..n {
                s = s.add(a[i][k].mul(b[k][j]));
            }
            c[i][j] = s;
        }
    }
    c
}
fn madd(a: &M, b: &M) -> M {
    a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.add(*q)).collect()).collect()
}
fn msub(a: &M, b: &M) -> M {
    a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.sub(*q)).collect()).collect()
}
fn mscale(a: &M, s: C) -> M {
    a.iter().map(|x| x.iter().map(|p| p.mul(s)).collect()).collect()
}
fn tr(a: &M) -> M {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect()
}
fn dag(a: &M) -> M {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i].conj()).collect()).collect()
}
fn trace(a: &M) -> C {
    (0..a.len()).fold(C::zero(), |s, k| s.add(a[k][k]))
}
fn is_zero_m(a: &M) -> bool {
    a.iter().all(|r| r.iter().all(|x| x.is_zero()))
}
fn comm(a: &M, b: &M) -> M {
    msub(&mm(a, b), &mm(b, a))
}
fn kron(a: &M, b: &M) -> M {
    let (na, nb) = (a.len(), b.len());
    let mut c = zeros(na * nb);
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
/// The real coordinates of a matrix: the real parts of its entries, then the imaginary parts.
fn realvec(a: &M) -> Vec<Q> {
    let mut v: Vec<Q> = a.iter().flat_map(|r| r.iter().map(|x| x.re)).collect();
    v.extend(a.iter().flat_map(|r| r.iter().map(|x| x.im)));
    v
}

// ---------------------------------------------------------------------------------------------------------------
// Real linear algebra over the rationals: row reduction, rank, null space, inertia of a symmetric form
// ---------------------------------------------------------------------------------------------------------------

/// Reduced row echelon form of a matrix of rationals; returns (the reduced rows, the pivot columns).
fn rref(mut a: Vec<Vec<Q>>) -> (Vec<Vec<Q>>, Vec<usize>) {
    let rows = a.len();
    if rows == 0 {
        return (a, vec![]);
    }
    let cols = a[0].len();
    let mut piv = vec![];
    let mut r = 0;
    for c in 0..cols {
        if r == rows {
            break;
        }
        let Some(p) = (r..rows).find(|&i| !a[i][c].is_zero()) else { continue };
        a.swap(r, p);
        let inv = Q::int(1).div(a[r][c]);
        for k in 0..cols {
            a[r][k] = a[r][k].mul(inv);
        }
        for i in 0..rows {
            if i != r && !a[i][c].is_zero() {
                let f = a[i][c];
                for k in 0..cols {
                    a[i][k] = a[i][k].sub(f.mul(a[r][k]));
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    (a, piv)
}

fn rank(vectors: &[Vec<Q>]) -> usize {
    rref(vectors.to_vec()).1.len()
}

/// A basis of the null space {x : A x = 0} of a matrix A given by its columns (each column a vector of rationals),
/// in reduced form (each basis vector has a 1 at its own free variable).
fn null_space(columns: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let ncol = columns.len();
    let nrow = columns[0].len();
    let a: Vec<Vec<Q>> = (0..nrow).map(|i| (0..ncol).map(|j| columns[j][i]).collect()).collect();
    let (red, piv) = rref(a);
    let free: Vec<usize> = (0..ncol).filter(|c| !piv.contains(c)).collect();
    let mut basis = vec![];
    for &f in &free {
        let mut v = vec![Q::zero(); ncol];
        v[f] = Q::int(1);
        for (row, &pc) in piv.iter().enumerate() {
            v[pc] = red[row][f].neg();
        }
        basis.push(v);
    }
    // put the basis itself in reduced row echelon form, so that it can be compared with an expected one
    rref(basis).0.into_iter().filter(|v| v.iter().any(|x| !x.is_zero())).collect()
}

/// The numbers of positive, negative and zero directions of a real symmetric form (Sylvester's law of inertia),
/// by exact congruence: rows and columns are combined until the form is diagonal.
fn inertia(mut g: Vec<Vec<Q>>) -> (usize, usize, usize) {
    let n = g.len();
    let (mut pos, mut neg, mut zer) = (0, 0, 0);
    let mut k = 0;
    while k < n {
        // a non-zero diagonal entry at or after k
        if let Some(p) = (k..n).find(|&i| !g[i][i].is_zero()) {
            g.swap(k, p);
            for row in g.iter_mut() {
                row.swap(k, p);
            }
        } else if let Some((i, j)) =
            (k..n).flat_map(|i| (k..n).map(move |j| (i, j))).find(|&(i, j)| i != j && !g[i][j].is_zero())
        {
            // all diagonal entries vanish but g[i][j] does not: replace row/column i by (i) + (j)
            for c in 0..n {
                let v = g[j][c];
                g[i][c] = g[i][c].add(v);
            }
            for r in 0..n {
                let v = g[r][j];
                g[r][i] = g[r][i].add(v);
            }
            continue;
        } else {
            zer += n - k;
            break;
        }
        let d = g[k][k];
        if d.n > 0 {
            pos += 1
        } else {
            neg += 1
        }
        for i in (k + 1)..n {
            let f = g[i][k].div(d);
            for c in k..n {
                let v = g[k][c];
                g[i][c] = g[i][c].sub(f.mul(v));
            }
        }
        for r in (k + 1)..n {
            g[r][k] = Q::zero();
        }
        for c in (k + 1)..n {
            g[k][c] = Q::zero();
        }
        k += 1;
    }
    (pos, neg, zer)
}

// ---------------------------------------------------------------------------------------------------------------
// The objects of the theory
// ---------------------------------------------------------------------------------------------------------------

struct Setup {
    gam: Vec<M>,       // g^0, g^1, g^2, g^3
    g5: M,             // g5
    cc: M,             // C = i g^2 g^0
    ncg: Vec<M>,       // the 15 generators of su(2,2), in the order L1..L6, P1..P4, K1..K4, D
    ncg_names: Vec<String>,
    iso: Vec<M>,       // the Pauli matrices s1, s2, s3
}

fn setup() -> Setup {
    let s0 = ident(2);
    let s1 = from_ints(&[&[0, 1], &[1, 0]], &[&[0, 0], &[0, 0]]);
    let s2 = from_ints(&[&[0, 0], &[0, 0]], &[&[0, -1], &[1, 0]]);
    let s3 = from_ints(&[&[1, 0], &[0, -1]], &[&[0, 0], &[0, 0]]);
    let sig = [s0.clone(), s1.clone(), s2.clone(), s3.clone()];
    let neg = |m: &M| mscale(m, C::r(-1));
    let sigb = [s0.clone(), neg(&s1), neg(&s2), neg(&s3)];
    // g^m = [[0, sigma^m], [sigma-bar^m, 0]] (chiral basis; the upper two components are left-handed)
    let gam: Vec<M> = (0..4)
        .map(|m| {
            let mut g = zeros(4);
            for a in 0..2 {
                for b in 0..2 {
                    g[a][b + 2] = sig[m][a][b];
                    g[a + 2][b] = sigb[m][a][b];
                }
            }
            g
        })
        .collect();
    let g5 = mscale(&mm(&mm(&gam[0], &gam[1]), &mm(&gam[2], &gam[3])), C::i(1));
    let cc = mscale(&mm(&gam[2], &gam[0]), C::i(1));
    let id4 = ident(4);
    let half = Q::new(1, 2);
    let pl = mscale(&msub(&id4, &g5), C::new(half, Q::zero())); // (1 - g5)/2
    let pr = mscale(&madd(&id4, &g5), C::new(half, Q::zero())); // (1 + g5)/2
    let mut ncg = vec![];
    let mut names = vec![];
    let mut k = 0;
    for a in 0..4 {
        for b in (a + 1)..4 {
            k += 1;
            ncg.push(mscale(&comm(&gam[a], &gam[b]), C::new(Q::new(1, 4), Q::zero())));
            names.push(format!("L{}", k));
        }
    }
    for m in 0..4 {
        ncg.push(mscale(&mm(&gam[m], &pl), C::i(1)));
        names.push(format!("P{}", m + 1));
    }
    for m in 0..4 {
        ncg.push(mscale(&mm(&gam[m], &pr), C::i(1)));
        names.push(format!("K{}", m + 1));
    }
    ncg.push(mscale(&g5, C::new(half, Q::zero())));
    names.push("D".to_string());
    Setup { gam, g5, cc, ncg, ncg_names: names, iso: vec![s1, s2, s3] }
}

/// The 19 generators of cg x ncg acting on the 8 components (spinor index first, isospin index second), with names.
fn full_generators(s: &Setup) -> (Vec<M>, Vec<String>) {
    let id2 = ident(2);
    let id4 = ident(4);
    let mut g: Vec<M> = s.ncg.iter().map(|x| kron(x, &id2)).collect();
    let mut names = s.ncg_names.clone();
    for (a, sa) in s.iso.iter().enumerate() {
        g.push(kron(&id4, &mscale(sa, C::new(Q::zero(), Q::new(1, 2))))); // i s_a / 2
        names.push(format!("T{}", a + 1));
    }
    g.push(mscale(&ident(8), C::i(1))); // i 1: the phase of fermion number
    names.push("N".to_string());
    (g, names)
}

/// The basis vectors of the unbroken algebra of a condensate M (8 x 8): the null space of X -> X^T M + M X.
fn unbroken(gens: &[M], m: &M) -> Vec<Vec<Q>> {
    let cols: Vec<Vec<Q>> = gens.iter().map(|x| realvec(&madd(&mm(&tr(x), m), &mm(m, x)))).collect();
    null_space(&cols)
}

fn describe(v: &[Q], names: &[String]) -> String {
    let parts: Vec<String> = v
        .iter()
        .zip(names)
        .filter(|(c, _)| !c.is_zero())
        .map(|(c, n)| if *c == Q::int(1) { n.clone() } else { format!("{} {}", c, n) })
        .collect();
    parts.join(" + ")
}

// ---------------------------------------------------------------------------------------------------------------
// The checks
// ---------------------------------------------------------------------------------------------------------------

struct Report {
    lines: Vec<String>,
    values: Vec<(String, String)>,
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
    }
    fn value(&mut self, k: &str, v: String) {
        self.values.push((k.to_string(), v));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let report_path = args.get(1).cloned().unwrap_or_else(|| "group_rust.txt".to_string());
    let values_path = args.get(2).cloned().unwrap_or_else(|| "group.tsv".to_string());
    let s = setup();
    let mut r = Report { lines: vec![], values: vec![], failed: 0, total: 0 };
    r.lines.push("qg_group: exact checks of the gauge group cg x ncg = (SU(2)_I x U(1)_N) x SU(2,2)".to_string());

    // G01 Clifford relations
    let eta = [1i128, -1, -1, -1];
    let mut ok = true;
    for a in 0..4 {
        for b in 0..4 {
            let lhs = madd(&mm(&s.gam[a], &s.gam[b]), &mm(&s.gam[b], &s.gam[a]));
            let rhs = if a == b { mscale(&ident(4), C::r(2 * eta[a])) } else { zeros(4) };
            ok &= lhs == rhs;
        }
    }
    r.check("G01", "Clifford relations of the Dirac matrices", ok, "16 of 16 products".into());

    // G02 g5
    let want = from_ints(&[&[-1, 0, 0, 0], &[0, -1, 0, 0], &[0, 0, 1, 0], &[0, 0, 0, 1]], &[&[0; 4], &[0; 4], &[0; 4], &[0; 4]]);
    r.check("G02", "g5 = diag(-1,-1,1,1)", s.g5 == want, "chiral basis, left-handed on top".into());

    // G03 the form and the trace
    let g0 = &s.gam[0];
    let ok3 = s.ncg.iter().all(|x| is_zero_m(&madd(&mm(&dag(x), g0), &mm(g0, x))) && trace(x).is_zero());
    r.check("G03", "15 generators keep psi-bar psi and are traceless", ok3, "X^dagger g0 + g0 X = 0".into());

    // G04 independence
    let vecs: Vec<Vec<Q>> = s.ncg.iter().map(realvec).collect();
    let rk = rank(&vecs);
    r.check("G04", "the 15 generators are independent", rk == 15, format!("real rank {}", rk));
    r.value("dim_ncg", rk.to_string());

    // G05 closure
    let mut ok5 = true;
    for a in 0..15 {
        for b in (a + 1)..15 {
            let mut w = vecs.clone();
            w.push(realvec(&comm(&s.ncg[a], &s.ncg[b])));
            ok5 &= rank(&w) == 15;
        }
    }
    r.check("G05", "the commutators close in the span of the 15", ok5, "105 commutators".into());

    // G06 Poincare subalgebra: L1..L6 (0..6) and P1..P4 (6..10)
    let poin: Vec<Vec<Q>> = (0..10).map(|k| realvec(&s.ncg[k])).collect();
    let mut ok6 = true;
    for a in 6..10 {
        for b in 6..10 {
            ok6 &= is_zero_m(&comm(&s.ncg[a], &s.ncg[b]));
        }
    }
    let trans: Vec<Vec<Q>> = (6..10).map(|k| realvec(&s.ncg[k])).collect();
    for a in 0..6 {
        for b in 6..10 {
            let mut w = trans.clone();
            w.push(realvec(&comm(&s.ncg[a], &s.ncg[b])));
            ok6 &= rank(&w) == 4;
        }
        for b in 0..10 {
            let mut w = poin.clone();
            w.push(realvec(&comm(&s.ncg[a], &s.ncg[b])));
            ok6 &= rank(&w) == 10;
        }
    }
    r.check("G06", "Lorentz + translations form the Poincare subalgebra", ok6,
        "translations commute, turn as a vector, 10 dimensions".into());
    r.value("dim_poincare", "10".into());

    // G07 the trace form: indefinite on ncg, negative definite on cg
    let gram = |gs: &[M]| -> Vec<Vec<Q>> {
        gs.iter().map(|x| gs.iter().map(|y| trace(&mm(x, y)).re).collect()).collect()
    };
    let (p, n, z) = inertia(gram(&s.ncg));
    let (cgens, _) = full_generators(&s);
    let cg: Vec<M> = cgens[15..19].to_vec();
    let (pc, nc, zc) = inertia(gram(&cg));
    r.check("G07", "trace form: ncg indefinite, cg negative definite", p == 8 && n == 7 && z == 0 && pc == 0 && nc == 4 && zc == 0,
        format!("ncg ({},{},{}), cg ({},{},{}) as (positive, negative, zero)", p, n, z, pc, nc, zc));
    r.value("ncg_positive", p.to_string());
    r.value("ncg_negative", n.to_string());

    // G08 the six antisymmetric pair matrices
    let cg5 = mm(&s.cc, &s.g5);
    let mut anti = vec![s.cc.clone(), cg5.clone()];
    for m in 0..4 {
        anti.push(mm(&mm(&s.cc, &s.gam[m]), &s.g5));
    }
    let all_anti = anti.iter().all(|a| *a == mscale(&tr(a), C::r(-1)));
    // real span of the 6 and of i times the 6 (a complex representation of dimension 6)
    let mut span: Vec<Vec<Q>> = anti.iter().map(realvec).collect();
    span.extend(anti.iter().map(|a| realvec(&mscale(a, C::i(1)))));
    let rs = rank(&span);
    let mut ok8 = all_anti && rs == 12;
    for x in &s.ncg {
        for a in &anti {
            let mut w = span.clone();
            w.push(realvec(&madd(&mm(&tr(x), a), &mm(a, x))));
            ok8 &= rank(&w) == 12;
        }
    }
    r.check("G08", "the 6 antisymmetric pair matrices carry a representation of ncg", ok8,
        format!("all antisymmetric: {}, complex rank {}", all_anti, rs / 2));

    // G09 C and C g5 are Lorentz scalars
    let ok9 = [&s.cc, &cg5].iter().all(|mat| (0..6).all(|k| is_zero_m(&madd(&mm(&tr(&s.ncg[k]), mat), &mm(mat, &s.ncg[k])))));
    r.check("G09", "C and C g5 are Lorentz scalars (S = 0)", ok9, "L^T M + M L = 0 for the 6 Lorentz generators".into());

    // G10 Grassmann: only the antisymmetric part of the 8 x 8 matrix survives
    let isym = mm(&mscale(&s.iso[1], C::i(1)), &s.iso[2]); // i s2 s3: symmetric (the isovector along 3)
    let ianti = mscale(&s.iso[1], C::i(1)); // i s2: antisymmetric (the isospin singlet)
    let mfull = kron(&s.cc, &isym);
    let mdead = kron(&s.cc, &ianti);
    let sym_part_dead = madd(&mdead, &tr(&mdead));
    let ok10 = isym == tr(&isym) && mfull == mscale(&tr(&mfull), C::r(-1)) && is_zero_m(&msub(&mdead, &tr(&mdead))) && !is_zero_m(&sym_part_dead);
    r.check("G10", "Grassmann pairs: spinor-antisymmetric x isospin-symmetric survives, x isospin-antisymmetric vanishes", ok10,
        "C x (i s2 s3) is antisymmetric; C x (i s2) is symmetric".into());

    // G11 and G12 unbroken algebras
    let (gens, names) = full_generators(&s);
    r.value("dim_cg_ncg", gens.len().to_string());
    let iso3 = isym.clone();
    let iso12 = madd(&mm(&mscale(&s.iso[1], C::i(1)), &s.iso[0]), &mscale(&mm(&mscale(&s.iso[1], C::i(1)), &s.iso[1]), C::i(1)));
    let ic = C::i(1);
    let cases: Vec<(&str, M, M, usize)> = vec![
        ("C, polar isovector", s.cc.clone(), iso3.clone(), 11),
        ("C g5, polar isovector", cg5.clone(), iso3.clone(), 11),
        ("C + C g5, polar isovector", madd(&s.cc, &cg5), iso3.clone(), 11),
        ("C + i C g5, polar isovector (chosen)", madd(&s.cc, &mscale(&cg5, ic)), iso3.clone(), 7),
        ("C + 2i C g5, polar isovector", madd(&s.cc, &mscale(&cg5, C::i(2))), iso3.clone(), 7),
        ("C + i C g5, isovector 1 + i 2", madd(&s.cc, &mscale(&cg5, ic)), iso12.clone(), 7),
    ];
    let mut ok11 = true;
    let mut det = vec![];
    for (k, (lab, ms, mi, expect)) in cases.iter().enumerate() {
        let ub = unbroken(&gens, &kron(ms, mi));
        ok11 &= ub.len() == *expect;
        let list: Vec<String> = ub.iter().map(|v| describe(v, &names)).collect();
        r.lines.push(format!("     case {}: {}: unbroken dimension {}: {}", k + 1, lab, ub.len(), list.join("; ")));
        det.push(format!("{}", ub.len()));
        r.value(&format!("unbroken_case{}", k + 1), ub.len().to_string());
    }
    r.check("G11", "dimensions of the unbroken algebras of six condensates", ok11, format!("11, 11, 11, 7, 7, 7 expected; found {}", det.join(", ")));

    let chosen = kron(&madd(&s.cc, &mscale(&cg5, ic)), &iso3);
    let ub = unbroken(&gens, &chosen);
    let mut expected: Vec<Vec<Q>> = vec![];
    for k in [0usize, 1, 2, 3, 4, 5, 17] {
        let mut v = vec![Q::zero(); 19];
        v[k] = Q::int(1);
        expected.push(v);
    }
    r.check("G12", "chosen condensate: unbroken algebra = Lorentz + T3, i.e. SL(2,C) x U(1)_T3", ub == expected,
        format!("{} generators: {}", ub.len(), ub.iter().map(|v| describe(v, &names)).collect::<Vec<_>>().join(", ")));
    r.value("dim_unbroken", ub.len().to_string());
    r.value("dim_broken", (gens.len() - ub.len()).to_string());

    // G13 isospin charge products in the T3 = 0 triplet pair (u d + d u)/sqrt 2: work with u d + d u and divide by 2
    let st: Vec<C> = vec![C::zero(), C::r(1), C::r(1), C::zero()]; // components uu, ud, du, dd
    let mut prods = vec![];
    for a in 0..3 {
        let ta = mscale(&s.iso[a], C::new(Q::new(1, 2), Q::zero()));
        let op = kron(&ta, &ta);
        let mut e = C::zero();
        for i in 0..4 {
            for j in 0..4 {
                e = e.add(st[i].conj().mul(op[i][j]).mul(st[j]));
            }
        }
        prods.push(e.scale(Q::new(1, 2)));
    }
    let q14 = C::new(Q::new(1, 4), Q::zero());
    let ok13 = prods[0] == q14 && prods[1] == q14 && prods[2] == C::new(Q::new(-1, 4), Q::zero());
    r.check("G13", "isospin charge products in the T3 = 0 triplet pair", ok13,
        format!("<t1 t1> = {}, <t2 t2> = {}, <t3 t3> = {}", prods[0].re, prods[1].re, prods[2].re));
    r.value("t1t1", prods[0].re.to_string());
    r.value("t3t3", prods[2].re.to_string());

    // G14 the discrete part UNK: the element g = e^{i pi/2} (1 (x) i s1) of U(1)_N x SU(2)_I (a rotation by pi about
    // the isospin axis 1, followed by the fermion-number phase i) leaves the chosen condensate invariant
    // (g^T M g = M, because psi -> g psi sends psi^T M psi to psi^T g^T M g psi), is not in SL(2,C) x U(1)_T3
    // (it reverses T3: g^-1 T3 g = -T3), and g^2 = +1: g generates a group Z2 of two elements.
    let g = mscale(&kron(&ident(4), &mscale(&s.iso[0], C::i(1))), C::i(1));
    let ginv = mscale(&kron(&ident(4), &mscale(&s.iso[0], C::i(-1))), C::i(-1));
    let t3 = &gens[17];
    let keeps = mm(&mm(&tr(&g), &chosen), &g) == chosen;
    let flips = mm(&mm(&ginv, t3), &g) == mscale(t3, C::r(-1));
    let square = mm(&g, &g) == ident(8);
    r.check("G14", "UNK: g = i (1 x i s1) keeps the condensate, reverses T3, and g^2 = +1", keeps && flips && square,
        format!("keeps: {}, reverses T3: {}, g^2 = +1: {}", keeps, flips, square));

    // G15 the two-stage pattern, stage I: a particle-hole condensate <psi-bar Gamma psi> is unchanged by psi -> (1 + eps X) psi
    // when [X, Gamma] = 0 (because psi-bar -> psi-bar (1 - eps X) for X in the algebra of G). For Gamma = i g5 (x) s3 (the
    // isovector pseudoscalar density along 3, fermion number 0) the unbroken algebra is Lorentz + D + T3 + N (dimension 9):
    // SU(2,2) breaks to SL(2,C) x SO(1,1)_D and SU(2)_I to U(1)_T3 (the zeugon survives). For Gamma = 1 nothing breaks.
    let comm_cols = |gm: &M| -> Vec<Vec<Q>> { gens.iter().map(|x| realvec(&msub(&mm(x, gm), &mm(gm, x)))).collect() };
    let ig5 = kron(&mscale(&s.g5, C::i(1)), &s.iso[2]); // i g5 (x) s3: the isovector pseudoscalar density
    let st1 = null_space(&comm_cols(&ig5));
    let mut exp1: Vec<Vec<Q>> = vec![];
    for k in [0usize, 1, 2, 3, 4, 5, 14, 17, 18] {
        let mut v = vec![Q::zero(); 19];
        v[k] = Q::int(1);
        exp1.push(v);
    }
    let st_id = null_space(&comm_cols(&ident(8)));
    r.check("G15", "stage I: <psi-bar i g5 tau3 psi> leaves Lorentz + D + T3 + N (dimension 9); psi-bar psi leaves all 19", st1 == exp1 && st_id.len() == 19,
        format!("{}: {}", st1.len(), st1.iter().map(|v| describe(v, &names)).collect::<Vec<_>>().join(", ")));
    r.value("dim_stage1", st1.len().to_string());

    // G16 stage II: together with the pair condensate (C g5) x (i s2 s3) (spin zero, isotriplet with T3 = 0), the unbroken
    // algebra is Lorentz + T3 (dimension 7); the same holds with C in place of C g5.
    let pair_cols = |m: &M| -> Vec<Vec<Q>> { gens.iter().map(|x| realvec(&madd(&mm(&tr(x), m), &mm(m, x)))).collect() };
    let joint = |m: &M| -> Vec<Vec<Q>> {
        let a = comm_cols(&ig5);
        let b = pair_cols(m);
        a.iter().zip(b.iter()).map(|(u, w)| { let mut z = u.clone(); z.extend(w.iter().cloned()); z }).collect()
    };
    let st2 = null_space(&joint(&kron(&cg5, &iso3)));
    let st2c = null_space(&joint(&kron(&s.cc, &iso3)));
    r.check("G16", "stage I + stage II (C g5 x i s2 s3): unbroken algebra = Lorentz + T3 (dimension 7)", st2 == expected && st2c == expected,
        format!("{}: {}", st2.len(), st2.iter().map(|v| describe(v, &names)).collect::<Vec<_>>().join(", ")));
    r.value("dim_stage2", st2.len().to_string());

    let verdict = if r.failed == 0 { "ALL PASS".to_string() } else { format!("{} FAILED", r.failed) };
    r.lines.push(format!("verdict: {} of {} checks pass: {}", r.total - r.failed, r.total, verdict));
    let text = r.lines.join("\n") + "\n";
    print!("{}", text);
    fs::write(&report_path, &text).expect("cannot write the report");
    let tsv: String = r.values.iter().map(|(k, v)| format!("{}\t{}\n", k, v)).collect();
    fs::write(&values_path, tsv).expect("cannot write the values");
    if r.failed > 0 {
        std::process::exit(1);
    }
}
