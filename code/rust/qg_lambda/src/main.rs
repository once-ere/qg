//! qg_lambda: an estimate of the cosmological constant from (a) the zero-point (vacuum) energy density that quantum
//! field theory assigns to every field mode below a momentum cutoff Lambda, and (b) the condensation energy of the
//! first breaking of this project (V_min, read from data/vds.tsv in units of Lambda^4).
//! (a) A free mode of energy E_k contributes +E_k/2 per bosonic degree of freedom and -E_k/2 per fermionic one. For
//! massless modes below the cutoff the energy density per degree of freedom is Lambda^4/(16 pi^2), so
//! rho_zp = (N_B - N_F) Lambda^4/(16 pi^2). Dark sector before the breaking: 4 massless vectors of the compact group
//! (2 polarizations each), N_B = 8; the dark spinor (2 Dirac fields x 4), N_F = 8: the Lambda^4 term cancels.
//! Standard Model: N_B = 28, N_F = 90 (with three massless left-handed neutrinos): N_B - N_F = -62.
//! (b) rho_cond = V_min Lambda^4 (negative). Total rho = c Lambda^4, c = (N_B - N_F)/(16 pi^2) + V_min.
//! (c) rho_Lambda = Omega_Lambda 3 H0^2 c^2/(8 pi G) in eV^4 (H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685, Planck 2018).
//! Checks: L01 the per-mode integral; L02 the counting; L03 rho_Lambda; L04 the cutoffs Lambda* = (rho_Lambda/|c|)^(1/4)
//! and the mismatch at the Planck scale; L05 the sign of the estimates.
//! HOW TO RUN (from code/rust): cargo run --release -p qg_lambda -- ../../reports/lambda_rust.txt ../../data/lambda.tsv
use std::f64::consts::PI;
use std::fs;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rpath = a.get(1).cloned().unwrap_or("lambda_rust.txt".into());
    let vpath = a.get(2).cloned().unwrap_or("lambda.tsv".into());
    let dir = std::path::Path::new(&vpath).parent().map(|x| x.to_path_buf()).unwrap_or_default();
    let vds = fs::read_to_string(dir.join("vds.tsv")).unwrap_or_default();
    let vmin: f64 = vds.lines().find(|l| l.starts_with("Vmin\t")).and_then(|l| l.split('\t').nth(1)).and_then(|s| s.parse().ok()).unwrap_or(f64::NAN);
    let mut lines = vec!["qg_lambda: QFT zero-point energy plus condensation energy versus the observed cosmological constant".to_string()];
    let (mut fail, mut tot) = (0, 0);
    let mut check = |id: &str, w: &str, ok: bool, d: String, lines: &mut Vec<String>| { tot += 1; if !ok { fail += 1; } lines.push(format!("{} {}: {} ({})", id, w, if ok { "PASS" } else { "FAIL" }, d)); };
    let n = 2000;
    let h = 1.0 / n as f64;
    let mut s = 0.0;
    for i in 0..=n { let k = i as f64 * h; let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }; s += w * k.powi(3); }
    let per = 0.5 * s * h / 3.0 / (2.0 * PI * PI);
    let unit = 1.0 / (16.0 * PI * PI);
    check("L01", "zero-point energy density per massless degree of freedom = Lambda^4/(16 pi^2)", (per - unit).abs() < 1e-14, format!("{:.12e}", per), &mut lines);
    let (nb_d, nf_d) = (4 * 2, 2 * 4);
    let (nb_sm, nf_sm) = (16 + 9 + 2 + 1, 72 + 12 + 6);
    check("L02", "dark sector: N_B = N_F = 8, the Lambda^4 term cancels; Standard Model: N_B - N_F = -62", nb_d == nf_d && nb_sm - nf_sm == -62,
        format!("dark {} - {}, Standard Model {} - {}", nb_d, nf_d, nb_sm, nf_sm), &mut lines);
    let (c, g, hbar, ev) = (2.99792458e8, 6.67430e-11, 1.054571817e-34, 1.602176634e-19);
    let mpc = 3.0856775814913673e22;
    let h0 = 67.4e3 / mpc;
    let omega_l = 0.685;
    let rho_si = omega_l * 3.0 * h0 * h0 * c * c / (8.0 * PI * g);
    let hbarc_evm = hbar * c / ev;
    let rho_ev4 = rho_si / ev * hbarc_evm.powi(3);
    let scale_mev = rho_ev4.powf(0.25) * 1e3;
    check("L03", "observed dark-energy density rho_Lambda (Planck 2018 H0, Omega_Lambda)", (rho_ev4 - 2.52e-11).abs() / 2.52e-11 < 0.01,
        format!("rho_Lambda = {:.4e} eV^4 = ({:.4} meV)^4", rho_ev4, scale_mev), &mut lines);
    let c_dark = (nb_d as f64 - nf_d as f64) * unit + vmin;
    let c_all = ((nb_d + nb_sm) as f64 - (nf_d + nf_sm) as f64) * unit + vmin;
    let lam_dark_mev = (rho_ev4 / c_dark.abs()).powf(0.25) * 1e3;
    let lam_all_mev = (rho_ev4 / c_all.abs()).powf(0.25) * 1e3;
    let mpl_ev = (hbar * c.powi(5) / g).sqrt() / ev;
    let mismatch = (c_all.abs() * mpl_ev.powi(4) / rho_ev4).log10();
    check("L04", "cutoffs that reproduce |rho_Lambda|", lam_dark_mev > 0.0 && lam_all_mev > 0.0,
        format!("dark sector alone: c = {:.4e}, Lambda* = {:.3} meV; with the Standard Model: c = {:.4e}, Lambda* = {:.3} meV; Planck cutoff overshoots by 10^{:.1}", c_dark, lam_dark_mev, c_all, lam_all_mev, mismatch), &mut lines);
    check("L05", "sign: both estimates are negative (an anti-de Sitter vacuum), opposite to the observed positive dark energy", c_dark < 0.0 && c_all < 0.0,
        format!("c_dark = {:.4e}, c_all = {:.4e}", c_dark, c_all), &mut lines);
    let vals = [("Vmin", format!("{:.6e}", vmin)), ("rho_Lambda_eV4", format!("{:.4e}", rho_ev4)), ("rho_Lambda_scale_meV", format!("{:.4}", scale_mev)),
        ("c_dark", format!("{:.4e}", c_dark)), ("c_all", format!("{:.4e}", c_all)), ("Lambda_dark_meV", format!("{:.3}", lam_dark_mev)),
        ("Lambda_all_meV", format!("{:.3}", lam_all_mev)), ("planck_mismatch_log10", format!("{:.1}", mismatch))];
    lines.push(format!("verdict: {} of {} checks pass: {}", tot - fail, tot, if fail == 0 { "ALL PASS".to_string() } else { format!("{} FAILED", fail) }));
    let txt = lines.join("\n") + "\n";
    print!("{}", txt);
    fs::write(&rpath, &txt).expect("report");
    fs::write(&vpath, vals.iter().map(|(k, v)| format!("{}\t{}\n", k, v)).collect::<String>()).expect("values");
    if fail > 0 { std::process::exit(1); }
}
