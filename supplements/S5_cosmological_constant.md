---
title: "An estimate of the cosmological constant from the zero-point energy of quantum fields and the condensation energy of the dark spinor"
subtitle: "Supplementary document S5 of PROJECT QuantumGravity (repository qg)"
author: "PROJECT QuantumGravity"
date: "30 November 2026"
---

# 0. What this document does

The author asked to combine two energies into one estimate of the cosmological constant: the energy by which the
condensations of this project lower the energy of the vacuum, and the energy density that quantum field theory assigns
to the vacuum. This document

1. defines the cosmological constant, the vacuum energy density, and the observed value (Sections 1 and 2);
2. derives the zero-point energy density of free quantum fields below a momentum cutoff (Section 3);
3. counts the degrees of freedom of the dark sector of this project and of the Standard Model, and shows that the
   leading term cancels in the dark sector (Section 4);
4. adds the condensation energy of the first breaking (Section 5) and obtains the estimate (Section 6);
5. states plainly what the estimate does and does not show (Section 7), and gives the programs and their reports
   (Section 8).

Every number below was computed by a program in Rust, checked by an independent program in Python that takes other
routes, and checked again in the Wolfram Language; all three end with the verdict ALL PASS (Section 8).

# 1. Definitions

* **Units.** Natural units, $\hbar=c=1$: energy, mass and momentum are measured in electronvolts (eV), and an energy
  density in $\mathrm{eV}^4$. One milli-electronvolt is $1\,\mathrm{meV}=10^{-3}\,\mathrm{eV}$.
* **Cosmological constant.** Einstein's equations with a cosmological constant $\Lambda_{\rm cc}$ read
  $$R_{\mu\nu}-\tfrac12 g_{\mu\nu}R+\Lambda_{\rm cc}\,g_{\mu\nu}=8\pi G\,T_{\mu\nu},$$
  where $g_{\mu\nu}$ is the metric, $R_{\mu\nu}$ and $R$ its Ricci tensor and scalar, $G$ Newton's constant and
  $T_{\mu\nu}$ the energy-momentum tensor of matter. A vacuum energy density $\rho_{\rm vac}$ has the energy-momentum
  tensor $T_{\mu\nu}=-\rho_{\rm vac}\,g_{\mu\nu}$ (signature $+,-,-,-$ with the sign convention in which this tensor
  acts like a cosmological constant), so it adds to the cosmological constant:
  $$\Lambda_{\rm eff}=\Lambda_{\rm cc}+8\pi G\,\rho_{\rm vac},\qquad \rho_\Lambda=\frac{\Lambda_{\rm eff}}{8\pi G}.$$
  A positive $\rho_\Lambda$ makes the expansion of the universe accelerate (a de Sitter universe); a negative one
  decelerates it and, alone, gives an anti-de Sitter space.
* **Momentum cutoff** $\Lambda$: the largest momentum of the field modes kept in a calculation. In this project it is
  also the cutoff of the dark spinor's effective theory, the unit in which the first breaking was computed.
* **Degree of freedom**: one independent field mode for each momentum, e.g. one of the two polarizations of a
  massless vector, one real scalar, or one of the four states (two spins, particle and antiparticle) of a Dirac field.
  $N_B$ and $N_F$ are the numbers of bosonic and fermionic degrees of freedom.

# 2. The observed value

The Planck satellite (2018) measured the Hubble constant $H_0=67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ and the share of
dark energy in the energy budget $\Omega_\Lambda=0.685$ [1]. The critical density is $\rho_c=3H_0^2/(8\pi G)$, and

$$\rho_\Lambda=\Omega_\Lambda\,\rho_c=2.5193e-11\ \mathrm{eV}^4
=\big(2.2404\ \mathrm{meV}\big)^4 .$$

This is positive.

# 3. Zero-point energy of free fields

A free field is a set of harmonic oscillators, one for each momentum $\vec k$, with frequency
$E_k=\sqrt{k^2+m^2}$. A bosonic oscillator has ground-state energy $+\tfrac12E_k$. A fermionic mode has ground-state
energy $-\tfrac12E_k$: filling the negative-energy states of the Dirac sea lowers the energy. In a box of volume $V$
there are $V\,d^3k/(2\pi)^3$ modes in $d^3k$, so the zero-point energy density is

$$\rho_{\rm zp}=(N_B-N_F)\int\frac{d^3k}{(2\pi)^3}\,\frac{E_k}{2}.$$

For massless modes with $|\vec k|<\Lambda$:

$$\int_{|\vec k|<\Lambda}\frac{d^3k}{(2\pi)^3}\,\frac{k}{2}=\frac{4\pi}{2(2\pi)^3}\int_0^\Lambda k^3\,dk
=\frac{\Lambda^4}{16\pi^2},\qquad \rho_{\rm zp}=\frac{N_B-N_F}{16\pi^2}\,\Lambda^4 .$$

For massive modes the first correction is of order $m^2\Lambda^2$; it is not needed below, because the only masses
that change in the first breaking, those of the dark spinor, are already counted in the condensation energy (Section 5).

# 4. Counting the degrees of freedom

**Dark sector of this project, before the first breaking.** The gauge group's compact part
$\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N}$ has $3+1=4$ massless vector bosons with 2 polarizations each:
$N_B=8$. The dark spinor $\Upsilon_{\rm ds}$ is an isodoublet of two Dirac fields with 4 states each: $N_F=8$. Hence
$N_B-N_F=0$: **the $\Lambda^4$ term cancels exactly in the dark sector.** This cancellation is a coincidence of the
field content (it is not enforced by a symmetry), but it is exact.

**Standard Model.** Bosons: 8 gluons $\times 2$, $W^\pm$ and $Z$ $3\times3$, the photon 2, the Higgs 1: $N_B=28$.
Fermions: 6 quarks $\times$ 3 colors $\times$ 4, 3 charged leptons $\times$ 4, 3 left-handed neutrinos $\times$ 2:
$N_F=90$. Hence $N_B-N_F=-62$.

# 5. The condensation energy

The first breaking (stage I) of this project is driven by the potential Vds of the dark spinor. Its mean-field
effective potential, as a function of the scalar and pseudoscalar condensates $\sigma$ and $\pi$, is

$$V(\sigma,\pi)=\frac{\sigma^2}{4G_S}+\frac{\pi^2}{4G_P}-2N_{\rm I}\big[I(M)-I(0)\big],\qquad
I(M)=\frac{1}{2\pi^2}\int_0^\Lambda k^2\sqrt{k^2+M^2}\,dk,\qquad M^2=\sigma^2+\pi^2,$$

with $N_{\rm I}=2$ isospin components and the couplings $G_S$, $G_P$ of the scalar and pseudoscalar four-fermion
terms. The term $-2N_{\rm I}I(M)$ is exactly the fermionic zero-point energy of Section 3 for the dark spinor of mass $M$
(4 states per Dirac field, $-\tfrac12E_k$ each), and $-2N_{\rm I}I(0)$ is the same for $M=0$. So $V$ measures the
energy of the broken vacuum **relative to the symmetric vacuum**, whose zero-point energy was counted in Section 4.
For $G_P=1.2\,\pi^2/(N_{\rm I}\Lambda^2)$ and $G_S=0.8\,\pi^2/(N_{\rm I}\Lambda^2)$, the benchmark of this project, the
minimum lies at $M_0=0.3656043945\,\Lambda$ and

$$V_{\min}=-4.581435e-4\ \Lambda^4<0:$$

the condensation lowers the energy of the vacuum.

The second breaking (stage II, the spin-zero superfluid) lowers the energy of a gas of dark spinors at a nonzero
density, by $\Omega_0=-2.409218e-4\,\Lambda^4$ at the chemical potential
$\mu=0.60\,\Lambda$. That gas also carries a positive energy density of its own (its rest
mass and kinetic energy), so this term belongs to the matter content of the universe, not to the vacuum, and it is not
added to the vacuum energy here.

# 6. The estimate

With one cutoff $\Lambda$ for all fields, the vacuum energy density is $\rho_{\rm vac}=c\,\Lambda^4$ with

$$c=\frac{N_B-N_F}{16\pi^2}+V_{\min}.$$

* **Dark sector alone:** $c_{\rm dark}=-4.5814e-4$. Setting $|c_{\rm dark}|\Lambda^4=\rho_\Lambda$
  requires $\Lambda_*=(\rho_\Lambda/|c|)^{1/4}=15.313\ \mathrm{meV}$.
* **Dark sector with the Standard Model:** $c_{\rm all}=-3.9308e-1$, which requires
  $\Lambda_*=2.829\ \mathrm{meV}$.
* **A cutoff at the Planck mass** $M_{\rm Pl}=\sqrt{\hbar c^5/G}$ overshoots $\rho_\Lambda$ by a factor
  $10^{122.5}$: the well-known cosmological-constant problem [2].

![The magnitude of the vacuum energy density $|c|\Lambda^4$ against the cutoff $\Lambda$, for the dark sector alone (lower line) and with the Standard Model (upper line), and the observed $\rho_\Lambda$ (dashed). The dots mark the cutoffs $\Lambda_*$.](../figures/lambda_cutoff.pdf){width=80%}

# 7. What the estimate shows, and what it does not

1. **The size.** In the dark sector the large $\Lambda^4$ zero-point term cancels, and what remains is the
   condensation energy, smaller by the factor $|V_{\min}|\cdot16\pi^2\approx0.07$ than one degree of freedom's
   zero-point energy. The observed magnitude then needs a dark-sector cutoff of about
   15.313 meV, a scale close to the observed scale
   2.2404 meV. This is a statement about magnitude only: the cutoff is not
   computed by this project, it is chosen to match.
2. **The sign is wrong.** Both estimates are negative: a condensation lowers the energy, and fermions dominate the
   zero-point energy of the Standard Model. The observed $\rho_\Lambda$ is positive. Taken at face value, the
   estimate describes an anti-de Sitter vacuum, not the accelerating universe. A positive result needs a positive
   bare constant $\Lambda_{\rm cc}$ in Einstein's equations, or a mechanism not contained here.
3. **The Standard Model does not cancel.** With the Standard Model, $N_B-N_F=-62$, and no cutoff near the scales where
   the Standard Model has been tested (hundreds of GeV) gives a small result. Supersymmetry or another cancellation
   would be needed; this project supplies none.
4. **Not yet included.** The masses that the first breaking gives to the vector bosons $W^1$, $W^2$ change their
   zero-point energy at order $m_W^2\Lambda^2$; these masses are not yet computed self-consistently in this project, and
   their term is not included. A cutoff regularization is not Lorentz invariant; dimensional regularization removes the
   $\Lambda^4$ term altogether and leaves terms of order $m^4\ln m$, a different estimate that is not computed here.

**Conclusion.** The condensation of the dark spinor gives a vacuum energy density whose magnitude matches the
observed one for a cutoff of order 10 meV, but its sign is opposite to the observed one. The project therefore does
not, at this stage, explain the dark energy by the condensation; it explains at most why the dark sector, by its exact
boson-fermion balance, does not add a large zero-point term.

# 8. Programs and reports

* **Rust** (`qg_lambda`): computes the per-mode integral by Simpson's rule, the counting, $\rho_\Lambda$ from
  $H_0$ and $\Omega_\Lambda$ in SI units, $c$, $\Lambda_*$, the Planck mismatch, and the sign; it reads $V_{\min}$ from the
  values of the first breaking and writes the values used above.
* **Python** (`check_lambda.py`): the per-mode integral with exact rational numbers, the counting field by field, and
  $\rho_\Lambda$ by another route (the critical density in particle-data units, $1.05375\times10^{-5}h^2\,\mathrm{GeV\,cm^{-3}}$).
* **Wolfram Language** (`check_lambda.wls`): the integral symbolically, $\rho_\Lambda$ and $M_{\rm Pl}$ with the built-in
  physical constants and unit conversion, and the figure.

```text
qg_lambda: QFT zero-point energy plus condensation energy versus the observed cosmological constant
L01 zero-point energy density per massless degree of freedom = Lambda^4/(16 pi^2): PASS (6.332573977646e-3)
L02 dark sector: N_B = N_F = 8, the Lambda^4 term cancels; Standard Model: N_B - N_F = -62: PASS (dark 8 - 8, Standard Model 28 - 90)
L03 observed dark-energy density rho_Lambda (Planck 2018 H0, Omega_Lambda): PASS (rho_Lambda = 2.5193e-11 eV^4 = (2.2404 meV)^4)
L04 cutoffs that reproduce |rho_Lambda|: PASS (dark sector alone: c = -4.5814e-4, Lambda* = 15.313 meV; with the Standard Model: c = -3.9308e-1, Lambda* = 2.829 meV; Planck cutoff overshoots by 10^122.5)
L05 sign: both estimates are negative (an anti-de Sitter vacuum), opposite to the observed positive dark energy: PASS (c_dark = -4.5814e-4, c_all = -3.9308e-1)
verdict: 5 of 5 checks pass: ALL PASS
```

```text
check_lambda: independent check of qg_lambda (zero-point plus condensation energy versus the observed cosmological constant)
P01 zero-point energy density per massless degree of freedom is Lambda^4/(16 pi^2), exact: PASS (coefficient of Lambda^4/pi^2 = 1/16)
P02 counting: dark sector N_B - N_F = 0, Standard Model N_B - N_F = -62: PASS (dark 8 - 8, Standard Model 28 - 90)
P03 observed rho_Lambda agrees with the Rust value: PASS (rho_Lambda = 2.5195e-11 eV^4 = (2.2404 meV)^4; Rust 2.5193e-11)
P04 c_dark, c_all and the cutoffs Lambda* agree with the Rust values: PASS (c_dark = -4.5814e-04, c_all = -3.9308e-01, Lambda*_dark = 15.314 meV, Lambda*_all = 2.829 meV)
P05 Planck-cutoff mismatch and sign (negative: anti-de Sitter): PASS (log10 mismatch = 122.54, Rust 122.5)
verdict: 5 of 5 checks pass: ALL PASS
```

```text
check_lambda.wls: zero-point plus condensation energy versus the observed cosmological constant (15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026))
W01 zero-point energy density per massless degree of freedom: PASS (lam^4/(16*Pi^2))
W02 observed rho_Lambda in eV^4: PASS (rho_Lambda = 2.519273790210543e-11 eV^4, Rust 2.5193e-11)
W03 c and Lambda*: PASS (c_dark = -0.0004581435, c_all = -0.3930777301140589, Lambda*_dark = 15.3133 meV, Lambda*_all = 2.82943 meV)
W04 Planck-cutoff mismatch: PASS (log10 = 122.54, Rust 122.5)
W05 figure written: PASS (lambda_cutoff)
verdict: 5 of 5 checks pass: ALL PASS
```

# Symbols

| Symbol | Meaning |
|---|---|
| $\Lambda_{\rm cc}$, $\Lambda_{\rm eff}$ | bare and effective cosmological constant |
| $\rho_\Lambda$, $\rho_{\rm vac}$, $\rho_{\rm zp}$, $\rho_c$ | observed dark-energy density, vacuum energy density, zero-point energy density, critical density |
| $g_{\mu\nu}$, $R_{\mu\nu}$, $R$, $T_{\mu\nu}$, $G$ | metric, Ricci tensor and scalar, energy-momentum tensor, Newton's constant |
| $H_0$, $h$, $\Omega_\Lambda$ | Hubble constant, $H_0/(100\,\mathrm{km\,s^{-1}\,Mpc^{-1}})$, dark-energy share |
| $\Lambda$, $\Lambda_*$, $M_{\rm Pl}$ | momentum cutoff, cutoff that reproduces $\rho_\Lambda$, Planck mass |
| $N_B$, $N_F$, $E_k$, $k$, $m$ | numbers of bosonic and fermionic degrees of freedom, mode energy, momentum, mass |
| $c$, $c_{\rm dark}$, $c_{\rm all}$ | vacuum energy density in units of $\Lambda^4$; dark sector alone; with the Standard Model |
| $V(\sigma,\pi)$, $V_{\min}$, $I(M)$, $\sigma$, $\pi$, $M$, $M_0$ | effective potential of the first breaking, its minimum, its integral, condensates, dark-spinor mass, its value at the minimum |
| $G_S$, $G_P$, $N_{\rm I}$ | scalar and pseudoscalar couplings, number of isospin components |
| $\Omega_0$, $\mu$ | condensation energy of the superfluid, chemical potential |
| $\Upsilon_{\rm ds}$, $W^1$, $W^2$, $m_W$ | dark spinor, the vector bosons made massive by the first breaking, their mass |

# References

[1] Planck Collaboration, N. Aghanim et al., "Planck 2018 results. VI. Cosmological parameters", Astron. Astrophys.
641, A6 (2020).

[2] S. Weinberg, "The cosmological constant problem", Rev. Mod. Phys. 61, 1 (1989).

[3] Ya. B. Zel'dovich, "The cosmological constant and the theory of elementary particles", Sov. Phys. Usp. 11, 381
(1968).
