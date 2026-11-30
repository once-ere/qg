---
title: "The spin-zero superfluid of dark spinors: the Hubbard-Stratonovich, Cornwall-Jackiw-Tomboulis and Kohn-Sham methods"
subtitle: "Supplementary document S4 of PROJECT QuantumGravity (repository qg), part 1: pairing, ground state, excitations, gap"
author: "PROJECT QuantumGravity"
date: "29 November 2026"
---

# 0. What this document does

The dark spinor is a fermion. Fermions cannot occupy one quantum state together, but **pairs** of fermions with total
spin zero behave as bosons and can. When an attraction binds fermions into such pairs and the pairs occupy one state
in macroscopic number, the result is a **superfluid** (for charged fermions, a superconductor). This process is called
**Fermi-Dirac condensation** here; the pairs are called **Cooper pairs**, after L. N. Cooper, who showed in 1956 that
any attraction, however weak, binds two fermions above a filled Fermi sea.

This document computes the superfluid of dark spinors in three ways and shows that they agree:

* the **Hubbard-Stratonovich (HS)** method, which replaces the four-fermion interaction by a boson field (the "pair
  field") and integrates the fermions out;
* the method of **Cornwall, Jackiw and Tomboulis (CJT)** for composite operators, which computes the energy as a
  functional of the full fermion propagator, including its "anomalous" part that describes pairs;
* the **Kohn-Sham (KS)** method of density-functional theory for superconductors, which computes the energy as a
  functional of the density of pairs (the "anomalous density") through an auxiliary system of non-interacting
  quasiparticles.

It gives the ground state, the first excited state and the gap, the role of the zeugon in the pairing, and the three
effective potentials. The effective Lagrangians with their kinetic parts, the second breaking with the masses of the
vectors, and the evolution of the superfluid are the subject of part 2 of this document.

# 1. Notation and the model

* M31, $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$, $\hbar=c=1$. Dirac matrices in the chiral basis, $\gamma^\mu=
  \begin{pmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{pmatrix}$, $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$, charge
  conjugation $C=i\gamma^2\gamma^0$; Pauli matrices $\sigma_a$ act also on the isospin index.
* **The dark spinor** $\Upsilon_{\rm ds}$: an isodoublet ($\mathrm u$, $\mathrm d$) of Dirac fields whose components are
  complex Grassmann operators. In the vacuum of the first breaking (by the potential Vds) the dark spinor is
  $\Upsilon_{\rm ds}=e^{-i\pi\gamma_5/4}\chi$, where $\chi$ is a Dirac isodoublet with an ordinary mass $M$ (the mass that
  the first breaking generates; its value here is the one computed there, $M$=0.3656043945 in units
  of the cutoff $\Lambda$). This document works with $\chi$.
* **Gauge group** $G=\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N}\times\mathrm{SU}(2,2)$; after the first breaking
  the part relevant here is $\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N}\times\mathrm{SO}(1,1)_D$ and the Lorentz group.
  $T_a=\tfrac12\sigma_a$ are the isospin generators; $T_3=\pm\tfrac12$ for $\mathrm u$, $\mathrm d$. The **zeugon** is
  the gauge boson $W^3_\mu$ of $T_3$.
* **Finite density.** A gas of dark spinors with chemical potential $\mu>M$ (the energy needed to add one dark spinor)
  fills all states with $\varepsilon_k=\sqrt{k^2+M^2}<\mu$, i.e. momenta below the **Fermi momentum**
  $k_F=\sqrt{\mu^2-M^2}$=0.4757451279 (density $n=4k_F^3/(3\pi^2)$=1.454662e-2
  for two spin and two isospin states). Here $\mu$=0.60.
* **The pair channel.** The pair $\Phi=\chi^{\rm T}K\chi$, $K=(C\gamma_5)\otimes(i\sigma_2\sigma_3)$: total spin zero
  (Lorentz scalar), no orbital motion (s wave), one $\mathrm u$ and one $\mathrm d$ ($T_3=0$; an isospin triplet, as
  every spin-zero pair of identical fermions must be). In the original fields it is $\Upsilon^{\rm T}(C\otimes
  i\sigma_2\sigma_3)\Upsilon$, up to a factor $i$.
* **The attraction.** The Hamiltonian density in the pair channel is $\mathcal H=\chi^\dagger h\chi-G|\Phi|^2$ with
  $h(\vec k)=\vec\alpha\cdot\vec k+\beta M-\mu$ ($\alpha_i=\gamma^0\gamma^i$, $\beta=\gamma^0$) and $G=G_D+G_Z$: $G_D$
  from the pair term of Vds, $G_Z$ from the exchange of the zeugon (Section 6). Units: $\Lambda=1$; the sum over momenta
  is $\sum_k\equiv\frac1{2\pi^2}\int_0^\Lambda k^2dk$.

# 2. Nambu-Gorkov form and the quasiparticles

Collect $\chi_{\vec k}$ and $\chi^*_{-\vec k}$ into one 16-component column (the Nambu-Gorkov spinor). With a constant
pair field $\Delta$ (real, without loss of generality) the mean-field Hamiltonian is
$$H_{\rm BdG}(\vec k)=\begin{pmatrix}h(\vec k)&2\Delta K^\dagger\\2\Delta K&-h(-\vec k)^{\rm T}\end{pmatrix},$$
the Bogoliubov-de Gennes (BdG) matrix. Its eigenvalues are $\pm E_-(k)$ and $\pm E_+(k)$, each four times, with
$$E_\mp(k)=\sqrt{(\varepsilon_k\mp\mu)^2+4\Delta^2}.$$
($E_-$ belongs to particles near the Fermi surface, $E_+$ to antiparticles.) The programs verify this spectrum by
explicit diagonalization (Rust), by measuring the null spaces of $H_{\rm BdG}-E$ without diagonalization (Python), and
with the exact eigenvalue routine of the Wolfram Language. A **quasiparticle** is an excitation of the paired state:
a superposition of a particle and a hole (a missing particle), with energy $E_-(k)$ or $E_+(k)$.

# 3. Method 1: Hubbard-Stratonovich

The identity $-G|\Phi|^2=\frac{|\Delta|^2}{G}+\Delta^*\Phi+\Delta\Phi^\dagger$ at the stationary value
$\Delta=-G\Phi$ (a completed square) replaces the quartic term by the pair field $\Delta$. Integrating out the dark
spinor at fixed constant $\Delta$ gives the energy density of the ground state, measured from the unpaired gas:
$$\Omega_{\rm HS}(\Delta)=\frac{\Delta^2}{G}+E_g(\Delta),\qquad E_g(\Delta)=-2\sum_k\Big[(E_--|\varepsilon_k-\mu|)
+(E_+-(\varepsilon_k+\mu))\Big]$$
(the factor $-2=-\tfrac12\cdot4$: half the sum of the positive BdG eigenvalues, four of each kind). Its minimum gives
the **gap equation**
$$\frac1G=4\sum_k\Big(\frac1{E_-(k)}+\frac1{E_+(k)}\Big).$$

# 4. Method 2: Cornwall-Jackiw-Tomboulis

CJT write the effective action as a functional of the full propagator $S$; at two loops, for a contact interaction,
the interaction energy is the product of two "anomalous" propagators, i.e. $-G|F|^2$ with the anomalous density
$F=\langle\Phi\rangle$. Evaluated with the propagator of a paired trial state with trial gap $\Delta_t$, the CJT energy
density is
$$\Gamma_{\rm CJT}(\Delta_t)=E_g(\Delta_t)-2\Delta_tF(\Delta_t)-G\,F(\Delta_t)^2,\qquad
F(\Delta)=\tfrac12\frac{dE_g}{d\Delta}=-4\Delta\sum_k\Big(\frac1{E_-}+\frac1{E_+}\Big).$$
(The first two terms are the kinetic energy of the trial state: its total mean-field energy minus the pair term.)
**Identity:** $\Omega_{\rm HS}(\Delta)-\Gamma_{\rm CJT}(\Delta)=(\Delta+GF)^2/G\ge0$. The two functions are therefore
different away from the minimum, but $\Gamma_{\rm CJT}$ is stationary exactly where $\Delta=-GF(\Delta)$, which is the
gap equation, and there the two values coincide. The programs verify the identity, the stationarity, and the equality
of the values.

# 5. Method 3: Kohn-Sham

In density-functional theory for superconductors (Oliveira, Gross and Kohn, 1988) the energy is a functional of the
density and of the anomalous density $F$. It is written as $E_{\rm KS}[F]=T_s[F]+E_{\rm xc}[F]$, where $T_s$ is the
energy of a system of non-interacting quasiparticles (the Kohn-Sham system) that has the same $F$, produced by a pair
potential $\Delta_s$ (a Legendre transform: $dT_s/dF=-2\Delta_s$), and $E_{\rm xc}$ contains the interaction. For the
contact attraction, $E_{\rm xc}=-G F^2$; we add a correction $\lambda F^4$, the freedom to change the Kohn-Sham
potential that the task allows. The Kohn-Sham equation (stationarity) is
$$\Delta_s=-G F+2\lambda F^3 .$$
For $\lambda=0$ the KS functional is identical to the CJT one and gives the same gap; for $\lambda$=200
the KS gap parameter is $\Delta_s$=0.07834448, smaller than the HS value: the
quartic correction weakens the pairing, as the figure shows.

# 6. The zeugon in the pairing

The exchange of a vector boson of mass $m_V$ between two dark spinors with charges $q_1,q_2$ gives the potential
$g^2q_1q_2e^{-m_Vr}/(4\pi r)$; averaged over the directions on the Fermi surface (the s-wave part that acts in the
pair channel) it gives a contact strength $-g^2q_1q_2\,\frac{1}{8k_F^2}\ln\big(1+4k_F^2/m_V^2\big)$ (positive means
attractive). For the $\mathrm{u}$-$\mathrm{d}$ pair:

* the zeugon ($T_3$: $q_1q_2=-\tfrac14$) attracts, $G_Z$=0.623624 (with $g_{\rm I}$=1
  and a screening mass $m_D$=0.1 that the medium gives to the static zeugon field);
* $W^1$, $W^2$ ($q_1q_2=+\tfrac14$ each) repel, $G_W$=-0.663642 (mass $m_W$=0.3);
* the fermion-number boson ($q_1q_2=+1$) repels, $G_B$=-0.119455.

**The zeugon is the only gauge boson that attracts the two dark spinors of the pair.** In this benchmark the pair
strength is $G=G_D+G_Z$=3.623624 with $G_D$=3.0000 from Vds:
the zeugon supplies about one sixth of the attraction, and the repulsion of the other vectors, with the masses
chosen, nearly cancels it. Whether the zeugon alone could bind the pairs depends on the masses of the other vectors,
which part 2 computes from the second breaking; with the numbers here, **the pairing is driven by Vds, and the zeugon
helps but does not dominate.** The values of $g_{\rm I}$, $m_D$, $m_W$ are model inputs, stated as such.

# 7. Results: ground state, first excited state, gap

All three methods give the same ground state:

* trial-gap parameter at the minimum $\Delta_0$=0.09053289; the **gap** (the smallest
  energy needed to create a quasiparticle) is $2\Delta_0$=0.18106578;
* **ground state**: the paired state, with energy density $\Omega_0$=-4.826847e-4 below the
  unpaired gas (units $\Lambda^4$): condensation lowers the energy;
* **first excited state**: one quasiparticle at the Fermi momentum, with energy $E_-(k_F)=2\Delta_0$ above the ground
  state (the programs find the minimum of $E_-$ at $k_F$); for a state with fixed number of dark spinors, quasiparticles
  are created in pairs, and the lowest excitation of the pair number is $2\times2\Delta_0$;
* **Cooper instability**: for $\mu>M$ the gap equation has a solution for any attraction, however weak (the sum over
  momenta diverges logarithmically at $\Delta\to0$ near $k_F$); in the vacuum ($\mu=0$) the same weak attraction gives
  no pairs. The programs show both.

![The three effective potentials as functions of the trial gap: HS (solid), CJT and KS without correction (dashed, identical), KS with the quartic correction (dotted). They share the minimum.](../figures/superfluid_potentials.pdf){width=80%}

![The quasiparticle energy $E_-(k)$ of the paired state (solid) and the excitation energy $|\varepsilon_k-\mu|$ of the unpaired gas (dashed); the gap opens at the Fermi momentum (vertical line).](../figures/superfluid_spectrum.pdf){width=80%}

![The gap $2\Delta_0$ as a function of the pair coupling $G$.](../figures/superfluid_gap.pdf){width=80%}

**Spontaneous symmetry breaking.** As a function of the complex pair field $\Delta$, $\Omega_{\rm HS}$ depends only on
$|\Delta|$ and has its minimum on the circle $|\Delta|=\Delta_0$: a "Mexican hat". Choosing one point of the circle
breaks the symmetries under which $\Phi$ changes: fermion number $N$ (the pair has $N=2$), the isospin rotations
$T_1$, $T_2$ (which turn the isovector of the pair), and the dilation $D$; $T_3$ is unbroken because the pair has
$T_3=0$. The consequences (Goldstone modes, the masses of the corresponding vectors, the massless zeugon) are worked
out in part 2.

# 8. What is approximate, and what is not established

The three methods are used at the mean-field level (two loops in CJT, the exchange-pairing functional in KS): fluctuations
of the pair field are neglected. For the contact model at this level CJT and KS coincide; they would differ with a
better exchange-correlation functional or with the momentum dependence of the zeugon exchange. Not established here:
the kinetic terms of the effective Lagrangians, the second Higgs mechanism, the evolution in time (part 2); the values
of $\mu$, $\Lambda$ and the couplings that cosmology would require.

# 9. Programs and their reports

* **Rust** `code/rust/qg_superfluid`: from `code/rust`, `cargo run --release -p qg_superfluid --
  ../../reports/superfluid_rust.txt ../../data/superfluid.tsv` (reads $M$ from `data/vds.tsv`; writes the curves of the
  figures).
* **Python** `code/python/check_superfluid.py` (null spaces instead of diagonalization; Gauss-Legendre quadrature;
  Newton's method): `python3 code/python/check_superfluid.py reports/superfluid_python.txt`.
* **Wolfram Language** `code/wolfram/check_superfluid.wls` (NIntegrate, FindRoot, Eigenvalues; the three figures):
  `wolframscript -file code/wolfram/check_superfluid.wls`.

```text
qg_superfluid: stage II, the spin-zero superfluid by HS, CJT and KS
S01 BdG spectrum: 4 x E_- and 4 x E_+ with E = sqrt((eps -+ mu)^2 + 4 Delta^2): PASS (largest deviation 5.55e-15)
S02 anomalous density F = (1/2) dE_g/dDelta = -4 Delta sum(1/E_- + 1/E_+): PASS (finite difference -2.1441986301e-2, closed form -2.1441986329e-2)
S08 zeugon exchange attracts (G_Z > 0); W1, W2 and B exchanges repel: PASS (G_Z = 0.62362, G_W = -0.66364, G_B = -0.11946 (g_I = 1, m_D = 0.1, m_W = 0.3, g_N = 0.3, m_B = 0.3))
S03 HS: the gap equation has a root; Omega_HS < 0 there and is a minimum: PASS (Delta0 = 0.09053289, gap Delta_g = 2 Delta0 = 0.18106578, Omega_HS = -4.826847e-4, curvature 0.2353)
S04 CJT: Gamma_CJT <= Omega_HS, equal and stationary at Delta0: PASS (|Gamma - Omega| at Delta0 = 0.00e0, slope -1.17e-9)
S05 KS: with lambda = 0 the functional equals CJT and the KS gap equals the HS gap; lambda > 0 lowers it: PASS (Delta_s(lambda=0) = 0.09053289, Delta_s(lambda=200) = 0.07834448)
S06 first excited state: the lowest quasiparticle energy is Delta_g at k = k_F: PASS (E_min = 0.1810657808, at k = 0.475745, k_F = 0.475745)
S07 mu > M: a gap exists even for weak attraction (Cooper); vacuum (mu = 0): none for the same G: PASS (Delta(G = 0.5, mu = 0.6) = 1.638e-7; vacuum root: None)
S09 Z_t = sum_k(1/E_-^3 + 1/E_+^3) equals -(d^2 Omega/d mu^2)/(8 Delta0^2): PASS (closed form 0.897143, finite difference 0.897143)
S10 Z_s from the twisted condensate: positive (the uniform state is stable) and consistent at two twists: PASS (Z_s(q=0.01) = 0.321011, Z_s(q=0.02) = 0.320857, extrapolated 0.321062)
S11 phase-mode speed sqrt(Z_s/Z_t) is below 1 (causal); the weak-coupling value v_F/sqrt(3) is printed for reference only (this benchmark is not weakly coupled): PASS (v_s = 0.598224, v_F/sqrt(3) = 0.457786)
S12 pair contributions to the masses: W1 = W2 (adds to the stage-I mass) and B (second Higgs mechanism), zeugon massless; amplitude mode: PASS (m_W1 = m_W2 = 0.072546, m_B = 0.043528, m_zeugon = 0, omega_A = 0.362129 (2.000 x the gap))
verdict: 12 of 12 checks pass: ALL PASS
```

```text
check_superfluid.py: independent check of qg_superfluid
P01 H_BdG - E has a 4-dimensional null space for E = E_- and E = E_+ (no diagonalization): PASS (null-space dimensions [4, 4, 4, 4, 4, 4, 4, 4])
P02 gap equation (Newton, Gauss-Legendre) agrees with Rust: PASS (Delta0 = 0.09053288 (Rust 0.09053289), Omega = -4.826846e-04 (Rust -4.826847e-04))
P03 Omega_HS - Gamma_CJT = (Delta + G F)^2 / G: PASS (five values of Delta)
P04 lowest quasiparticle energy 2 Delta0 at k_F = sqrt(mu^2 - M^2): PASS (k_F = 0.47574513, gap = 0.18106576)
P05 KS gap with the quartic correction lambda agrees with Rust: PASS (Delta_s = 0.07834447 (Rust 0.07834448))
verdict: 5 of 5 checks pass: ALL PASS
```

```text
check_superfluid.wls: the superfluid by HS, CJT and KS (15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026))
X01 gap equation (NIntegrate, FindRoot): PASS (Delta0 = 0.09053288236)
X02 HS potential at the gap: PASS (Omega = -0.0004826846254521503)
X03 CJT equals HS at the gap and lies below elsewhere: PASS (five points)
X04 Nambu-Gorkov eigenvalues +-E_-, +-E_+ (four times each): PASS (largest deviation 1.1102230246251565e-15)
X05 figures written: PASS (three figures)
verdict: 5 of 5 checks pass: ALL PASS
```

# 10. Symbols used in this document

| symbol | meaning |
|:--|:----------|
| $\eta_{\mu\nu}$, $\gamma^\mu$, $\gamma_5$, $C$, $\sigma_a$, $\sigma^\mu$, $\bar\sigma^\mu$ | metric; Dirac, chirality, charge-conjugation and Pauli matrices |
| $\Upsilon_{\rm ds}$, $\Upsilon$, $\chi$ | the dark spinor; the same in the variables of ordinary mass |
| $M$, $\mu$, $\varepsilon_k$, $k$, $k_F$, $n$ | mass, chemical potential, single-particle energy, momentum, Fermi momentum, density |
| $G$ (group), $T_a$, $N$, $D$, $W^3_\mu$ | gauge group, isospin generators, fermion number, dilation, the zeugon |
| $\Phi$, $K$ | pair operator and its matrix $(C\gamma_5)\otimes(i\sigma_2\sigma_3)$ |
| $\mathcal H$, $h(\vec k)$, $\alpha_i$, $\beta$ | Hamiltonian density, single-particle Hamiltonian, Dirac's matrices |
| $G$ (coupling), $G_D$, $G_Z$, $G_W$, $G_B$ | pair coupling; from Vds; from the zeugon, from $W^{1,2}$, from the fermion-number boson |
| $\Lambda$, $\sum_k$ | momentum cutoff; sum over momenta |
| $H_{\rm BdG}$, $E_\mp(k)$ | Nambu-Gorkov matrix; quasiparticle energies |
| $\Delta$, $\Delta_t$, $\Delta_0$, $\Delta_s$ | pair field; trial gap; its value at the minimum; KS pair potential |
| $\Omega_{\rm HS}$, $E_g$, $\Gamma_{\rm CJT}$, $E_{\rm KS}$, $T_s$, $E_{\rm xc}$ | HS potential, ground-state term, CJT functional, KS functional and its parts |
| $F$ | anomalous density $\langle\Phi\rangle$ |
| $\lambda$ | quartic correction of the KS exchange-correlation functional |
| $\Omega_0$ | energy density of the ground state relative to the unpaired gas |
| $g$, $g_{\rm I}$, $q_1$, $q_2$, $m_V$, $m_D$, $m_W$, $r$ | gauge coupling, charges, vector mass, screening mass, mass of $W^{1,2}$, distance |

# References

[1] L. N. Cooper, "Bound electron pairs in a degenerate Fermi gas", Phys. Rev. 104, 1189 (1956).

[2] J. Bardeen, L. N. Cooper and J. R. Schrieffer, "Theory of superconductivity", Phys. Rev. 108, 1175 (1957).

[3] J. M. Cornwall, R. Jackiw and E. Tomboulis, "Effective action for composite operators", Phys. Rev. D 10, 2428 (1974).

[4] J. Hubbard, Phys. Rev. Lett. 3, 77 (1959); R. L. Stratonovich, Sov. Phys. Dokl. 2, 416 (1957).

[5] L. N. Oliveira, E. K. U. Gross and W. Kohn, "Density-functional theory for superconductors", Phys. Rev. Lett. 60,
2430 (1988).

[6] M. G. Alford, A. Schmitt, K. Rajagopal and T. Schaefer, "Color superconductivity in dense quark matter", Rev. Mod.
Phys. 80, 1455 (2008) (the relativistic pairing of Dirac fermions with the matrix $C\gamma_5$).
