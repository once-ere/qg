---
title: "The spin-zero superfluid of dark spinors: the Hubbard-Stratonovich, Cornwall-Jackiw-Tomboulis and Kohn-Sham methods"
subtitle: "Supplementary document S4 of PROJECT QuantumGravity (repository qg): pairing, ground state, excitations, gap, effective Lagrangians, second breaking"
author: "PROJECT QuantumGravity"
date: "30 November 2026"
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
effective potentials, and the effective Lagrangians with their kinetic and potential parts, the second breaking and
the masses it gives to the vectors (Section 8). The evolution of the superfluid in time is not yet computed.

# 1. Notation and the model

* M31, $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$, $\hbar=c=1$. Dirac matrices in the chiral basis, $\gamma^\mu=
  \begin{pmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{pmatrix}$, $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$, charge
  conjugation $C=i\gamma^2\gamma^0$; Pauli matrices $\sigma_a$ act also on the isospin index.
* **The dark spinor** $\Upsilon_{\rm ds}$: an isodoublet ($\mathrm u$, $\mathrm d$) of Dirac fields whose components are
  complex Grassmann operators. In the vacuum of the first breaking (by the potential Vds) the dark spinor is
  $\Upsilon_{\rm ds}=e^{-i\pi\gamma_5/4}\chi$, where $\chi$ is a Dirac isodoublet with an ordinary mass $M$ (the mass that
  the first breaking generates; its value here is the one computed there, $M$={{value: data/superfluid.tsv : M}} in units
  of the cutoff $\Lambda$). This document works with $\chi$.
* **Gauge group** $G=\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N}\times\mathrm{SU}(2,2)$; after the first breaking
  the part relevant here is $\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N}\times\mathrm{SO}(1,1)_D$ and the Lorentz group.
  $T_a=\tfrac12\sigma_a$ are the isospin generators; $T_3=\pm\tfrac12$ for $\mathrm u$, $\mathrm d$. The **zeugon** is
  the gauge boson $W^3_\mu$ of $T_3$.
* **Finite density.** A gas of dark spinors with chemical potential $\mu>M$ (the energy needed to add one dark spinor)
  fills all states with $\varepsilon_k=\sqrt{k^2+M^2}<\mu$, i.e. momenta below the **Fermi momentum**
  $k_F=\sqrt{\mu^2-M^2}$={{value: data/superfluid.tsv : kF}} (density $n=4k_F^3/(3\pi^2)$={{value: data/superfluid.tsv : density}}
  for two spin and two isospin states). Here $\mu$={{value: data/superfluid.tsv : mu}}.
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
For $\lambda=0$ the KS functional is identical to the CJT one and gives the same gap; for $\lambda$={{value: data/superfluid.tsv : lambda_KS}}
the KS gap parameter is $\Delta_s$={{value: data/superfluid.tsv : Delta_KS_lambda}}, smaller than the HS value: the
quartic correction weakens the pairing, as the figure shows.

# 6. The zeugon in the pairing

**From a potential to a contact strength.** The exchange of a vector boson of mass $m_V$ between two dark spinors with
charges $q_1,q_2$ gives the static potential $g^2q_1q_2e^{-m_Vr}/(4\pi r)$, whose Fourier transform is
$V(q)=g^2q_1q_2/(q^2+m_V^2)$. In the s-wave pair channel it acts with the BCS strength $\lambda=-\langle V\rangle$, the average
over the Fermi surface, $\langle 1/(q^2+m_V^2)\rangle=\ln(1+4k_F^2/m_V^2)/(4k_F^2)$ (two points of the Fermi surface at angle
$\theta$ are separated by $q^2=2k_F^2(1-\cos\theta)$). The potential $\Omega_{\rm HS}=\Delta_g^2/(4G)-2\sum_k(E-\xi)+\dots$
(with $\Delta_g=2\Delta$) is that of two standard BCS channels ($\mathrm u\!\uparrow\mathrm d\!\downarrow$ and
$\mathrm u\!\downarrow\mathrm d\!\uparrow$), $2[\Delta_g^2/\lambda-\sum_k(E-\xi)]$, when $\lambda=8G$. Hence the contact
strength (positive means attractive)
$$G_V=-\frac{g^2q_1q_2}{32k_F^2}\ln\Big(1+\frac{4k_F^2}{m_V^2}\Big).$$
(An earlier version of this document had $1/(8k_F^2)$ in place of $1/(32k_F^2)$; the factor 4 is corrected here, and all
numbers below are computed with the corrected formula.)

**First estimate, with assumed masses.** For the $\mathrm{u}$-$\mathrm{d}$ pair:

* the zeugon ($T_3$: $q_1q_2=-\tfrac14$) attracts, $G_Z$={{value: data/superfluid.tsv : G_Z}} (with $g_{\rm I}$={{value: data/superfluid.tsv : g_I}}
  and an assumed screening mass $m_D$={{value: data/superfluid.tsv : m_D}});
* $W^1$, $W^2$ ($q_1q_2=+\tfrac14$ each) repel, $G_W$={{value: data/superfluid.tsv : G_W}} (assumed mass $m_W$={{value: data/superfluid.tsv : m_W_assumed}});
* the fermion-number boson ($q_1q_2=+1$) repels, $G_B$={{value: data/superfluid.tsv : G_B}}.

The benchmark of Section 7 uses $G=G_D+G_Z$={{value: data/superfluid.tsv : G}} with $G_D$={{value: data/superfluid.tsv : G_D}}
from Vds. **The zeugon is the only gauge boson that attracts the two dark spinors of the pair.**

**Second estimate, with computed masses.** The masses need not be assumed:

* the static zeugon field is screened by the Fermi sea (Debye screening): $m_D^2=g_{\rm I}^2\sum_f t_{3,f}^2\,dn_f/d\mu$ with
  $dn_f/d\mu=\mu k_F/\pi^2$ for each Dirac field, so $m_D^2=g_{\rm I}^2\mu k_F/(2\pi^2)$, $m_D$={{value: data/superfluid.tsv : m_D_derived}};
* $W^1$, $W^2$ have the mass of the first breaking (computed in the document on field theory) plus the pair contribution
  of the pair condensate (its Meissner effect, $m_{W,\rm pair}$={{value: data/superfluid.tsv : m_W_pair}}, from the stiffness of
  the condensate under a twist, computed by the same programs): $m_W^2=m_{W,\rm I}^2+m_{W,\rm pair}^2$, $m_W$={{value: data/superfluid.tsv : m_W_total}};
* the fermion-number boson ($g_N=0.3$, pair part $m_{B,\rm pair}$={{value: data/superfluid.tsv : m_B}}): $m_B^2=m_{B,\rm pair}^2+2g_N^2\mu k_F/\pi^2$, $m_B$={{value: data/superfluid.tsv : m_B_total}}.

**The axial coupling of $W^1$, $W^2$.** In the variables $\chi$ of ordinary mass, $W^1$ and $W^2$ couple to the **axial**
currents $\mp\bar\chi\gamma^\mu\gamma_5\tau_{2,1}\chi$, whose static part is the spin $\vec\Sigma$. For the spin-zero pair,
$\langle\Sigma_1^i\Sigma_2^j\rangle=-\delta^{ij}$, and the exchange of a massive vector (propagator
$(\delta_{ij}+k_ik_j/m^2)/(k^2+m^2)$) gives
$$V(k)=g_{\rm I}^2\,(t\cdot t)\,\frac{3+k^2/m_W^2}{k^2+m_W^2}=g_{\rm I}^2(t\cdot t)\frac{2}{k^2+m_W^2}+\frac{t\cdot t}{f_W^2},$$
with $m_W^2=g_{\rm I}^2f_W^2$: a Yukawa part **twice** as strong as for a vector coupling, and a **contact** part from the
longitudinal polarization, i.e. from the exchange of the absorbed Goldstone mode. With these:
$G_Z$={{value: data/superfluid.tsv : G_Z_c}}, $G_W$={{value: data/superfluid.tsv : G_W_c}}, $G_B$={{value: data/superfluid.tsv : G_B_c}};
the gauge bosons together give {{value: data/superfluid.tsv : G_gauge_net}}: **at this benchmark the net gauge exchange
repels**, and the pairing ($G_D$ plus the gauge share = {{value: data/superfluid.tsv : G_D_plus_gauge}}, still attractive)
is driven by Vds. The contact part, {{value: data/superfluid.tsv : G_contact}} in the same units, is **not** added: in this
model the absorbed Goldstone mode is itself the resummed four-fermion term of Vds, so adding its exchange would count
Vds twice. This is an open point, not a result.

**A window where the zeugon dominates.** At lower density the zeugon share grows, because its screening mass falls with
$k_F$ and the Fermi-surface average approaches $\ln(4k_F^2/m_D^2)/(32k_F^2)$, while the share of $W^1$, $W^2$ approaches
the constant $-1/(16f_W^2)$. With the stage-I mass of $W^1$, $W^2$ and the Debye screening of the fermion-number boson
alone (the pair contributions, which would reduce the repulsion, are left out, so the estimate is conservative), the net
gauge share attracts for $k_F<k_F^*$={{value: data/superfluid.tsv : kF_star}}$\,\Lambda$, i.e. $\mu<\mu^*$={{value: data/superfluid.tsv : mu_star}}$\,\Lambda$.
In that window the contact strength $G$ becomes large (of order ten and more), and the gap equation of the contact model
then has no solution below the cutoff: the Fermi-surface average, which assumes a gap much smaller than the Fermi
energy, fails there. The dilute limit must be treated with the full potential, beginning with two dark spinors alone.

**The bound pair in the vacuum.** Without a Fermi sea and without a pair condensate, nothing screens the zeugon or the
fermion-number boson: both are massless, and $W^1$, $W^2$ keep the mass of the first breaking. The static potential
between u and d in the spin-zero state is
$$V(r)=\frac{-g_{\rm I}^2/4+g_N^2}{4\pi r}+\frac{g_{\rm I}^2\,e^{-m_{W,\rm I}r}}{4\pi r},$$
a Coulomb attraction with strength $\alpha_{\rm net}=(g_{\rm I}^2/4-g_N^2)/(4\pi)$={{value: data/superfluid.tsv : alpha_net}}
(positive, i.e. attractive, when $g_N<g_{\rm I}/2$), plus the short-range repulsion of $W^1$, $W^2$ (range
$1/m_{W,\rm I}$={{value: data/superfluid.tsv : inv_m_W}}$\,\Lambda^{-1}$). With the reduced mass $M_0/2$ the Bohr radius is
$a_B=1/(\alpha_{\rm net}M_0/2)$={{value: data/superfluid.tsv : a_bohr}}$\,\Lambda^{-1}$, much larger than the range of the
repulsion. The radial Schroedinger equation $-u''/(2m_r)+V(r)u=Eu$ ($m_r=M_0/2$) has the ground state
$E$={{value: data/superfluid.tsv : E_bind}}$\,\Lambda$, close to the Coulomb value $-\alpha_{\rm net}^2m_r/2$={{value: data/superfluid.tsv : E_coul}}$\,\Lambda$;
the contact part of the $W$ exchange changes it by about +{{value: data/superfluid.tsv : E_contact_shift}}$\,\Lambda$ (first
order). **In the vacuum the zeugon binds two dark spinors into a spin-zero pair.** A dilute gas of such pairs is a gas of
bosons, whose Bose-Einstein condensate is the superfluid in the limit of low density; between this limit and the
benchmark density the pairing crosses over from tightly bound pairs, held by the zeugon, to Cooper pairs, held by Vds.
The properties of the dilute Bose gas of pairs (their scattering length and the speed of sound) are not yet computed.

# 7. Results: ground state, first excited state, gap

All three methods give the same ground state:

* trial-gap parameter at the minimum $\Delta_0$={{value: data/superfluid.tsv : Delta0}}; the **gap** (the smallest
  energy needed to create a quasiparticle) is $2\Delta_0$={{value: data/superfluid.tsv : gap}};
* **ground state**: the paired state, with energy density $\Omega_0$={{value: data/superfluid.tsv : Omega0}} below the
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
out in Section 8.

# 8. Effective Lagrangians and the second breaking

**Kinetic and potential parts.** For a pair field that varies slowly in space and time, $\Delta(t,\vec x)$, each method
gives an effective Lagrangian density of the same form,
$$\mathcal L_{\rm eff}=Z_t\,|\partial_t\Delta|^2-Z_s\,|\nabla\Delta|^2-V_{\rm eff}(|\Delta|),$$
with the **potential part** $V_{\rm eff}=\Omega_{\rm HS}$ (HS), $\Gamma_{\rm CJT}$ (CJT) or $E_{\rm KS}$ (KS), the three
functions of Sections 3 to 5, and the **kinetic part** given by two stiffness coefficients:

* $Z_t$: a uniform rotation of the phase in time, $\Delta\to\Delta e^{-2i\omega t}$, is the same as a shift of the
  chemical potential by $\omega$ (the pair has fermion number 2). Hence $Z_t\,4\omega^2\Delta^2=-\tfrac12\omega^2\,
  \partial_\mu^2\Omega$ at fixed $\Delta$, and with the energies of Section 2,
  $$Z_t=\sum_k\Big(\frac{1}{E_-^3}+\frac{1}{E_+^3}\Big)={{value: data/superfluid.tsv : Z_t}}\ \Lambda^{-2};$$
* $Z_s$: a phase that winds in space, $\Delta_0e^{2iqz}$, gives each pair the momentum $2q$; its energy, computed by
  diagonalizing the $16\times16$ Nambu-Gorkov matrix with the blocks $h(\vec k+q\hat z)$ and $-h(-\vec k+q\hat z)^{\rm T}$
  and subtracting the same twist without pairing (which costs nothing physically, but does with a sharp cutoff), is
  $Z_s\,4q^2\Delta_0^2$ for small $q$:
  $$Z_s={{value: data/superfluid.tsv : Z_s}}\ \Lambda^{-2}.$$

The coefficients are computed at the common ground state of the three methods; to the order used here (mean field)
they are the same for the three, which therefore have the same kinetic part and differ only in the potential part away
from the minimum.

**Excitations of the pair field.** The **phase mode** has the speed $v_s=\sqrt{Z_s/Z_t}$={{value: data/superfluid.tsv : v_s}}
(in units of the speed of light; below 1, as causality requires). The **amplitude mode**, the oscillation of $|\Delta|$,
has the frequency $\omega_A=\sqrt{V''_{\rm eff}/(2Z_t)}$={{value: data/superfluid.tsv : omega_A}}$\,\Lambda$, which is
{{value: data/superfluid.tsv : omega_A_over_gap}} times the gap, the value known for BCS pairing.

**The second breaking (second Higgs mechanism).** The pair has fermion number $N=2$, isospin 1 with $T_3=0$, and is
moved by the dilation $D$. In the covariant derivative a gauge field enters wherever a derivative of the phase does:
$\nabla\Delta\to(\nabla-i\,Q\,g\,\vec A)\Delta$ for a gauge field $\vec A$ under which the pair has charge $Q$. The
kinetic term then contains $Z_s\,Q^2g^2A^2\Delta_0^2=\tfrac12m^2A^2$, a mass $m^2=2Z_sQ^2g^2\Delta_0^2$:

* the fermion-number boson ($Q=2$, coupling $g_N=0.3$): $m_{B,\rm pair}$={{value: data/superfluid.tsv : m_B}}$\,\Lambda$;
* $W^1$, $W^2$ (they turn the $T_3=0$ pair into the states with $T_3=\pm1$, $Q=1$, $g_{\rm I}=1$): a pair contribution
  $m_{W,\rm pair}$={{value: data/superfluid.tsv : m_W_pair}}$\,\Lambda$, added in quadrature to the mass of the first breaking;
* the zeugon: the pair has $T_3=0$, so $Q=0$ and **the zeugon stays massless**; the unbroken gauge group is
  $\mathrm{SL}(2,\mathbb C)\times\mathrm U(1)_{\rm custodial}$.

Because $\mathrm U(1)_{\rm N}$ is gauged, the phase mode is absorbed by the fermion-number boson (it becomes its third
polarization) and is not a massless particle. The mass of the dilation field is not yet computed.

**Evolution in time.** The Euler-Lagrange equation of $\mathcal L_{\rm eff}$ for a homogeneous, real pair field is
$$2Z_t\,\ddot\Delta=-V'_{\rm eff}(\Delta),\qquad V'_{\rm eff}(\Delta)=\frac{2\Delta}{G}-8\Delta\sum_k\Big(\frac1{E_-}+\frac1{E_+}\Big),$$
and it conserves the energy $Z_t\dot\Delta^2+V_{\rm eff}(\Delta)$. After a sudden change (a **quench**) that leaves the pair
field at $\Delta_0/2$ at rest, the field oscillates between $\Delta_0/2$ and {{value: data/superfluid.tsv : x1_quench}}$\,\Delta_0$
with the period $T$={{value: data/superfluid.tsv : T_quench}}$\,\Lambda^{-1}$, longer than the period of small oscillations,
$2\pi/\omega_A$={{value: data/superfluid.tsv : T_small}}$\,\Lambda^{-1}$, because the potential is softer above $\Delta_0$.
The three programs solve the equation by different methods (Runge-Kutta; velocity Verlet with an interpolated force;
the IDA solver of SUNDIALS for differential-algebraic systems, through NDSolve) and compare the period with the
integral $T=2\int\sqrt{Z_t/(E-V_{\rm eff})}\,d\Delta$ between the turning points. With $Z_t$ held at its value at
$\Delta_0$ and without the decay of the oscillation into pairs of quasiparticles (both beyond the mean field used here),
the oscillation does not damp; in the full theory it decays slowly, as the amplitude mode of a BCS superfluid does.

![The pair field after a quench to $\Delta_0/2$, solved with the IDA method; the horizontal line is the ground state.](../figures/superfluid_quench.pdf){width=80%}

**The oscillating condensate as a source of gravity.** The energy density and the pressure of a homogeneous pair field,
with the vacuum value $V_{\rm eff}(\Delta_0)$ removed (that constant acts like a cosmological constant and is the subject of
the estimate of the vacuum energy, not of this paragraph), are
$$\rho=Z_t\dot\Delta^2+U,\qquad p=Z_t\dot\Delta^2-U,\qquad U=V_{\rm eff}(\Delta)-V_{\rm eff}(\Delta_0).$$
Averaged over one period, the equation of state $w=\langle p\rangle/\langle\rho\rangle$ is {{value: data/superfluid.tsv : w_quench}} for
the oscillation after the quench to $\Delta_0/2$, and {{value: data/superfluid.tsv : w_small}} for a small oscillation (start at
$0.95\,\Delta_0$): a harmonic oscillation has equal mean kinetic and potential energy, so $w\to0$. **An oscillating
condensate of pairs behaves like pressureless matter (dust)**, which is what a dark-matter candidate must do. In a flat
Friedmann-Lemaitre-Robertson-Walker (FLRW) universe with scale factor $a(t)$ and Hubble rate $H=\dot a/a$,
$$H^2=\frac{8\pi G}{3}\rho,\qquad 2Z_t\big(\ddot\Delta+3H\dot\Delta\big)=-V'_{\rm eff}(\Delta),$$
the oscillation is damped by the expansion and $\rho a^3$ tends to a constant: over the first ten periods it changes by
{{value: data/superfluid.tsv : rho_a3_early}}, over periods 50 to 60 by {{value: data/superfluid.tsv : rho_a3_late}}, while $a$
grows to {{value: data/superfluid.tsv : a_end}}. (The ratio of the expansion rate to the oscillation frequency, set to $0.05$ at
the start so that the computation is short, is a choice of illustration; in the real universe it is smaller by many
orders of magnitude, which makes the dust behaviour more exact.)

![The pair field in a flat FLRW universe (IDA): the oscillation about $\Delta_0$ is damped by the expansion.](../figures/superfluid_flrw.pdf){width=80%}

**Torsion.** When the connection of space-time is independent of the metric (the theory of Einstein and Cartan, or
Lord's gauge theory before the condition of vanishing torsion is imposed), the **torsion** is fixed algebraically by the
spin density of the fermions, the axial current $J_5^\mu=\bar\psi\gamma^\mu\gamma_5\psi$; eliminating it adds to the Lagrangian
the contact term $-(3\pi G/2)J_{5\mu}J_5^\mu$. The stage-I rotation leaves $J_5^\mu$ unchanged
($\bar\psi\gamma^\mu\gamma_5\psi=\bar\chi\gamma^\mu\gamma_5\chi$, because $\gamma^\mu\gamma_5$ anticommutes with $\gamma_5\tau_3$). In the
spin-zero ground state the source vanishes: the programs find $\langle J_5^z\rangle$={{value: data/superfluid.tsv : J5z}} and
$\langle J_5^0\rangle$={{value: data/superfluid.tsv : J50}} (as a control, the same computation for the number operator gives the
density {{value: data/superfluid.tsv : n_BCS}}$\,\Lambda^3$ of the paired state), and a rotation by $\pi$ and parity force both to be
zero. **The condensate is no source of torsion**; torsion arises only with excitations that carry spin, and its contact
term is suppressed by Newton's constant.

**A static example: a self-gravitating ball of condensed pairs.** When the pairs are bound (low density, as in Section
6) and the interaction between pairs is negligible, a cold, gravitationally bound cloud of condensed pairs is described in
the Newtonian limit by the Schroedinger-Poisson equations for the condensate wave function $\Psi_{\rm p}$ of the pairs (mass $m$
of a pair, total mass $M_{\rm b}$):
$$-\frac{\hbar^2}{2m}\nabla^2\Psi_{\rm p}+m\Phi\Psi_{\rm p}=\epsilon\Psi_{\rm p},\qquad \nabla^2\Phi=4\pi G\,m|\Psi_{\rm p}|^2,\qquad \int|\Psi_{\rm p}|^2d^3r=\frac{M_{\rm b}}m .$$
Its ground state is a static, spherical ball. A change of scale maps solutions onto solutions, so the radius $R_{99}$ that
contains 99 per cent of the mass obeys
$$R_{99}=c_{99}\,\frac{\hbar^2}{G\,M_{\rm b}\,m^2},\qquad c_{99}={{value: data/superfluid.tsv : SP_NR99}},$$
computed here. The virial theorem $2K+W=0$ (kinetic and gravitational energy) holds to
{{value: data/superfluid.tsv : SP_virial}}. Heavier balls are smaller, and the Newtonian description fails when $GM_{\rm b}/(R_{99}c^2)$
approaches 1, i.e. for $M_{\rm b}$ near $\hbar c/(Gm)$ in order of magnitude; a relativistic treatment, and the effect of the
interaction between pairs (through their scattering length, not yet computed), are left open.

# 9. What is approximate, and what is not established

The three methods are used at the mean-field level (two loops in CJT, the exchange-pairing functional in KS): fluctuations
of the pair field are neglected. For the contact model at this level CJT and KS coincide; they would differ with a
better exchange-correlation functional or with the momentum dependence of the zeugon exchange. Not established here:
the damping of the evolution in time; the mass of the dilation field; the values of $\mu$, $\Lambda$ and the couplings that cosmology
would require.

# 10. Programs and their reports

* **Rust** `code/rust/qg_superfluid`: from `code/rust`, `cargo run --release -p qg_superfluid --
  ../../reports/superfluid_rust.txt ../../data/superfluid.tsv` (reads $M$ from `data/vds.tsv`; writes the curves of the
  figures).
* **Python** `code/python/check_superfluid.py` (null spaces instead of diagonalization; Gauss-Legendre quadrature;
  Newton's method; the amplitude mode by a five-point difference; the bound pair by finite differences): `python3 code/python/check_superfluid.py reports/superfluid_python.txt`.
* **Wolfram Language** `code/wolfram/check_superfluid.wls` (NIntegrate, FindRoot, Eigenvalues, NDEigenvalues; the
  twisted condensate with 12-point panels; the three figures):
  `wolframscript -file code/wolfram/check_superfluid.wls`.

{{report: reports/superfluid_rust.txt}}

{{report: reports/superfluid_python.txt}}

{{report: reports/superfluid_wolfram.txt}}

# 11. Symbols used in this document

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
| $\mathcal L_{\rm eff}$, $V_{\rm eff}$, $Z_t$, $Z_s$, $v_s$, $\omega_A$, $\omega$, $q$, $\hat z$ | effective Lagrangian, its potential part, stiffness coefficients, phase-mode speed, amplitude-mode frequency, a frequency, a wave number, the unit vector along $z$ |
| $Q$, $\vec A$, $m$ | charge of the pair, a gauge field, the mass it acquires |
| $t$, $\dot\Delta$, $\ddot\Delta$, $T$, $E$ (evolution) | time, first and second time derivatives, period of the oscillation, its conserved energy |
| $J_5^\mu$, $J_5^z$, $J_5^0$ | axial current (spin density) and its components |
| $\Psi_{\rm p}$, $\Phi$, $\epsilon$, $M_{\rm b}$, $R_{99}$, $c_{99}$, $K$, $W$, $\hbar$, $c$ | condensate wave function of the pairs, gravitational potential, its eigenvalue, mass of the ball, radius containing 99 per cent of the mass, its coefficient, kinetic and gravitational energy, reduced Planck constant, speed of light |
| $\rho$, $p$, $U$, $w$, $a(t)$, $H$, $G$ (Newton) | energy density, pressure, potential energy above the ground state, equation of state, scale factor, Hubble rate, Newton's constant |
| $g$, $g_{\rm I}$, $q_1$, $q_2$, $m_V$, $m_D$, $m_W$, $r$ | gauge coupling, charges, vector mass, screening mass, mass of $W^{1,2}$, distance |
| $V(q)$, $\lambda$, $\theta$, $G_V$, $\xi$ | potential in momentum space, BCS strength, angle on the Fermi surface, contact strength of an exchange, $\varepsilon_k-\mu$ |
| $m_{W,\rm I}$, $m_{W,\rm pair}$, $m_{B,\rm pair}$, $m_B$, $g_N$, $n_f$, $t_{3,f}$ | masses from the first breaking and from the pair; coupling of the fermion-number boson; density and charge of a Dirac field |
| $\vec\Sigma$, $\Sigma^i$, $t\cdot t$, $f_W$, $k_F^*$, $\mu^*$ | spin, isospin factor, decay constant of the first breaking, edge of the zeugon-dominated window |
| $V(r)$, $\alpha_{\rm net}$, $a_B$, $m_r$, $u(r)$, $E$ | potential between u and d in the vacuum, its Coulomb strength, Bohr radius, reduced mass, radial wave function, energy of the bound pair |

# References

[1] L. N. Cooper, "Bound electron pairs in a degenerate Fermi gas", Phys. Rev. 104, 1189 (1956).

[2] J. Bardeen, L. N. Cooper and J. R. Schrieffer, "Theory of superconductivity", Phys. Rev. 108, 1175 (1957).

[3] J. M. Cornwall, R. Jackiw and E. Tomboulis, "Effective action for composite operators", Phys. Rev. D 10, 2428 (1974).

[4] J. Hubbard, Phys. Rev. Lett. 3, 77 (1959); R. L. Stratonovich, Sov. Phys. Dokl. 2, 416 (1957).

[5] L. N. Oliveira, E. K. U. Gross and W. Kohn, "Density-functional theory for superconductors", Phys. Rev. Lett. 60,
2430 (1988).

[6] M. G. Alford, A. Schmitt, K. Rajagopal and T. Schaefer, "Color superconductivity in dense quark matter", Rev. Mod.
Phys. 80, 1455 (2008) (the relativistic pairing of Dirac fermions with the matrix $C\gamma_5$).
