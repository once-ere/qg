---
title: "Toward Quantum Gravity"
author: "Patrick Lee Nash, Ph.D."
date: "30 November 2026"
abstract: "We study the hypothesis that a hidden fermion field, the dark spinor, condenses into a superfluid of spin-zero pairs that could be dark matter, dark energy, or both. The dark spinor is an isodoublet of Dirac fields on the space-time M31 of the Lorentz super-loop, with gauge group SU(2) x U(1) x SU(2,2); SU(2,2) contains the Poincare group. A self-interaction Vds breaks the symmetry twice. An isovector pseudoscalar condensate leaves SL(2,C) x UNK x U(1)_custodial, gives the dark spinor a mass and two isospin bosons masses, and leaves massless the zeugon, the only gauge boson that attracts a spin-zero pair. At finite density the pairs condense; three methods (Hubbard-Stratonovich, Cornwall-Jackiw-Tomboulis, Kohn-Sham) give the same gap, and a second Higgs mechanism leaves SL(2,C) x U(1)_custodial. At the benchmark density Vds drives the pairing; at low density and in the vacuum the zeugon binds the pairs. An oscillating condensate dilutes like dust, the ground state sources no torsion, and the vacuum energy has the observed magnitude for a cutoff near 10 meV but the opposite sign. We re-derive E. A. Lord's gauge theory of gravitation and state what is not yet established."
---

# Introduction

Most of the matter of the universe and most of its energy are not made of the particles of the Standard Model of
particle physics. The **dark matter** clusters under gravity like ordinary matter but emits no light; the **dark
energy** fills space uniformly and accelerates the expansion of the universe [1]. This article examines one hypothesis
about both: that a hidden fermion field, which we call the **dark spinor**, forms pairs of total spin zero; that the
pairs condense into a **superfluid**; and that this superfluid, or the massive particles that appear when it forms, is
the dark matter, the dark energy, or both.

The article is written for a reader who knows quantum mechanics, special relativity and the Dirac equation, and who
meets the other notions here for the first time. Every term that such a reader may not know is defined where it first
appears and again in the appendix "Definitions"; every symbol is listed in the appendix "Symbols". The programs that
check every computed statement, in the Rust language, in Python and in the Wolfram Language, and their reports, are
in the repository named in the Data Availability statement.

The algebraic constructions behind the space-time M31 and the spinor charges go back to earlier work [9-12]; every
result that this article uses is derived here in full.

The plan is as follows. Section II defines the space-time M31 and its algebraic origin. Section III defines the dark
spinor and its gauge group. Section IV gives the Lagrangian, the self-interaction Vds and the field equations. Section V
shows the first breaking of the symmetry, at the level of the zeugon. Section VI computes the superfluid by three
methods and the second breaking. Section VII couples the dark spinor to gravitation following E. A. Lord [2]. Section VIII
discusses dark matter and dark energy, and Section IX summarizes what is established and what is not.

# The space-time M31 and the Lorentz super-loop

**Quaternions.** The quaternions are the numbers $q=q_0+q_1\mathrm i+q_2\mathrm j+q_3\mathrm k$ with real $q_\mu$ and
$\mathrm i^2=\mathrm j^2=\mathrm k^2=\mathrm{ijk}=-1$. They are not commutative: $\mathrm{ij}=\mathrm k$ but $\mathrm{ji}=
-\mathrm k$. The **complexified quaternions** (bi-quaternions) allow complex $q_\mu$; they are represented faithfully by
complex $2\times2$ matrices, $\mathrm i\mapsto-i\sigma_1$, $\mathrm j\mapsto-i\sigma_2$, $\mathrm k\mapsto-i\sigma_3$, with
the Pauli matrices $\sigma_a$.

**Octonions and loops.** The octonions have a basis $e_0=1,e_1,\dots,e_7$ with $e_a^2=-1$ and, in one standard
convention, $e_ae_b=e_c$ for the cyclic triples $(a,b,c)$ = $(1,2,4)$, $(2,3,5)$, $(3,4,6)$, $(4,5,7)$, $(5,6,1)$, $(6,7,2)$, $(7,1,3)$ (and
$e_be_a=-e_c$). They are not associative: $(e_1e_2)e_3=e_4e_3=-e_6$, while $e_1(e_2e_3)=e_1e_5=+e_6$. A **loop** is a set
with a product that has a unit element and unique solutions $x$, $y$ of $a x=b$ and $y a=b$, but need not be
associative; a group is an associative loop. A **Moufang loop** is a loop in which $(xy)(zx)=x((yz)x)$ for all
$x,y,z$; the octonions of length one form a Moufang loop that is not a group. A **super-loop**, in the author's sense, is
a loop whose elements contain, besides a Lie group, further directions that transform as spin one-half under that
group; the **Lorentz super-loop** is the super-loop of the complexified octonions whose Lie-group part is
$\mathrm{SL}(2,\mathbb C)$, the unit bi-quaternions.

**M31.** A point of M31 is the Hermitian matrix $X=x^0\mathbb 1_2+x^1\sigma_1+x^2\sigma_2+x^3\sigma_3$, with
$\det X=(x^0)^2-(x^1)^2-(x^2)^2-(x^3)^2$, the interval of special relativity: three space directions and one time
direction, metric $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$. A unit bi-quaternion $S\in\mathrm{SL}(2,\mathbb C)$ acts by
$X\to SXS^\dagger$ and preserves $\det X$: it is a Lorentz transformation. Example: $S=\mathrm{diag}(e^{\eta/2},
e^{-\eta/2})$ maps $(x^0,x^3)$ to $(x^0\cosh\eta+x^3\sinh\eta,\ x^0\sinh\eta+x^3\cosh\eta)$, a boost along $x^3$.

**Spinors and spinor charges.** A two-component spinor transforms as $\phi\to S\phi$. A **Dirac spinor** is a pair of
two-component spinors of opposite chirality (left-handed, $\phi\to S\phi$; right-handed, $\chi\to(S^\dagger)^{-1}\chi$),
with the Dirac matrices $\gamma^\mu=\begin{pmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{pmatrix}$, $\sigma^\mu=(\mathbb 1_2,
\sigma_a)$, $\bar\sigma^\mu=(\mathbb 1_2,-\sigma_a)$. An **isodoublet** is a pair of fields labelled $\mathrm u$ and
$\mathrm d$ that an SU(2) group (isospin) rotates into each other; an **isovector** (isospin triplet) is a triple that the
same group rotates like a vector. An isodoublet of Dirac spinors has $2\times4=8$ components: these are the **eight spinor
charges** that the Lorentz super-loop attaches to each point of M31.

# The dark spinor and its gauge group

**Definition.** The **dark spinor** $\Upsilon_{\rm ds}$ is an isodoublet of quantized four-component Dirac fields on M31,
whose components are complex-valued **Grassmann** operators (operators that anticommute, so that two dark spinors
cannot occupy the same state). It has a mass $m\ge0$, which may be zero, and a self-interaction (Section IV).

**The gauge group.** A **gauge group** is a group of transformations that may be chosen independently at each point;
invariance under it requires one **gauge field** (a vector field) for each of its generators, whose quanta are the gauge
bosons. A Lie group is **compact** when its elements form a closed and bounded set (rotations, phases); the Lorentz
group is not compact. We take

\begin{widetext}
$$G=\mathrm{cg}\times\mathrm{ncg},\qquad \mathrm{cg}=\mathrm{SU}(2)_{\rm I}\times\mathrm U(1)_{\rm N},\qquad
\mathrm{ncg}=\mathrm{SU}(2,2).$$
\end{widetext}


$\mathrm{SU}(2)_{\rm I}$ rotates the isospin index (generators $T_a=\tfrac12\sigma_a$); $\mathrm U(1)_{\rm N}$ multiplies the
dark spinor by a phase (fermion number $N$). SU(2,2) is the group of complex $4\times4$ matrices $U$ of determinant one
with $U^\dagger\gamma^0U=\gamma^0$; it preserves $\bar\psi\psi=\psi^\dagger\gamma^0\psi$ and acts on the four Dirac
components. Its 15 generators are the Lorentz generators $L_{\mu\nu}=\tfrac14[\gamma_\mu,\gamma_\nu]$, the translations
$P_\mu=i\gamma_\mu P_{\rm L}$, the special conformal generators $K_\mu=i\gamma_\mu P_{\rm R}$ and the dilation
$D=\tfrac12\gamma_5$, with $P_{\rm L,R}=\tfrac12(\mathbb 1\mp\gamma_5)$, $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$. Because
$P_\mu P_\nu=0$, the translations commute and $\exp(a^\mu P_\mu)=\mathbb 1+a^\mu P_\mu$; with the Lorentz generators they
form the Poincare algebra, so **ncg contains the Poincare group** (more precisely its double cover; the reflections of
O(3,1) act as discrete symmetries, not as gauge transformations). The trace form $\mathrm{tr}(XY)$ on the generators has
{{value: data/group.tsv : ncg_positive}} positive and {{value: data/group.tsv : ncg_negative}} negative directions: SU(2,2)
is not compact, and its action on the four components is not unitary. The two factors act on different indices and
commute: $G$ is a direct product of dimension {{value: data/group.tsv : dim_cg_ncg}}.

**The gauge-covariant derivative** is $D_\mu\Upsilon_{\rm ds}=(\partial_\mu-ig_{\rm I}W^a_\mu T_a-ig_{\rm N}B_\mu-
\mathcal A^A_\mu X_A)\Upsilon_{\rm ds}$, with the gauge fields $W^a_\mu$, $B_\mu$, $\mathcal A^A_\mu$ of the three factors.
Under $\Upsilon_{\rm ds}\to g(x)\Upsilon_{\rm ds}$ the whole connection $\mathbb A_\mu$ changes to $g\mathbb A_\mu g^{-1}-
(\partial_\mu g)g^{-1}$, and then $D_\mu\Upsilon_{\rm ds}\to gD_\mu\Upsilon_{\rm ds}$. The fields of the Standard Model are
singlets of cg (this is what "dark" means here): for each of the three generations the covariant derivative is the
usual one, $D_\mu f=(\partial_\mu-\Sigma_\mu-ig_3G^A_\mu t^A-ig_2W'^a_\mu\tau^a-ig_1YB'_\mu)f$, where $\Sigma_\mu$ is the spin
connection; the dark spinor and the Standard Model interact only through gravitation.

# The Lagrangian, the potential Vds and the field equations

The Lagrangian density is

\begin{widetext}
$$\mathcal L=\bar\Upsilon_{\rm ds}(i\gamma^\mu D_\mu-m)\Upsilon_{\rm ds}-V_{\rm ds}-\tfrac14W^a_{\mu\nu}W^{a\mu\nu}
-\tfrac14B_{\mu\nu}B^{\mu\nu}+(\text{gravitational sector}),$$
\end{widetext}


with the quadratic term $m\bar\psi\psi$ and the quartic potential

\begin{widetext}
$$V_{\rm ds}=-G_S(\bar\psi\psi)^2-G_A\kappa^{AB}\sum_aJ^a_AJ^a_B-G_D\sum_a\Phi^{a\dagger}H\Phi^a$$
\end{widetext}


(we write $\psi$ for $\Upsilon_{\rm ds}$). Here $J^a_A=i\bar\psi(X_A\otimes\tau_a)\psi$ are isovector currents of SU(2,2),
$\kappa^{AB}$ the inverse of the trace form; $\Phi^a$ collects the six pairs $\psi^{\rm T}(b_j\otimes i\sigma_2\sigma_a)\psi$
with $b=(C,C\gamma_5,C\gamma^\mu\gamma_5)$, $C=i\gamma^2\gamma^0$; and $H=\mathrm{diag}(-1,1,1,-1,-1,-1)$ is the unique (up to
a factor) Hermitian form on the six pairs that SU(2,2) leaves invariant. A **spin-zero pair** must be an isospin
triplet: by the anticommutation of the components, $\psi^{\rm T}\mathcal M\psi$ keeps only the antisymmetric part of
$\mathcal M$. For example $\psi^{\rm T}(C\gamma_5\otimes i\sigma_2\sigma_3)\psi=-2\psi_{\mathrm u}^{\rm T}C\gamma_5\psi_{\mathrm d}$
binds one $\mathrm u$ and one $\mathrm d$.

**Field equations.** The Euler-Lagrange equation with respect to $\bar\psi$ (left derivative) is

\begin{widetext}
$$(i\gamma^\mu D_\mu-m)\psi+2G_S(\bar\psi\psi)\psi+2G_P(\bar\psi i\gamma_5\tau_3\psi)i\gamma_5\tau_3\psi
+2G_D\sum_a\big[(A^a_{\rm P}\bar\psi^{\rm T})\Phi^a_{\rm P}-(A^a_{\rm S}\bar\psi^{\rm T})\Phi^a_{\rm S}\big]+\dots=0,$$
\end{widetext}


written for the Lorentz-scalar channels, with $G_P=G_A/4$ and $A^a=\gamma^0M^{a\dagger}\gamma^0$ the matrices of the
conjugate pairs. Each term was verified in an exact Grassmann algebra of sixteen generators by two independent
programs. Three analytic solutions: free plane waves of mass $m$; plane waves of mass $M=\sqrt{(m+\sigma)^2+\pi^2}$ in a
constant scalar and pseudoscalar background, obtained by the rotation $\psi=e^{-i\vartheta\gamma_5\tau_3/2}\chi$; and the
static field $g q\,e^{-m_Vr}/(4\pi r)$ of a point charge of the dark sector, which attracts opposite charges.

# The first breaking: the zeugon level

**Spontaneous symmetry breaking** occurs when the laws are symmetric but the ground state is not. To see it in Vds we
use the **Hubbard-Stratonovich** identity $G O^2=-s^2/(4G)-sO$ at $s=-2GO$, which trades each quartic term for a
coupling to a boson field. With the scalar mean field $\sigma$ and the isovector pseudoscalar mean field $\pi$ along the
isospin axis 3, and a sharp cutoff $\Lambda$ on the momentum, the energy density of the vacuum is the **effective
potential**

\begin{widetext}
$$V(\sigma,\pi)=\frac{\sigma^2}{4G_S}+\frac{\pi^2}{4G_P}-4\big[I(M)-I(0)\big],\qquad
I(M)=\frac1{2\pi^2}\int_0^\Lambda k^2\sqrt{k^2+M^2}\,dk .$$
\end{widetext}


For $G_P$ above the **critical coupling** $G_c=\pi^2/(2\Lambda^2)$={{value: data/vds.tsv : G_c}} $\Lambda^{-2}$ and
$G_P>G_S$, the minimum lies at $\pi_0=M_0\neq0$: for $m=0$, $G_P=1.2G_c$, $G_S=0.8G_c$, $M_0$={{value: data/vds.tsv : M0}}
$\Lambda$ and $V_{\min}$={{value: data/vds.tsv : Vmin}} $\Lambda^4$. The potential is a double well along $\pi$ (a
"Mexican hat" tilted toward the pseudoscalar direction); the dark spinor acquires the mass $M_0$ although $m=0$.

The condensate $\langle\bar\psi i\gamma_5\tau_3\psi\rangle$ is unchanged by the Lorentz generators, by $D$, by $T_3$ and by $N$,
and changed by $P_\mu$, $K_\mu$, $T_1$, $T_2$. The gauge group therefore breaks to

\begin{widetext}
$$\mathrm{SL}(2,\mathbb C)\times\mathrm{UNK}\times\mathrm U(1)_{\rm custodial},\qquad \mathrm U(1)_{\rm custodial}=
\mathrm U(1)_{T_3},\quad \mathrm{UNK}\supset\mathrm{SO}(1,1)_D\times\mathrm U(1)_{\rm N},$$
\end{widetext}


an algebra of dimension {{value: data/group.tsv : dim_stage1}}. In the **Higgs mechanism**, a gauge field of a broken
generator absorbs the would-be massless **Goldstone mode** of that generator and becomes massive: $W^1$, $W^2$ become
massive vector bosons. In the variables $\chi$ of ordinary mass, $\psi=e^{-i\pi\gamma_5\tau_3/4}\chi$, they couple to the
axial currents $\mp\bar\chi\gamma^\mu\gamma_5\tau_{2,1}\chi$, which the mass does not conserve; the energy of the vacuum in a
constant potential of $W^1$ gives $m_{W^1}^2=m_{W^2}^2=g_{\rm I}^2f_W^2$ with
$f_W^2=(M_0^2/2\pi^2)\int_0^\Lambda k^2(k^2+M_0^2)^{-3/2}dk$, so $m_{W^{1,2}}$={{value: data/vds.tsv : m_W_stage1}}$\,\Lambda$ for
$g_{\rm I}=1$. $W^3$, the **zeugon**, couples to the conserved vector current $\bar\chi\gamma^\mu\tau_3\chi$ and stays
massless: the unbroken gauge symmetry $\mathrm U(1)_{\rm custodial}$ protects its mass. (A **custodial symmetry** is a symmetry that survives the breaking and protects a property of the
spectrum; in the Standard Model it fixes the ratio of the masses of the W and Z bosons.) The broken generators $P_\mu$,
$K_\mu$ belong to the gravitational sector (Section VII).

**The zeugon attracts.** Exchange of a vector boson between charges $q_1,q_2$ gives the potential $\propto+q_1q_2/r$. In
the $\mathrm{u}$-$\mathrm{d}$ pair, $\langle t_3^{(1)}t_3^{(2)}\rangle$={{value: data/group.tsv : t3t3}}, while
$\langle t_1^{(1)}t_1^{(2)}\rangle=\langle t_2^{(1)}t_2^{(2)}\rangle$={{value: data/group.tsv : t1t1}}: the zeugon is the
one gauge boson that attracts the two members of the pair; $W^{1,2}$ and the fermion-number boson repel, and after the
first breaking $W^{1,2}$ are massive, so their repulsion has a finite range. The charge $T_3$ is a charge of the dark
sector, not the electric charge.

# The superfluid: three methods and the second breaking

In the vacuum of the first breaking, $\psi=e^{-i\pi\gamma_5\tau_3/4}\chi$ with $\chi$ of ordinary mass $M$; this rotation
leaves the $\mathrm u$-$\mathrm d$ pairs unchanged. At finite density (chemical potential $\mu>M$, Fermi momentum
$k_F=\sqrt{\mu^2-M^2}$={{value: data/superfluid.tsv : kF}} $\Lambda$ for $\mu$={{value: data/superfluid.tsv : mu}} $\Lambda$)
the attraction in the pair channel $\Phi=\chi^{\rm T}(C\gamma_5\otimes i\sigma_2\sigma_3)\chi$ (spin zero, s wave, $T_3=0$),
with strength $G=G_D+G_Z$={{value: data/superfluid.tsv : G}} $\Lambda^{-2}$, binds **Cooper pairs**, and the pairs
condense: **Fermi-Dirac condensation**. The **order parameter** is the pair field $\Delta\propto\langle\Phi\rangle$; its
size measures the condensate.

**Quasiparticles.** In the Nambu-Gorkov form (particles and holes in one 16-component column) the excitations of the
paired state, the **quasiparticles**, have energies $E_\mp=\sqrt{(\varepsilon_k\mp\mu)^2+4\Delta^2}$,
$\varepsilon_k=\sqrt{k^2+M^2}$, each four times; three programs verify this spectrum (by diagonalization, by null spaces
without diagonalization, and in the Wolfram Language).

**Three methods.** (i) **Hubbard-Stratonovich:** the effective potential $\Omega_{\rm HS}(\Delta)=\Delta^2/G-2\sum_k[(E_--
|\varepsilon_k-\mu|)+(E_+-(\varepsilon_k+\mu))]$, minimized by the gap equation $1/G=4\sum_k(1/E_-+1/E_+)$. (ii)
**Cornwall-Jackiw-Tomboulis** [3]: the effective action as a functional of the full propagator; at two loops for the
contact attraction, $\Gamma_{\rm CJT}(\Delta_t)=E_g-2\Delta_tF-GF^2$ with the anomalous density $F=\langle\Phi\rangle$.
The identity $\Omega_{\rm HS}-\Gamma_{\rm CJT}=(\Delta+GF)^2/G$ shows that both are stationary at the same gap with the
same value. (iii) **Kohn-Sham** [4]: the energy as a functional of $F$, $T_s[F]-GF^2+\lambda F^4$; the Kohn-Sham equation
$\Delta_s=-GF+2\lambda F^3$; for $\lambda=0$ it coincides with CJT, and $\lambda$ (a change of the Kohn-Sham potential)
lowers the gap.

**Results.** All three methods give the ground state with $\Delta_0$={{value: data/superfluid.tsv : Delta0}}, energy
density $\Omega_0$={{value: data/superfluid.tsv : Omega0}} $\Lambda^4$ below the unpaired gas, and the **gap**
$2\Delta_0$={{value: data/superfluid.tsv : gap}} $\Lambda$: the first excited state is one quasiparticle at $k_F$ with this
energy. For $\mu>M$ any attraction pairs the dark spinors (the Cooper instability). The **effective Lagrangian** of the
superfluid, to second order in derivatives, is

\begin{widetext}
$$\mathcal L_{\rm eff}=Z_t|D_t\Delta|^2-Z_s|D_i\Delta|^2-V_{\rm eff}(|\Delta|),$$
\end{widetext}


the **kinetic part** with $Z_t=\sum_k(E_-^{-3}+E_+^{-3})$={{value: data/superfluid.tsv : Z_t}} and $Z_s$
={{value: data/superfluid.tsv : Z_s}} (from the energy of a phase-twisted condensate), and the **potential part**
$V_{\rm eff}=\Omega_{\rm HS}$, with its minimum on the circle $|\Delta|=\Delta_0$: a Mexican hat. The phase oscillation (the
Goldstone mode) travels at $v_s=\sqrt{Z_s/Z_t}$={{value: data/superfluid.tsv : v_s}}; the oscillation of the size of the
condensate, the **amplitude mode**, has frequency {{value: data/superfluid.tsv : omega_A}} $\Lambda$, twice the gap. At the
level of the mean field the three effective Lagrangians share their kinetic parts at the minimum and differ in their
potential parts away from it.

**The second breaking.** The pair has $N=2$ and is moved by $D$; it has $T_3=0$. It breaks $\mathrm U(1)_{\rm N}$ and the
dilations, and the fermion-number boson acquires the mass $m_B$={{value: data/superfluid.tsv : m_B}} $\Lambda$ (for
$g_N=0.3$) by the second Higgs mechanism; the pair also adds $m_{W,\rm pair}$={{value: data/superfluid.tsv : m_W_pair}}
$\Lambda$ to the masses of $W^{1,2}$. The surviving group is $\mathrm{SL}(2,\mathbb C)\times\mathrm U(1)_{\rm custodial}$, and
the zeugon remains massless. In the benchmark the zeugon supplies $G_Z$={{value: data/superfluid.tsv : G_Z}} of the pair
strength $G$ (assumed masses of the other vectors). With computed masses (Debye screening of the zeugon,
$m_D$={{value: data/superfluid.tsv : m_D_derived}} $\Lambda$; $m_W$={{value: data/superfluid.tsv : m_W_total}} $\Lambda$) and the axial coupling
of $W^{1,2}$, whose exchange in the spin-zero pair is twice as strong as that of a vector-coupled boson, the gauge bosons
together repel ({{value: data/superfluid.tsv : G_gauge_net}} against $G_D$={{value: data/superfluid.tsv : G_D}}): at this density the pairing is
driven by Vds. The zeugon dominates only at low density, $k_F<k_F^*$={{value: data/superfluid.tsv : kF_star}} $\Lambda$, where its
attraction grows while the repulsion of $W^{1,2}$ saturates. The exchange of the absorbed Goldstone mode adds a contact
term whose relation to Vds (double counting) is not yet settled. In the vacuum, where nothing screens the zeugon, it binds a u-d pair of spin zero
with the Coulomb strength $\alpha_{\rm net}=(g_{\rm I}^2/4-g_N^2)/(4\pi)$={{value: data/superfluid.tsv : alpha_net}} (attractive for
$g_N<g_{\rm I}/2$) and binding energy {{value: data/superfluid.tsv : E_bind}} $\Lambda$ (radial Schroedinger equation, reduced mass
$M_0/2$, with the short-range repulsion of $W^{1,2}$): at low density the superfluid is a Bose-Einstein condensate of
pairs bound by the zeugon.

# Gravitation: Lord's gauge theory

E. A. Lord [2] showed that the freedom to change the representation of the Dirac matrices, made local, requires a
connection, and that its non-linear completion is the affine connection of general relativity. We re-derived his
Section 4 and checked each equation against his definitions with three programs. The equations (4.3)-(4.5), (4.24),
(4.25), (4.43), (4.45) and (4.46) hold as printed; four do not follow from his definitions as printed: the inhomogeneous
term of the transformation of the spinor connection must be $+(\partial_a\mathbb S)\mathbb S^{-1}$ (his (4.14), (4.31)); the
transformation of the Yang-Mills fields carries the factor $-1/(4g)$ (his (4.16), (4.32)); the frame coefficients are
$\mathcal C_{ba}{}^e=2g\,a_{ab}{}^e+\tfrac14\mathrm{tr}[(\partial_a\gamma_b)\gamma^e]$ (his (4.20)); and the curvature of the
spinor connection is $\tfrac14R_{\mu\nu\rho\sigma}\gamma^{\rho\sigma}$ with the summation convention (his (4.48)). None of
these changes his conclusions.

In the gauge where the Dirac matrices are constant, Lord's local group of changes of representation is exactly the local
SL(2,C) that acts on the spinor index of the dark spinor and on the frame index of the **tetrad** $e_a{}^\mu$ (four
reference vectors at each point, with $g^{\mu\nu}=e_a{}^\mu e^{a\nu}$). The dark spinor in a curved space-time obeys
$(i\gamma^ae_a{}^\mu\mathcal D_\mu-M)\chi=0$ with $\mathcal D_\mu=\partial_\mu-\Sigma_\mu-\dots$ and the **spin connection**
$\Sigma_\mu=-\tfrac14\omega_{\mu ab}\gamma^{ab}$, which our programs confirm is the connection that keeps the Dirac
matrices covariantly constant. In our gauge group this SL(2,C) is the Lorentz part of SU(2,2), and the gauge fields of the
broken generators $P_\mu$, $K_\mu$ of the first breaking are candidates for the tetrad, in the manner of MacDowell and
Mansouri [5] and Stelle and West [6]. The dynamics of this gravitational sector is not yet computed. Three parts are: (i) in a flat Friedmann-Lemaitre-Robertson-Walker (FLRW) universe, an oscillating condensate
dilutes like pressureless matter (Section VIII); (ii) **torsion**: with an independent connection (Einstein-Cartan, or
Lord's theory before its torsion-free condition) the torsion is fixed algebraically by the spin density, the axial
current $J_5^\mu=\bar\psi\gamma^\mu\gamma_5\psi$ (unchanged by the stage-I rotation), and eliminating it adds the contact term
$-(3\pi G/2)J_{5\mu}J_5^\mu$. In the spin-zero ground state $\langle J_5^\mu\rangle=0$ (computed from the Nambu-Gorkov
matrix and forced by rotation and parity), so the condensate is no source of torsion; torsion appears only with
excitations that carry spin, and its contact term is suppressed by Newton's constant. (iii) a static example: a cold, self-gravitating ball of condensed pairs
is, in the Newtonian limit, the ground state of the Schroedinger-Poisson equations; its radius containing 99 per cent of
the mass is $R_{99}=c_{99}\hbar^2/(GM_{\rm b}m^2)$ with $c_{99}$={{value: data/superfluid.tsv : SP_NR99}} for a ball of mass $M_{\rm b}$
made of pairs of mass $m$.

# Dark matter and dark energy

**Dark energy.** A uniform Lorentz-invariant condensate has the energy-momentum tensor $T_{\mu\nu}=-\rho_{\rm vac}g_{\mu\nu}$,
the equation of state of a **cosmological constant**. Both condensations computed here lower the energy
($V_{\min}<0$, $\Omega_0<0$): by themselves they give a negative contribution to the vacuum energy, the wrong sign for the
observed dark energy. A positive dark energy would need a positive offset of the zero of the vacuum energy (the
cosmological constant problem, which this model does not solve), a metastable state, or a condensate that changes in
time; none of these is established here.

**An estimate of the cosmological constant.** We combine the condensation energy with the zero-point energy that
quantum field theory assigns to the vacuum. With a momentum cutoff $\Lambda$, each massless degree of freedom contributes
$\pm\Lambda^4/(16\pi^2)$ (plus for bosons, minus for fermions), so $\rho_{\rm vac}=c\,\Lambda^4$ with
$c=(N_B-N_F)/(16\pi^2)+V_{\min}$. In the dark sector the four massless vectors of SU(2) x U(1) ($N_B=8$) and the isodoublet
of Dirac fields ($N_F=8$) cancel the $\Lambda^4$ term exactly, and $c_{\rm dark}=V_{\min}$={{value: data/lambda.tsv : c_dark}}.
The observed density $\rho_\Lambda$=({{value: data/lambda.tsv : rho_Lambda_scale_meV}} meV)$^4$ [1] is matched in magnitude for
$\Lambda_*$={{value: data/lambda.tsv : Lambda_dark_meV}} meV; adding the Standard Model ($N_B-N_F=-62$) gives
$c_{\rm all}$={{value: data/lambda.tsv : c_all}} and $\Lambda_*$={{value: data/lambda.tsv : Lambda_all_meV}} meV, while a cutoff at the
Planck mass overshoots by $10^{{{value: data/lambda.tsv : planck_mismatch_log10}}}$ [13]. Both estimates are negative: the magnitude
is natural for a cutoff of order 10 meV, but the sign is opposite to the observed one, so the condensation alone does not
explain the dark energy. The superfluid energy $\Omega_0$ belongs to matter at finite density, not to the vacuum, and is
not included; the zero-point terms of the massive $W^{1,2}$ (order $m_W^2\Lambda^2$) are not yet included.

**Dark matter.** A homogeneous oscillation of the pair condensate about its ground state has the averaged equation of
state $w$={{value: data/superfluid.tsv : w_small}} for a small amplitude ({{value: data/superfluid.tsv : w_quench}} after a quench to
half the ground-state value), and in a flat FLRW universe its energy density dilutes as $a^{-3}$: it behaves like cold,
pressureless matter. The candidates are also the massive particles of the two breakings: the vectors $W^{1,2}$, the fermion-number
boson and the dilation field; the amplitude mode; the gapped quasiparticles; and bound pairs. Each is dark (no Standard
Model charge) and couples to ordinary matter only through gravity. The massless zeugon would be dark radiation, bounded
by the measured number of relativistic species. Their stability, production in the early universe, relic density and
self-interaction are not yet computed; we list them as the tests that the hypothesis must pass.

# Summary

Established, with programs in three languages: the gauge group and its two-stage breaking to SL(2,C) x U(1)_custodial;
the zeugon as the only attractive gauge boson, massless and protected by U(1)_custodial; the field equations of the dark
spinor; the first breaking by Vds with a dynamical mass; the superfluid by three methods with the same gap, its
quasiparticles, its effective Lagrangian, its amplitude mode and the masses of the second Higgs mechanism; Lord's gauge
theory of gravitation with corrected equations and its identification with the Lorentz part of the gauge group; the
masses of $W^{1,2}$ at the first breaking; the share of each gauge boson in the pairing with computed masses (at the
benchmark density the gauge bosons together repel and Vds drives the pairing; the zeugon dominates at low density and
binds spin-zero pairs in the vacuum); the evolution of the pair field in time; the dust-like dilution of an oscillating
condensate in a flat FLRW universe; the absence of a torsion source in the ground state; a static self-gravitating ball of pairs (Newtonian); and an estimate of the vacuum
energy whose magnitude matches the observed dark energy for a cutoff of order 10 meV but whose sign is negative. Not
established: the gravitational dynamics of the broken non-compact gauge fields, a relativistic self-gravitating example, the
relic abundance, the status of the contact term of the absorbed Goldstone mode, and any quantitative identification with
dark matter or dark energy; the sign of the vacuum energy argues against the condensate as dark energy by itself.

See Supplemental Material at [URL will be inserted by publisher] for the derivations in full, the programs and their
reports.

**Data Availability.** The programs, their reports and the documents are openly available in the repository
https://github.com/once-ere/qg.

# Appendix A: Definitions

* **Amplitude mode:** the oscillation of the size of a condensate about its value in the ground state (the analogue of
  the Higgs particle).
* **Chirality, left and right chiral:** the two eigenspaces of $\gamma_5$; a left-chiral (right-chiral) spinor transforms
  as $\phi\to S\phi$ ($\chi\to(S^\dagger)^{-1}\chi$) under SL(2,C).
* **Clifford algebra:** the algebra generated by matrices with $\gamma^\mu\gamma^\nu+\gamma^\nu\gamma^\mu=2\eta^{\mu\nu}$.
* **Change of representation:** the replacement $\gamma^\mu\to S\gamma^\mu S^{-1}$, $\psi\to S\psi$, which leaves the Dirac
  equation unchanged.
* **Compact group:** a Lie group whose elements form a closed and bounded set.
* **Composite scalar:** a spin-zero field built from a product of fermion fields, such as a pair.
* **Condensate:** a macroscopic number of bosons (here pairs) in one quantum state; its expectation value is non-zero.
* **Connection:** the field in a covariant derivative that compares quantities at neighbouring points.
* **Cooper pair:** a bound pair of fermions formed by an attraction in the presence of a filled Fermi sea.
* **Cornwall-Jackiw-Tomboulis method:** computation of the energy as a functional of the full propagator,
  including its anomalous (pair) part.
* **Cosmological constant:** a constant energy density of empty space, with equation of state $p=-\rho$.
* **Custodial symmetry:** a symmetry that survives a breaking and protects a property of the spectrum; here
  $\mathrm U(1)_{T_3}$, which keeps the zeugon massless.
* **Dark energy, dark matter:** the uniform component that accelerates the expansion; the clustering component that
  emits no light.
* **Dark spinor:** the isodoublet of quantized Dirac fields of the hidden sector studied here.
* **Effective potential:** the energy density of the vacuum as a function of constant mean fields.
* **Equation of state:** the ratio $w=p/\rho$ of pressure to energy density.
* **Fermi-Dirac condensation:** the condensation of pairs of fermions into one state.
* **Gap:** the smallest energy needed to create an excitation of the paired state.
* **Gauge group, gauge-covariant derivative:** a group of local transformations; the derivative that transforms like
  the field.
* **Goldstone mode:** the massless oscillation along a direction of a broken continuous symmetry.
* **Graviton:** the quantum of the gravitational field, of helicity $\pm2$.
* **Helicity:** the component of the spin along the momentum.
* **Higgs mechanism:** a gauge field of a broken generator absorbs the Goldstone mode and becomes massive.
* **Hubbard-Stratonovich method:** the replacement of a quartic interaction by a boson field.
* **Kohn-Sham method:** density-functional theory with an auxiliary system of non-interacting particles.
* **Lorentz super-loop, M31, Moufang loop, super-loop, spinor charge:** Section II.
* **Mean field:** the replacement of a fluctuating product of fields by expectation values.
* **Order parameter:** a quantity that vanishes in the symmetric state and not in the broken one.
* **Quasiparticle:** an excitation of an interacting system that behaves like a particle.
* **Singlet, spin-zero (S = 0) pair:** invariant under a group; a pair of total spin zero.
* **Spin connection:** the connection of the local Lorentz group acting on spinors and frames.
* **Spontaneous symmetry breaking:** a ground state less symmetric than the laws.
* **Superfluid:** a condensate that flows without friction.
* **Tetrad (vierbein):** four orthonormal reference vectors at each point.
* **Vacuum energy:** the energy density of the ground state.
* **Zeugon:** the gauge boson of $\mathrm U(1)_{\rm custodial}$, which attracts the two dark spinors of a pair.

# Appendix B: Symbols

* $\Upsilon_{\rm ds}$, $\psi$, $\chi$: dark spinor; the same; in the variables of ordinary mass
* $\mathrm u$, $\mathrm d$: the two members of the isodoublet
* $\eta_{\mu\nu}$, $X$, $x^\mu$: metric of M31; point as a Hermitian matrix; coordinates
* $\sigma_a$, $\gamma^\mu$, $\gamma_5$, $C$, $P_{\rm L,R}$: Pauli, Dirac and chirality matrices; charge conjugation; projectors
* $G$, cg, ncg: gauge group, compact factor, non-compact factor
* $T_a$, $N$, $L_{\mu\nu}$, $P_\mu$, $K_\mu$, $D$, $X_A$: generators
* $W^a_\mu$, $B_\mu$, $\mathcal A^A_\mu$, $\mathbb A_\mu$: gauge fields; whole connection
* $g_{\rm I}$, $g_{\rm N}$, $g_N$: gauge couplings
* $m$, $M$, $M_0$: bare mass; mass after the first breaking
* $V_{\rm ds}$, $G_S$, $G_A$, $G_P$, $G_D$, $G_Z$, $G$: the potential Vds and its couplings; zeugon share; total pair coupling
* $J^a_A$, $\kappa^{AB}$, $\Phi^a$, $b_j$, $H$, $A^a$, $\tau_a$: currents; inverse trace form; pairs; pair basis; invariant form; conjugate-pair matrices; isospin matrices
* $\sigma$, $\pi$, $V$, $I(M)$, $\Lambda$, $G_c$: mean fields, effective potential, its integral, cutoff, critical coupling
* $\mu$, $k_F$, $\varepsilon_k$, $E_\mp$: chemical potential, Fermi momentum, energies
* $\Delta$, $\Delta_0$, $\Delta_t$, $\Delta_s$, $F$, $\lambda$: pair field, its value, trial gap, KS potential, anomalous density, KS parameter
* $\Omega_{\rm HS}$, $\Gamma_{\rm CJT}$, $E_g$, $T_s$, $\Omega_0$: the three functionals; ground-state energy
* $Z_t$, $Z_s$, $v_s$, $V_{\rm eff}$: kinetic coefficients, Goldstone speed, effective potential of the superfluid
* $\alpha_{\rm net}$: Coulomb strength of the zeugon attraction minus the repulsion of the fermion-number boson
* $m_B$, $m_{W,\rm pair}$, $m_V$, $r$, $m_D$, $m_W$, $k_F^*$: vector masses; distance; screening mass of the zeugon; total mass of $W^{1,2}$; edge of the zeugon-dominated window
* $f_W$, $m_{W^{1,2}}$, $k$: decay constant of the would-be Goldstone mode of the first breaking; mass of $W^1$, $W^2$; momentum
* $e_a{}^\mu$, $\omega_{\mu ab}$, $\Sigma_\mu$, $R_{\mu\nu\rho\sigma}$, $\mathbb S$: tetrad, spin connection, spinor connection, curvature, change of representation
* $G^A_\mu$, $W'^a_\mu$, $B'_\mu$, $t^A$, $\tau^a$, $Y$, $f$: gluon, weak and hypercharge fields, generators, hypercharge, a Standard Model field
* $\mathcal C_{ba}{}^e$, $a_{ab}{}^e$, $g$ (Lord): Lord's frame coefficients, Yang-Mills fields and coupling
* $T_{\mu\nu}$, $\rho_{\rm vac}$, $w$, $a$: energy-momentum tensor, vacuum energy density, equation of state, scale factor
* $J_5^\mu$, $G$ (Newton): axial current (spin density); Newton's constant
* $R_{99}$, $c_{99}$, $M_{\rm b}$, $m$ (pair), $\hbar$: radius with 99 per cent of the mass of a ball of pairs, its coefficient, mass of the ball, mass of a pair, reduced Planck constant
* $\rho_\Lambda$, $N_B$, $N_F$, $c$, $c_{\rm dark}$, $c_{\rm all}$, $\Lambda_*$: observed dark-energy density; numbers of bosonic and fermionic degrees of freedom; vacuum energy in units of $\Lambda^4$ (dark sector; with the Standard Model); cutoff that reproduces $\rho_\Lambda$
* $e_0,\dots,e_7$, $q$, $\mathrm{i},\mathrm{j},\mathrm{k}$, $S$, $\eta$: octonion units, a quaternion and its units, unit bi-quaternion, rapidity

# References

[1] Planck Collaboration, "Planck 2018 results. VI. Cosmological parameters", Astron. Astrophys. 641, A6 (2020).

[2] E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69, 423 (1971).

[3] J. M. Cornwall, R. Jackiw and E. Tomboulis, "Effective action for composite operators", Phys. Rev. D 10, 2428 (1974).

[4] L. N. Oliveira, E. K. U. Gross and W. Kohn, "Density-functional theory for superconductors", Phys. Rev. Lett. 60,
2430 (1988).

[5] S. W. MacDowell and F. Mansouri, Phys. Rev. Lett. 38, 739 (1977).

[6] K. S. Stelle and P. C. West, Phys. Rev. D 21, 1466 (1980).

[7] Y. Nambu and G. Jona-Lasinio, Phys. Rev. 122, 345 (1961).

[8] J. Bardeen, L. N. Cooper and J. R. Schrieffer, Phys. Rev. 108, 1175 (1957).

[9] P. L. Nash, "Identities satisfied by the generators of the Dirac algebra", J. Math. Phys. 25, 204 (1984).

[10] P. L. Nash, "A new spin-1/2 wave equation", J. Math. Phys. 26, 1363 (1985).

[11] P. L. Nash, "On the structure of the split octonion algebra", Nuovo Cimento B 105, 31 (1990).

[12] P. L. Nash, "Second gravity", J. Math. Phys. 51, 042501 (2010).

[13] S. Weinberg, "The cosmological constant problem", Rev. Mod. Phys. 61, 1 (1989).
