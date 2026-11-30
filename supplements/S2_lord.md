---
title: "Lord's gauge theory of gravitation, read and understood"
subtitle: "Supplementary document S2 of PROJECT QuantumGravity (repository qg)"
author: "PROJECT QuantumGravity"
date: "29 November 2026"
---

# 0. What this document does

In 1971 E. A. Lord published a short paper, "General relativity from gauge invariance" [1]. Its idea is simple to
state. The Dirac matrices that appear in the equation of a spinor field can be replaced by other matrices that obey
the same algebraic rules ("a change of representation"). If one allows this change to be different at every point of
space-time, the equation keeps its form only if the ordinary derivative is replaced by a new derivative that contains
extra fields. Lord showed that these extra fields can be read as the potentials of a field of spin 2, and that a
non-linear theory of this field is Einstein's general relativity.

This document

1. defines everything that a reader needs (Sections 1 and 2);
2. re-derives, step by step and in the symbols of this project, every equation of Lord's paper that the project
   uses, with Lord's equation number beside it in the form "[Lord 4.13]" (Sections 3 to 7);
3. reports where an equation of Lord's Section 4, as printed, does not follow from Lord's own definitions, and gives
   the corrected equation (Section 8). These findings were made by three independent programs of this project
   (Section 11);
4. derives the dictionary between Lord's group of changes of representation and the group SL(2,C) of the gauge group
   of the dark spinor, and proves that the two groups and their actions agree (Section 9);
5. summarizes Lord's Sections 2, 3 and 5, which turn the result into Einstein's theory (Section 10).

Lord's paper is copyrighted; it is not reproduced here. All text is written in our own words; the only quotations
are a few words, marked as such.

# 1. Notation of this document

* Space-time indices $\mu,\nu,\rho,\sigma,\lambda=0,1,2,3$ label coordinates $x^\mu$; frame indices $a,b,c,d,e,f=0,1,2,3$
  label four reference vectors at each point. Repeated upper and lower indices are summed over all their values,
  unless the text says otherwise.
* $\eta_{ab}=\eta^{ab}=\mathrm{diag}(1,-1,-1,-1)$ is the metric of flat space-time M31 (three space directions, one
  time direction).
* $\mathbb 1_n$: the $n\times n$ unit matrix. $\sigma_1,\sigma_2,\sigma_3$: the Pauli matrices,
  $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$,
  $\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$.
* $\varepsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, the antisymmetric $2\times2$ matrix.
* ${}^{\rm T}$: transpose; ${}^\dagger$: complex-conjugate transpose; $\mathrm{tr}$: trace (sum of the diagonal
  entries) of a $4\times4$ matrix; $[A,B]=AB-BA$.
* A **Hermitian** matrix is one with $A^\dagger=A$. A **unimodular** matrix is one with determinant 1.
  $\mathrm{SL}(2,\mathbb C)$ is the group of unimodular complex $2\times2$ matrices.
* $\partial_\mu=\partial/\partial x^\mu$.

# 2. The algebraic background (Lord's Section 1)

**Two-component matrices** [Lord 1.1-1.3]. Put $\sigma^a=(\mathbb 1_2,\sigma_1,\sigma_2,\sigma_3)$ and
$\bar\sigma^a=(\mathbb 1_2,-\sigma_1,-\sigma_2,-\sigma_3)$. Then
$$\bar\sigma^a=-\varepsilon\,(\sigma^a)^{\rm T}\varepsilon \qquad\text{[Lord 1.2]}$$
(check: $\varepsilon\varepsilon=-\mathbb 1_2$ gives $\bar\sigma^0=\mathbb 1_2$; and $\varepsilon\sigma_k^{\rm
T}\varepsilon=\sigma_k$ for $k=1,2,3$, verified by multiplying out), and
$$\tfrac12(\sigma^a\bar\sigma^b+\sigma^b\bar\sigma^a)=\eta^{ab}\,\mathbb 1_2 .\qquad\text{[Lord 1.3]}$$

**Lorentz transformations of two-component spinors** [Lord 1.4, 1.8]. Put $\sigma^{ab}=\tfrac12(\sigma^a\bar\sigma^b-
\sigma^b\bar\sigma^a)$. A Lorentz transformation $\Lambda^a{}_b$ (a real matrix with $\Lambda^a{}_c\Lambda^b{}_d
\eta^{cd}=\eta^{ab}$) is represented on two-component spinors by $L\in\mathrm{SL}(2,\mathbb C)$ with
$\Lambda^a{}_b\,L\sigma^bL^\dagger=\sigma^a$; for an infinitesimal $\Lambda^a{}_b=\delta^a_b+\lambda^a{}_b$ one has
$L=\mathbb 1_2+\tfrac14\lambda_{ab}\sigma^{ab}$.

**Dirac matrices** [Lord 1.9-1.16]. Lord's Dirac matrices are
$$\gamma^a=\begin{pmatrix}0&\sigma^a\\ \bar\sigma^a&0\end{pmatrix},\qquad
\gamma^a\gamma^b+\gamma^b\gamma^a=2\eta^{ab}\mathbb 1_4 ,$$
the same matrices as in this project. Two conventions differ or agree as follows:

* Lord's $\gamma_5$ is $-i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(1,1,-1,-1)$ [Lord 1.13]; this project's is
  $+i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(-1,-1,1,1)$. **Lord's $\gamma_5$ is minus ours** (checked by the
  programs).
* Lord's charge-conjugation matrix $C=\mathrm{diag}(\varepsilon,-\varepsilon)$ [Lord 1.14] equals this project's
  $C=i\gamma^2\gamma^0$: in the chiral basis $\gamma^2\gamma^0=\mathrm{diag}(\sigma_2,-\sigma_2)$ and $i\sigma_2=\varepsilon$.

Put $\gamma^{ab}=\tfrac12(\gamma^a\gamma^b-\gamma^b\gamma^a)$ [Lord 1.15]; then $\tfrac12\gamma^{ab}$ generate the
Lorentz transformations of four-component (Dirac) spinors, whose $4\times4$ matrix is
$\mathbb L=\mathrm{diag}\big(L,(L^\dagger)^{-1}\big)$, and $\Lambda^a{}_b\,\mathbb L\gamma^b\mathbb L^{-1}=\gamma^a$
[Lord 1.16].

**Change of representation** [Lord 1.21-1.23]. The equations of free fields keep their form if the Dirac matrices are
replaced by $S\gamma^aS^{-1}$ and the spinor $\psi$ by $S\psi$, for any invertible $4\times4$ matrix $S$. Lord keeps
only the subgroup that preserves the block form: a unimodular $2\times2$ matrix $S$ changes the Pauli matrices by
$\sigma^a\to S\sigma^aS^\dagger$ [Lord 1.22], hence $\bar\sigma^a\to(S^\dagger)^{-1}\bar\sigma^aS^{-1}$ [Lord 1.23],
and acts on Dirac spinors by the $4\times4$ matrix $\mathbb S=\mathrm{diag}\big(S,(S^\dagger)^{-1}\big)$.

# 3. The change of representation made local (Lord 4.1-4.5)

Let the unimodular matrix depend on the point: $S=S(x)$, and
$$\mathbb S(x)=\begin{pmatrix}S(x)&0\\0&[S^\dagger(x)]^{-1}\end{pmatrix}.\qquad\text{[Lord 4.1]}$$
The Pauli matrices become fields $\sigma^a(x)$ that change as
$$\sigma^a(x)\to S(x)\sigma^a(x)S^\dagger(x),\qquad\text{[Lord 4.2]}$$
and one defines $\bar\sigma^a(x)=-\varepsilon[\sigma^a(x)]^{\rm T}\varepsilon$ [Lord 4.3], which then changes as
$\bar\sigma^a\to(S^\dagger)^{-1}\bar\sigma^aS^{-1}$ [Lord 4.4].

*Derivation of 4.4.* For any unimodular $2\times2$ matrix $S$ one has $\varepsilon S^{\rm T}\varepsilon^{-1}=S^{-1}$
(write $S=\begin{pmatrix}p&q\\r&s\end{pmatrix}$ with $ps-qr=1$ and multiply out). With $\varepsilon^{-1}=-\varepsilon$:
$-\varepsilon(S\sigma S^\dagger)^{\rm T}\varepsilon=-\varepsilon\,\bar S\,\sigma^{\rm T}S^{\rm T}\varepsilon
=(\varepsilon\bar S\varepsilon^{-1})(-\varepsilon\sigma^{\rm T}\varepsilon)(\varepsilon^{-1}S^{\rm T}\varepsilon)$
$=(S^\dagger)^{-1}\,\bar\sigma\,S^{-1}$, where $\bar S$ is the complex conjugate of $S$ and
$\varepsilon\bar S\varepsilon^{-1}=(\bar S^{\rm T})^{-1}=(S^\dagger)^{-1}$.

The Dirac matrices built from these fields,
$$\gamma^a(x)=\begin{pmatrix}0&\sigma^a(x)\\ \bar\sigma^a(x)&0\end{pmatrix},\qquad\text{[Lord 4.5]}$$
change as $\gamma^a(x)\to\mathbb S(x)\gamma^a(x)\mathbb S^{-1}(x)$ (multiply the blocks).

**A condition that Lord leaves implicit.** Lord calls the $\sigma^a(x)$ "arbitrary" linearly independent Hermitian
matrix fields. For any Hermitian $2\times2$ matrices, $\sigma^a\bar\sigma^b+\sigma^b\bar\sigma^a$ is a multiple of
$\mathbb 1_2$, namely $2G^{ab}\mathbb 1_2$, where $G^{ab}$ is the symmetric form obtained by polarizing the
determinant ($\sigma\bar\sigma=\det(\sigma)\,\mathbb 1_2$). But $G^{ab}$ equals $\eta^{ab}$ only for special choices;
the programs exhibit four Hermitian matrices for which $G^{ab}\ne\eta^{ab}$. The Dirac matrices $\gamma^a(x)$ obey
the Clifford relation with $\eta^{ab}$, which Lord uses throughout, only if $\sigma^a(x)=S(x)\sigma^aS^\dagger(x)$ for
some unimodular $S(x)$, possibly followed by a constant Lorentz transformation of the index $a$. We adopt this
restriction.

# 4. The covariant derivative of a spinor (Lord 4.6-4.16)

Lord replaces $\partial_\mu$ by derivative operators $d_a$ that obey the Leibniz rule and kill constants [Lord 4.6],
and allows $[d_a,d_b]=X_{ab}{}^cd_c$ [Lord 4.7]; one may take $X_{ab}{}^c=0$ and $d_a=\partial_a$ in flat coordinates.
The free equation $\gamma^a(x)d_a\psi=m\psi$ is not invariant under $\psi\to\mathbb S(x)\psi$, because $d_a$ also
differentiates $\mathbb S(x)$. Lord therefore introduces the derivative [Lord 4.13]
$$\mathcal D_a\psi=d_a\psi-\Sigma_a\psi ,$$
with a $4\times4$ matrix field $\Sigma_a$ for each $a$ (Lord's $\Gamma_a$; we write $\Sigma_a$ because $\Gamma$ is
needed below for the affine connection).

**Derivation of the transformation law of $\Sigma_a$** [Lord 4.14, 4.31]. Require $\mathcal D'_a\psi'=\mathbb S\,
\mathcal D_a\psi$ for $\psi'=\mathbb S\psi$:
$$d_a(\mathbb S\psi)-\Sigma'_a\mathbb S\psi=\mathbb S d_a\psi-\mathbb S\Sigma_a\psi .$$
The left side is $\mathbb S d_a\psi+(d_a\mathbb S)\psi-\Sigma'_a\mathbb S\psi$. Since $\psi$ is arbitrary,
$\Sigma'_a\mathbb S=\mathbb S\Sigma_a+d_a\mathbb S$, that is
$$\boxed{\ \Sigma_a\ \to\ \mathbb S\Sigma_a\mathbb S^{-1}+(d_a\mathbb S)\,\mathbb S^{-1}\ } .$$
(For a Lorentz rotation of the frame index, the derivative index also turns: $\Sigma_a\to(\Lambda^{-1})^b{}_a[\,\mathbb
L\Sigma_b\mathbb L^{-1}+(d_b\mathbb L)\mathbb L^{-1}]$.) Lord prints the inhomogeneous term as
$\mathbb S\,d_a\mathbb S^{-1}$; read as a product of matrices this equals $-(d_a\mathbb S)\mathbb S^{-1}$, the opposite
sign (Section 8, finding F2).

**The Yang-Mills fields $a_{abc}$** [Lord 4.15]. Lord expands
$$\Sigma_a=\tfrac12 g_{\rm L}\,a_{abc}\,\gamma^{bc},\qquad a_{abc}=-a_{acb},$$
with a coupling constant $g_{\rm L}$ (Lord's $g$). *Inverting the expansion.* With
$\mathrm{tr}(\gamma_{bc}\gamma^{de})=-4(\delta_b^d\delta_c^e-\delta_b^e\delta_c^d)$ (from
$\mathrm{tr}(\gamma^a\gamma^b\gamma^c\gamma^d)=4(\eta^{ab}\eta^{cd}-\eta^{ac}\eta^{bd}+\eta^{ad}\eta^{bc})$), one gets
$$\mathrm{tr}(\gamma_{bc}\Sigma_a)=-4g_{\rm L}\,a_{abc},\qquad a_{abc}=-\frac{1}{4g_{\rm L}}\mathrm{tr}(\gamma_{bc}\Sigma_a)
.$$
Inserting the transformation of $\Sigma_a$ (and noting that $\gamma_{bc}$ itself changes to $\mathbb S\gamma_{bc}\mathbb
S^{-1}$, so the homogeneous part leaves $a_{abc}$ unchanged) gives
$$\boxed{\ a_{abc}\ \to\ a_{abc}-\frac{1}{4g_{\rm L}}\,\mathrm{tr}\big[\gamma'_{bc}\,(d_a\mathbb S)\,\mathbb S^{-1}\big]\ },
\qquad \gamma'_{bc}=\mathbb S\gamma_{bc}\mathbb S^{-1}. \qquad\text{[Lord 4.16, 4.32 corrected]}$$
Lord prints $-\frac1{g_{\rm L}}\mathrm{tr}[\gamma_{bc}\,\mathbb S\,d_a\mathbb S^{-1}]$, which differs by the factor $-4$
(finding F3).

# 5. Vectors, the coefficients of the frame connection, and the constancy of the Dirac matrices (Lord 4.17-4.25)

For a vector with frame indices Lord defines [Lord 4.17, 4.18]
$\mathcal D_av_b=d_av_b-\mathcal C_{ba}{}^ev_e$ and $\mathcal D_av^b=d_av^b+\mathcal C_{ea}{}^bv^e$ (Lord's $C$; the
first lower index is the slot of the vector, the second the direction of differentiation), and requires that the Dirac
matrices be covariantly constant [Lord 4.19]:
$$\mathcal D_a\gamma_b=d_a\gamma_b-[\Sigma_a,\gamma_b]-\mathcal C_{ba}{}^e\gamma_e=0 .$$

**Derivation of $\mathcal C$.** (i) $[\gamma^{cd},\gamma_b]=2(\gamma^c\delta^d_b-\gamma^d\delta^c_b)$ (from the Clifford
relation), so $[\Sigma_a,\gamma_b]=\tfrac12g_{\rm L}a_{acd}[\gamma^{cd},\gamma_b]=g_{\rm L}(a_{acb}\gamma^c-
a_{abd}\gamma^d)=-2g_{\rm L}\,a_{ab}{}^{e}\gamma_e$. (ii) $d_a\gamma_b$ is a combination of the $\gamma_e$ (the
programs verify this, for $\gamma^a(x)=\mathbb S(x)\gamma^a\mathbb S(x)^{-1}$); since $\mathrm{tr}(\gamma_b\gamma^e)
=4\delta_b^e$, its coefficient on $\gamma_e$ is $\tfrac14\mathrm{tr}[(d_a\gamma_b)\gamma^e]$. Hence
$$\boxed{\ \mathcal C_{ba}{}^{e}=2g_{\rm L}\,a_{ab}{}^{e}+\tfrac14\,\mathrm{tr}\big[(d_a\gamma_b)\gamma^e\big]\ }.
\qquad\text{[Lord 4.20 corrected]}$$
Lord prints $g_{\rm L}a_{ab}{}^e+\tfrac12\mathrm{tr}[(d_a\gamma_b)\gamma^e]$; both coefficients differ (finding F4).

**Antisymmetry and trace** [Lord 4.24, 4.25]. Lowering $e$ with $\eta$, $\mathcal C_{bae}=-\mathcal C_{eab}$: the first
term is antisymmetric because $a_{abe}=-a_{aeb}$; the second because $\eta_{be}=\tfrac14\mathrm{tr}(\gamma_b\gamma_e)$
is constant, so $\mathrm{tr}[(d_a\gamma_b)\gamma_e]=-\mathrm{tr}[\gamma_b\,d_a\gamma_e]$. Consequently
$\mathcal C_{fe}{}^f=0$, and the totally antisymmetric symbol is covariantly constant, $\mathcal D_e\epsilon_{abcd}=
\mathcal C_{fe}{}^f\epsilon_{abcd}=0$. The programs confirm both statements for the corrected $\mathcal C$.

# 6. Reference vectors, the metric and the affine connection (Lord 4.33-4.44)

Lord introduces at every point four real, linearly independent **reference vectors** $e_a{}^\mu(x)$ (Lord's
$h_a^\mu$; today called the tetrad, or vierbein) [Lord 4.33], and defines [Lord 4.34-4.36]
$$g^{\mu\nu}=e_a{}^\mu e^{a\nu},\qquad v_a=e_a{}^\mu v_\mu,\qquad \eta_{ab}=e_a{}^\mu e_{b\mu}.$$
The metric $g_{\mu\nu}$ is the inverse of $g^{\mu\nu}$. Requiring the covariant derivative of the reference vectors to
vanish defines the **affine connection** $\Gamma_{\mu\nu}{}^{\rho}$ [Lord 4.37]:
$$\mathcal D_ae_b{}^\rho=d_ae_b{}^\rho-\mathcal C_{ba}{}^\rho+\Gamma_{ba}{}^\rho=0,$$
with $\mathcal C_{ba}{}^\rho=\mathcal C_{ba}{}^ee_e{}^\rho$ and $\Gamma_{ba}{}^\rho=e_b{}^\mu e_a{}^\nu\Gamma_{\mu\nu}
{}^\rho$. (Lord prints "$d_ah_a^\rho$", a misprint for $d_ah_b^\rho$.) For vectors with space-time indices
$$\mathcal D_\nu v^\rho=\partial_\nu v^\rho+\Gamma_{\mu\nu}{}^\rho v^\mu,\qquad \mathcal D_\nu v_\rho=\partial_\nu
v_\rho-\Gamma_{\rho\nu}{}^\sigma v_\sigma .\qquad\text{[Lord 4.38]}$$
(Lord prints $D_av^\mu=d_av^\rho+\Gamma_{\mu a}{}^\rho v^\mu$, whose free indices do not match; the version above is
the one consistent with 4.37.) **Convention:** in $\Gamma_{\mu\nu}{}^\rho$ the first index is the slot of the vector and
the second the direction of differentiation.

**Torsion and the symmetric part** [Lord 4.43, 4.44]. The **torsion** is $T_{\mu\nu}{}^\rho=\Gamma_{\mu\nu}{}^\rho-
\Gamma_{\nu\mu}{}^\rho$. From $\mathcal D_\nu g_{\rho\sigma}=0$ (which follows from 4.34 and the constancy of $\eta_{ab}$)
one solves for the symmetric part:
$$\tfrac12(\Gamma_{\mu\nu}{}^\rho+\Gamma_{\nu\mu}{}^\rho)=\tfrac12g^{\rho\sigma}\big(\partial_\nu g_{\sigma\mu}
+\partial_\mu g_{\nu\sigma}-\partial_\sigma g_{\mu\nu}+T_{\nu\sigma\mu}+T_{\mu\sigma\nu}\big).\qquad\text{[Lord 4.43]}$$
*Derivation.* Write the metricity condition three times with the indices permuted cyclically, add two and subtract the
third (as for the Christoffel symbols), and express the antisymmetric parts through $T$. The programs solve the 128
linear equations (64 of metricity, 64 of torsion) for the 64 components of $\Gamma$ at a point, for a given metric and a
given torsion, and confirm Lord's formula exactly. When $T=0$ the right side is the Christoffel symbol.

# 7. Curvature (Lord 4.45-4.48)

For a covector,
$$[\mathcal D_\mu,\mathcal D_\nu]v_\rho=R_{\mu\nu\rho}{}^\sigma v_\sigma+T_{\mu\nu}{}^\sigma\mathcal D_\sigma v_\rho,
\qquad\text{[Lord 4.45]}$$
$$R_{\mu\nu\rho}{}^\sigma=\partial_\nu\Gamma_{\rho\mu}{}^\sigma-\partial_\mu\Gamma_{\rho\nu}{}^\sigma+\Gamma_{\rho\mu}
{}^\lambda\Gamma_{\lambda\nu}{}^\sigma-\Gamma_{\rho\nu}{}^\lambda\Gamma_{\lambda\mu}{}^\sigma .\qquad\text{[Lord 4.46]}$$
*Derivation.* $\mathcal D_\mu(\mathcal D_\nu v_\rho)=\partial_\mu W_{\nu\rho}-\Gamma_{\nu\mu}{}^\sigma W_{\sigma\rho}
-\Gamma_{\rho\mu}{}^\sigma W_{\nu\sigma}$ with $W_{\nu\rho}=\mathcal D_\nu v_\rho$; antisymmetrize in $\mu\nu$; the
second derivatives of $v$ cancel; the terms with $\Gamma_{\nu\mu}{}^\sigma-\Gamma_{\mu\nu}{}^\sigma=-T_{\mu\nu}{}^\sigma$
give the torsion term; the rest is $R$. The programs confirm 4.45 with 4.46 exactly as printed.

For a spinor, $\mathcal D_\mu\psi=\partial_\mu\psi-\Sigma_\mu\psi$ with $\Sigma_\mu=e^a{}_\mu\Sigma_a$, the same
computation gives
$$[\mathcal D_\mu,\mathcal D_\nu]\psi=\Omega_{\mu\nu}\psi+T_{\mu\nu}{}^\sigma\mathcal D_\sigma\psi,\qquad
\Omega_{\mu\nu}=\partial_\nu\Sigma_\mu-\partial_\mu\Sigma_\nu+[\Sigma_\mu,\Sigma_\nu].\qquad\text{[Lord 4.47, 4.48, right side]}$$
**The relation between $\Omega$ and $R$.** Lord writes the left side of 4.48 as $\tfrac12R_{\mu\nu\alpha\beta}
\gamma^{\alpha\beta}$. We derive the coefficient. With a tetrad $e^a{}_\mu$ and a **spin connection**
$\omega_{\mu ab}=-\omega_{\mu ba}$, define the affine connection by the tetrad condition
$\partial_\mu e^a{}_\rho+\omega_\mu{}^a{}_be^b{}_\rho-\Gamma_{\rho\mu}{}^\sigma e^a{}_\sigma=0$. The Dirac matrices with a
space-time index, $\gamma_\rho=e^a{}_\rho\gamma_a$ (constant $\gamma_a$), are covariantly constant,
$\partial_\mu\gamma_\rho-[\Sigma_\mu,\gamma_\rho]-\Gamma_{\rho\mu}{}^\sigma\gamma_\sigma=0$, if and only if
$$\Sigma_\mu=-\tfrac14\,\omega_{\mu ab}\gamma^{ab}$$
(up to a multiple of $\mathbb 1_4$; the programs find the coefficient $-\tfrac14$). Then the commutator of the
covariant derivatives on the constant $\gamma_\rho$ vanishes, which gives $[\Omega_{\mu\nu},\gamma_\rho]=
-R_{\mu\nu\rho}{}^\sigma\gamma_\sigma$, and therefore
$$\boxed{\ \Omega_{\mu\nu}=\tfrac14\,R_{\mu\nu\rho\sigma}\,\gamma^{\rho\sigma}\quad\text{(sum over all }\rho,\sigma)\ }
=\tfrac12\sum_{\rho<\sigma}R_{\mu\nu\rho\sigma}\gamma^{\rho\sigma}.$$
Lord's factor $\tfrac12$ is correct only if his sum runs over $\rho<\sigma$; with the summation convention that Lord
uses everywhere else it should be $\tfrac14$ (finding F5). The programs verify the coefficient $\tfrac14$ (and that
$\tfrac12$ fails) for a polynomial tetrad and spin connection.

# 8. Findings: where the printed equations of Section 4 do not follow from Lord's definitions

All findings below were made by the three programs of Section 11 (each checks every statement independently); none is
taken from another source.

| no. | Lord's equation | as printed | what follows from Lord's definitions |
|:--|:--|:----|:----|
| F1 | 4.2 | $\sigma^a(x)$ arbitrary Hermitian | the Clifford relation with $\eta^{ab}$ requires $\sigma^a(x)=S(x)\sigma^aS^\dagger(x)$ (up to a constant Lorentz rotation); arbitrary Hermitian matrices give a metric $G^{ab}\neq\eta^{ab}$ |
| F2 | 4.14, 4.31 | $\Sigma_a\to\mathbb S\Sigma_a\mathbb S^{-1}+\mathbb S\,d_a\mathbb S^{-1}$ | $\Sigma_a\to\mathbb S\Sigma_a\mathbb S^{-1}+(d_a\mathbb S)\mathbb S^{-1}$; the printed term has the opposite sign and does not make $\mathcal D_a\psi$ covariant |
| F3 | 4.16, 4.32 | $a_{abc}\to a_{abc}-\frac1{g_{\rm L}}\mathrm{tr}[\gamma_{bc}\mathbb S d_a\mathbb S^{-1}]$ | $a_{abc}\to a_{abc}-\frac1{4g_{\rm L}}\mathrm{tr}[\gamma'_{bc}(d_a\mathbb S)\mathbb S^{-1}]$ (factor $-4$; $\gamma'_{bc}$ the transformed matrices) |
| F4 | 4.20 | $\mathcal C_{ba}{}^e=g_{\rm L}a_{ab}{}^e+\tfrac12\mathrm{tr}[(d_a\gamma_b)\gamma^e]$ | $\mathcal C_{ba}{}^e=2g_{\rm L}a_{ab}{}^e+\tfrac14\mathrm{tr}[(d_a\gamma_b)\gamma^e]$ |
| F5 | 4.47, 4.48 | $\tfrac12R_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}$ | $\tfrac14R_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}$ with the sum over all $\alpha,\beta$ (Lord's $\tfrac12$ holds only for $\alpha<\beta$) |
| F6 | 4.37, 4.38 | $d_ah_a^\rho$; $D_av^\mu=d_av^\rho+\Gamma_{\mu a}{}^\rho v^\mu$ | misprints of indices (found by reading): $d_ae_b{}^\rho$; $\mathcal D_\nu v^\rho=\partial_\nu v^\rho+\Gamma_{\mu\nu}{}^\rho v^\mu$ |

Equations verified exactly as printed: 4.3, 4.4, 4.5, 4.15 (as a definition), 4.24, 4.25 (with the corrected
$\mathcal C$), 4.43, 4.45, 4.46, and the right side of 4.48. **None of the findings changes Lord's conclusions**: they are
signs and numerical factors inside intermediate formulas; the structure (a local SL(2,C) gauge field whose
non-linear completion is the affine connection of a curved space-time) is unaffected.

# 9. The association with the SL(2,C) of the gauge group of the dark spinor

The gauge group of the dark spinor contains SL(2,C) as the Lorentz part of its non-compact factor SU(2,2): the six
generators $L_{ab}=\tfrac14[\gamma_a,\gamma_b]=\tfrac12\gamma_{ab}$ acting on the four Dirac components. On the space-time
M31 the same group acts through the complexified quaternions ("bi-quaternions"): a point is the Hermitian matrix
$X=x^a\sigma_a$ (with $\sigma_0=\mathbb 1_2$), and a unit bi-quaternion, represented by $S\in\mathrm{SL}(2,\mathbb C)$,
acts by $X\to SXS^\dagger$; since $\det(SXS^\dagger)=\det X=(x^0)^2-|\vec x|^2$, this is a Lorentz transformation.

**Dictionary, object by object.**

| object | Lord | this project |
|:--|:--|:--|
| group element | unimodular $S(x)$, $4\times4$ $\mathbb S=\mathrm{diag}(S,(S^\dagger)^{-1})$ | element $\exp(\tfrac12\theta^{ab}L_{ab})$ of the SL(2,C) of the gauge group |
| action on M31 | $\sigma^a\to S\sigma^aS^\dagger$ (change of the basis of Hermitian matrices) | $X\to SXS^\dagger$ (Lorentz transformation of a point) |
| action on a Dirac spinor | $\psi\to\mathbb S\psi$ | $\Upsilon\to\exp(\tfrac12\theta^{ab}L_{ab})\Upsilon$ on the spinor index |
| Dirac matrices | $\gamma^a(x)=\mathbb S\gamma^a\mathbb S^{-1}$, field-dependent | constant $\gamma^a$ |
| connection | $\Sigma_a=\tfrac12g_{\rm L}a_{abc}\gamma^{bc}$ | gauge field of SL(2,C): $\Sigma_\mu=-\tfrac14\omega_{\mu ab}\gamma^{ab}$ |
| frame | reference vectors $h_a^\mu$ | tetrad $e_a{}^\mu$ |
| $\gamma_5$ | $-i\gamma^0\gamma^1\gamma^2\gamma^3$ | $+i\gamma^0\gamma^1\gamma^2\gamma^3$ (opposite sign) |

**Theorem (the two groups and their actions agree).** (a) For every unimodular $S$, the matrix $\mathbb S=\mathrm{diag}
(S,(S^\dagger)^{-1})$ is the image of an element of the SL(2,C) generated by the $L_{ab}$, and every such image has
this form. (b) Lord's change of representation $(\psi,\gamma^a)\to(\mathbb S\psi,\mathbb S\gamma^a\mathbb S^{-1})$ at
fixed coordinates is equivalent to the Lorentz transformation $(\psi,\gamma^a)\to(\mathbb S\psi,\gamma^a)$ combined with
the rotation $\Lambda$ of the frame index defined by $S\sigma^aS^\dagger=(\Lambda^{-1})^a{}_b\sigma^b$.

*Proof.* (a) In the chiral basis, with upper indices, $\tfrac12\gamma^0\gamma^k=\tfrac12\mathrm{diag}(-\sigma_k,\sigma_k)$
and $\tfrac12\gamma^j\gamma^k=-\tfrac i2\epsilon_{jkl}\mathrm{diag}(\sigma_l,\sigma_l)$ for $j\ne k$ ($j,k,l=1,2,3$;
$\epsilon_{123}=1$). Hence every real combination of the six generators has the form $\mathrm{diag}(A,-A^\dagger)$,
where $A$ is a traceless complex $2\times2$ matrix, and every traceless complex $A$ arises (six real parameters fill the
six real dimensions of these matrices). Exponentiating, $\exp\mathrm{diag}(A,-A^\dagger)=\mathrm{diag}\big(e^A,
(e^{A^\dagger})^{-1}\big)=\mathrm{diag}\big(S,(S^\dagger)^{-1}\big)$ with $S=e^A$ unimodular; every unimodular $S$ is a
product of such exponentials, because SL(2,C) is connected. (b) Because $S\sigma^aS^\dagger$ is again Hermitian, it is a
real combination $(\Lambda^{-1})^a{}_b\sigma^b$, and $\Lambda$ is a Lorentz matrix because the map $X\to SXS^\dagger$
preserves $\det X$. Then $\mathbb S\gamma^a\mathbb S^{-1}=(\Lambda^{-1})^a{}_b\gamma^b$ (from the block form, since
$\bar\sigma^a$ depends linearly on $\sigma^a$), so the changed matrices are a rotation of the constant ones, and the
equation $\gamma^a\mathcal D_a\psi=m\psi$ in Lord's variables equals the same equation with constant $\gamma^a$, the
transformed spinor, and the rotated frame index. $\square$

**Consequence for the project.** Lord's local group of changes of representation is, in the gauge where the Dirac
matrices are constant (Lord's "special gauge" of his Section 5), exactly the local Lorentz group SL(2,C) acting on the
spinor index of the dark spinor together with the frame index of the tetrad. Its connection is the SL(2,C) part of the
gauge field of the non-compact factor of the gauge group of the dark spinor. The coupling of the dark spinor to
gravitation is therefore its covariant derivative with $\Sigma_\mu=-\tfrac14\omega_{\mu ab}\gamma^{ab}$, in a curved
space-time whose tangent space at each point is identified with M31 by the tetrad. That coupling, its field equations,
the energy-momentum tensor and Einstein's equations, are the subject of the document on the gravitational coupling of
the dark spinor.

# 10. Lord's Sections 2, 3 and 5 in brief

These sections are summarized, not re-derived, because the project does not use their equations.

* **Section 2.** For zero mass, Lord writes the free fields of spin 1 and spin 2 of Bargmann and Wigner as tensors:
  spin 1 gives Maxwell's equations; spin 2 gives a real four-index tensor with the symmetries of the Riemann tensor,
  traceless, whose "potentials" obey equations of the same form as the linearized Einstein equations, exactly, in flat
  space-time.
* **Section 3.** With a source ("current") for the spin-2 field, Lord constructs a modified tensor from which potentials
  can still be defined, and shows that the equations take the form of the linearized Einstein equations with a source.
* **Section 5.** In the special gauge with constant Dirac matrices, Lord takes the limit in which his coupling constant
  goes to zero together with the reference vectors becoming $\delta_a^\mu+g_{\rm L}a_a{}^\mu$, so that the metric becomes
  $\eta_{\mu\nu}+g_{\rm L}A_{\mu\nu}$. He identifies the fields $a_{abc}$ with the potentials of the spin-2 field and the
  Riemann tensor with $(g_{\rm L}/2)$ times the spin-2 field strength; vanishing torsion is required. The condition that
  the massless spin-2 spinor be left-handed in his sense gives Einstein's equations in empty space, $R_{\mu\nu}=0$; with
  matter, $R_{\mu\nu}-\tfrac12g_{\mu\nu}R$ equals a multiple of a symmetric tensor that he identifies with the
  energy-momentum tensor of matter. Lord contrasts his approach, which uses field equations rather than a Lagrangian,
  with that of Sciama, whose Lagrangian $hR$ with independent tetrad and connection produces torsion in the presence of
  spin.

# 11. Programs and their reports

Three programs check every statement of Sections 2 to 9 that a computation decides; each prints one line per check and
a verdict. They use Lord's conventions, polynomial fields with rational coefficients, and exact arithmetic.

* **Rust** (exact 2-jets: value, first and second derivatives at a point), in the folder `code/rust/qg_lord`. From
  `code/rust`: `cargo run --release -p qg_lord -- ../../reports/lord_rust.txt`.
* **Python** (an independent route: whole polynomials, polynomial inverses), from the top folder:
  `python3 code/python/check_lord.py reports/lord_python.txt`.
* **Wolfram Language** (symbolic, including a check with a fully general connection and covector), run with
  WolframScript on the author's computer: `wolframscript -file code/wolfram/check_lord.wls` from the top folder.

The report of the Rust program:

```text
qg_lord: Lord's Section 4 against Lord's definitions (exact 2-jets)
R01 (4.3) gives sigma-bar = (1, -sigma): PASS (Lord's sigma^a)
R02 (4.4)-(4.5) transformation laws, as jets: PASS (value, first and second derivatives)
R03 arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta: PASS (G row 1 = (1, 1, 7/2, -3/2))
R04 (1.13) Lord's gamma5 = diag(1,1,-1,-1): PASS (opposite sign to the project's gamma5)
R05 (4.31) as printed not covariant; + (d S) S^-1 covariant: PASS (printed false, corrected true)
R06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc: PASS (64 components)
R07 (4.32) as printed wrong; -(1/(4g)) tr[gamma'_bc (d S) S^-1] right: PASS (a' rebuilds Gamma': true, corrected law: true, printed law: false)
R08 (4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs: PASS (projection exact: true, corrected: true, printed: false)
R09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0: PASS (for the C of R08)
R10 (4.43) symmetric part of a metric connection with torsion, as printed: PASS (unique solution; last index lowered)
R11 (4.45)-(4.46) as printed: PASS (polynomial connection and covector, 64 components)
R12 (4.47)-(4.48): Gamma_mu = -(1/4) omega gamma; curvature factor 1/4 with the full sum: PASS (D gamma = 0: true, factor 1/4: true, factor 1/2 fails: true)
verdict: 12 of 12 checks pass: ALL PASS
```

The report of the Python program:

```text
check_lord.py: Lord's Section 4 against Lord's definitions (exact polynomials)
P01 (4.3) gives sigma-bar = (1, -sigma): PASS (Lord's sigma^a)
P02 (4.4)-(4.5) transformation laws, as polynomial identities: PASS (det S = 1, adjugate inverses)
P03 arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta: PASS (G row 1 = ['1', '1', '7/2', '-3/2'])
P04 (1.13) Lord's gamma5 = diag(1,1,-1,-1): PASS (opposite sign to the project's gamma5)
P05 (4.31) as printed not covariant; + (d S) S^-1 covariant: PASS (printed False, corrected True)
P06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc: PASS (64 components at a rational point)
P07 (4.32) as printed wrong; -(1/(4g)) tr[gamma'_bc (d S) S^-1] right: PASS (rebuilt True, corrected True, printed False)
P08 (4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs: PASS (projection exact True, corrected True, printed False)
P09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0: PASS (for the C of P08)
P10 (4.43) symmetric part of a metric connection with torsion, as printed: PASS (unique solution)
P11 (4.45)-(4.46) as printed, as polynomial identities: PASS (64 components)
P12 (4.47)-(4.48): Gamma_mu = -(1/4) omega gamma; curvature factor 1/4 with the full sum: PASS (D gamma = 0 True, factor 1/4 True, factor 1/2 fails True)
verdict: 12 of 12 checks pass: ALL PASS
```

The report of the Wolfram Language program:

```text
check_lord.wls: Lord's Section 4 against Lord's definitions (15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026))
L01 (4.3) gives sigma-bar = (1, -sigma): PASS (Lord's sigma^a)
L02 (4.4)-(4.5) transformation laws: PASS (S(x) a polynomial unimodular 2x2 matrix)
L03 arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta: PASS (G = {{1, 1, 7/2, -3/2}, {1, -1, 1/2, 1/2}, {7/2, 1/2, 3, 3/2}, {-3/2, 1/2, 3/2, -4}})
L04 (1.13) Lord's gamma5 = diag(1,1,-1,-1): PASS (opposite sign to the project's gamma5)
L05 (4.31) printed not covariant; +(d S) S^-1 covariant: PASS (printed covariant: False, corrected covariant: True)
L06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc: PASS (64 components at a rational point)
L07 (4.32) printed wrong; -(1/(4g)) tr[gamma_bc (d S) S^-1] right: PASS (a' recovered from Gamma': True)
L08 (4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs: PASS (projection exact: True)
L09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0: PASS (for the C of L08)
L10 (4.43) symmetric part of the connection, as printed: PASS (unique solution; last index lowered)
L11 (4.45)-(4.46) as printed: PASS (general symbolic connection and covector)
L12 (4.47)-(4.48): Gamma_mu = -(1/4) omega gamma, curvature factor 1/4 (full sum): PASS (D gamma = 0: True; factor 1/2 with the full sum fails)
verdict: 12 of 12 checks pass: ALL PASS
```

# 12. Symbols used in this document

| symbol | meaning |
|:--|:----------|
| $\mu,\nu,\rho,\sigma,\lambda$ | space-time (coordinate) indices 0..3 |
| $a,b,c,d,e,f$ | frame indices 0..3 |
| $j,k,l$ | space indices 1..3 (Section 9) |
| $x^\mu$, $\partial_\mu$ | coordinates; partial derivative |
| $\eta_{ab}$ | metric of M31, $\mathrm{diag}(1,-1,-1,-1)$ |
| $\mathbb 1_n$, $\sigma_k$, $\varepsilon$ | unit matrix; Pauli matrices; antisymmetric $2\times2$ matrix |
| $\sigma^a$, $\bar\sigma^a$, $\sigma^{ab}$ | $(\mathbb 1_2,\sigma_k)$, $(\mathbb 1_2,-\sigma_k)$, $\tfrac12(\sigma^a\bar\sigma^b-\sigma^b\bar\sigma^a)$ |
| $\Lambda^a{}_b$, $\lambda_{ab}$ | Lorentz matrix; its infinitesimal parameters |
| $L$, $\mathbb L$ | two- and four-component spinor representation of a Lorentz transformation |
| $\gamma^a$, $\gamma^{ab}$, $\gamma_5$ | Dirac matrices, $\tfrac12[\gamma^a,\gamma^b]$, chirality matrix |
| $C$ | charge-conjugation matrix |
| $S(x)$, $\mathbb S(x)$, $\bar S$ | unimodular $2\times2$ change of representation; $\mathrm{diag}(S,(S^\dagger)^{-1})$; complex conjugate of $S$ |
| $p,q,r,s$ | entries of a $2\times2$ matrix (Section 3 only) |
| $G^{ab}$ | the symmetric form of arbitrary Hermitian $\sigma^a$ (finding F1) |
| $d_a$, $X_{ab}{}^c$ | Lord's derivative operators and their commutator coefficients |
| $\psi$, $m$ | a Dirac spinor field and its mass (Lord's Bargmann-Wigner equation) |
| $\mathcal D_a$, $\mathcal D_\mu$ | covariant derivatives |
| $\Sigma_a$, $\Sigma_\mu$ | spinor connection (Lord's $\Gamma_a$) |
| $g_{\rm L}$, $a_{abc}$ | Lord's coupling constant and Yang-Mills fields of the local SL(2,C) |
| $\gamma'_{bc}$ | $\mathbb S\gamma_{bc}\mathbb S^{-1}$ |
| $\mathcal C_{ba}{}^e$ | connection coefficients for frame vectors (Lord's $C$) |
| $\epsilon_{abcd}$, $\epsilon_{jkl}$ | totally antisymmetric symbols ($\epsilon_{0123}=1$, $\epsilon_{123}=1$) |
| $v_a$, $v^\mu$, $v_\rho$ | vector fields |
| $e_a{}^\mu$, $e^a{}_\mu$ | tetrad (Lord's reference vectors $h_a^\mu$) and its inverse |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | metric of the curved space-time and its inverse |
| $\Gamma_{\mu\nu}{}^\rho$ | affine connection (first index: slot; second: direction) |
| $T_{\mu\nu}{}^\rho$ | torsion $\Gamma_{\mu\nu}{}^\rho-\Gamma_{\nu\mu}{}^\rho$ |
| $W_{\nu\rho}$ | $\mathcal D_\nu v_\rho$ (Section 7 only) |
| $R_{\mu\nu\rho}{}^\sigma$ | curvature tensor (Lord 4.46) |
| $\Omega_{\mu\nu}$ | curvature of the spinor connection |
| $\omega_{\mu ab}$ | spin connection |
| $X$, $x^a$ | a point of M31 as a Hermitian matrix, and its coordinates |
| $L_{ab}$, $\theta^{ab}$, $A$ | Lorentz generators of the gauge group, their parameters, a traceless $2\times2$ matrix |
| $\Upsilon$ | the dark spinor (its spinor index) |
| $A_{\mu\nu}$, $a_a{}^\mu$ | (Section 10) Lord's spin-2 potentials and the deviation of the reference vectors |
| $R_{\mu\nu}$, $R$ | (Section 10) Ricci tensor and scalar curvature |

# References

[1] E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69, 423 (1971).

[2] M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory* (Addison-Wesley, Reading, 1995),
Chapter 3.

[3] D. W. Sciama, "On the analogy between charge and spin in general relativity", in *Recent Developments in General
Relativity* (Pergamon, Oxford, 1962), p. 415.

[4] T. W. B. Kibble, "Lorentz invariance and the gravitational field", J. Math. Phys. 2, 212 (1961).
