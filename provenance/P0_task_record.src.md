---
title: "Task record (provenance P0) of PROJECT QuantumGravity, repository qg"
subtitle: "The author's task in plain words; every decision, deviation and error, with the time read from the clock"
author: "PROJECT QuantumGravity"
date: "started 29 November 2026"
---

# 1. What this record is

This record is the provenance of the whole project: it states the author's task, and records, for every delivery, what
was done, why, what was checked, and every error found and how it was repaired. Every time in it was read from the
clock of the author's computer, in Pacific Standard Time (PST, which is UTC minus 8 hours).

# 2. The task, in plain words

The author (Patrick Lee Nash, Ph.D.) asked on 29 November 2026 for the following, items [1] to [8]; short quotations are
the author's words.

* **[1] The dark spinor.** Define on M31 (the flat space-time with three space directions and one time direction) a
  spinor field called the "dark spinor": a quantized fermion field with 4 spinor components, each component a
  complex-valued Grassmann (anticommuting) operator; massive ("although the mass may be set to 0") and
  self-interacting.
* **[2] The gauge group.** A gauge group under which the dark spinor transforms, the direct product of a compact Lie
  group named cg and a "non-unitary non-compact Lie group" named ncg "that contains the Poincare group" (the Poincare
  group is the group of the translations and the Lorentz transformations of M31).
* **[3] The self-interaction and its symmetry breaking.** Find cg, ncg and a potential Vds for the dark spinor, with
  quadratic and quartic terms, that exhibits spontaneous symmetry breaking: the gauge group must break to
  SL(2,C) x UNK x U(1)_custodial, where UNK is a group to be determined and U(1)_custodial is a custodial symmetry
  that protects the mass of a spin-1 gauge boson that appears through a Higgs mechanism. The new gauge boson must
  mediate the pairing of two dark spinors and their condensation to a spin-zero (S = 0) boson field, "the superfluid
  solution". It is named the zeugon.
* **[4] Three methods.** Describe the condensation, mediated by the zeugon, by the method of Cornwall, Jackiw and
  Tomboulis (CJT; Phys. Rev. D 10, 2428 (1974)), by the Hubbard-Stratonovich (HS) transformation, and by the
  Kohn-Sham (KS) method of density functional theory; compute the ground state, the first excited state and the gap.
* **[5] Effective field equations and Lagrangians.** Change the potential (and the parameters of HS and the potential of
  KS) until all three methods admit the superfluid solution; then define the effective Lagrangians of the three
  methods, split each into a kinetic and a potential part, compute them in the Wolfram Language, in Rust and in Python,
  with figures. The Wolfram programs must run with WolframScript and Wolfram on the author's computer.
* **[6] The effective potential Veff.** Identify the effective potential of the superfluid solution; it must also show
  spontaneous symmetry breaking; break the symmetry, find the vectors that become massive through a second Higgs
  mechanism, the evolution of the superfluid solution, the surviving symmetry group, and all identifications of dark
  matter and dark energy with the fields that become massive.
* **[7] Lord's paper.** Read E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69, 423
  (1971) (the author's copy; it is copyrighted and is never committed); write the document "Lord's gauge theory of
  gravitation, read and understood"; check every equation of its Section 4 with programs; associate Lord's group of
  the changes of representation of the Dirac matrices with the SL(2,C) of the gauge group; couple the dark spinor to
  gravitation (covariant derivative, curved space-time, energy-momentum tensor, Einstein's equations, the flat
  Friedmann-Lemaitre-Robertson-Walker universe and one static example, torsion).
* **[8] The article.** The research article "Toward Quantum Gravity" for Physical Review D (REVTeX 4.2, two columns,
  table of contents), with appendices "Definitions" and "Symbols", worked examples of every technical object,
  generous supplementary documents, figures, a Data Availability statement, a cover letter and a file of submission
  information. Never log in to the server of the American Physical Society and never submit anything.

The rules of the author that bind every file (the author's "HARD RULES"): write for clever first-year Ph.D. students
who do not know the solution; never lie and never take shortcuts; every document in Markdown, LaTeX and PDF; every
file complete in itself (no file refers the reader to another, the README excepted); push every completed object at
once; commented source code for every computed value, executed as a check; one meaning for every symbol.

# 3. Decisions

| no. | time (PST) | decision | reason |
|:--|:--|:------|:------|
| D1 | 29 Nov 2026, 18:50 | The project lives in the folder qg on the author's computer, with the repository `https://github.com/once-ere/qg.git` (branch main), which held one commit (the license) | the author named the repository on 29 Nov 2026 |
| D2 | 29 Nov 2026, 18:50 | Every file that was in the folder before this record (notebooks, published papers as PDF, the author's private text files, the author's `.gitignore`, and the earlier context files) is an input of the author: it is listed in the local exclusion file of git and is never committed | the author's rule on input files; Lord's paper is copyrighted |
| D3 | 29 Nov 2026, 18:50 | The checksum SHA-256 of the author's copy of Lord's paper was computed and equals the value that the author gave (printed below the table) | the author asked for this check |

| D4 | 29 Nov 2026, 19:01 | ncg = SU(2,2), the group of $4\times4$ complex matrices of determinant 1 that keep the form $\bar\psi\psi$; it acts on the 4 Dirac components, is not compact, and contains the (double cover of the identity component of the) Poincare group | the smallest simple group acting on 4-component spinors that contains the Poincare group; the earlier choice Spin(3,3) of the author's previous revision does not contain it |
| D5 | 29 Nov 2026, 19:01 | cg = SU(2)_I x U(1)_N; the dark spinor is an isodoublet of 4-component Dirac fields | with one Dirac field no compact U(1) survives any pair condensate; open question Q-A1 to the author |
| D6 | 29 Nov 2026, 19:01 | The condensate is the spin-zero isotriplet pair $(C+iC\gamma_5)\otimes i\sigma_2\sigma_3$; it breaks $G$ to SL(2,C) x (U(1)_T3 x| Z2): UNK = Z2 | exact computation by three programs |
| D7 | 29 Nov 2026, 19:01 | U(1)_custodial = U(1)_T3, whose gauge boson (the zeugon) is the only attractive exchange in the pair and stays massless | reading of "protects the mass" as "holds it at zero"; open question Q-A2 to the author |
| D8 | 29 Nov 2026, 19:01 | The reflections of O(3,1) act as discrete symmetries, not as gauge transformations; "cg $\rtimes$ ncg ... direct product" is read as the direct product | a gauge group acts through its Lie algebra; the two factors commute |

**Open questions to the author** (put to the author in the thread on 29 Nov 2026 at about 19:00 PST; work continues
with the recommended answers): Q-A1, is an isodoublet of 4-component Dirac fields acceptable as the dark spinor?
Q-A2, is the zeugon meant to be massless (held at zero by U(1)_custodial) or massive? Q-A3, confirm ncg = SU(2,2)
(alternative: the Poincare group alone in the same 4-component representation).

The checksum of D3: `c928b11e5721bb37093f9b19b19e8e9d`
`4a743fcd3f8f4779e804845fcaff2275` (one string of 64 hexadecimal digits, printed in two halves).

# 4. Deliveries

## Q1. Stage 0 (29 November 2026, 18:50 PST)

The repository, the exclusions, the README and this task record; the scripts that build the documents. Checks: every
document built with no error and no line in the margin; no input file of the author is staged.

**Not yet made:** everything else of items [1] to [8].

## Q2. The gauge group cg x ncg (29 November 2026, 19:01 PST)

The supplementary document S1 "The gauge group cg x ncg of the dark spinor, and its breaking to SL(2,C) x UNK x
U(1)_custodial" (.md, .tex, .pdf) and its three programs: the Rust program `qg_group` (14 checks, exact rational
arithmetic), the independent Python check `check_group.py` (7 checks, through the six-dimensional vectors of
so(4,2) instead of spinors), and the Wolfram Language script `check_group.wls` (11 checks), run with WolframScript
15.0.1 on the author's computer. Results: SU(2,2) has dimension 15, keeps $\bar\psi\psi$, contains the Poincare
algebra; the trace form has 8 positive and 7 negative directions (not compact), cg is compact; of six spin-zero
condensates, $(C+iC\gamma_5)\otimes i\sigma_2\sigma_3$ leaves exactly the 6 Lorentz generators and $T_3$, plus the
discrete element $g=i(\mathbb 1_4\otimes i\sigma_1)$ with $g^2=\mathbb 1$; in the $T_3=0$ pair only the $T_3$ boson
attracts.

**Checks at this delivery:** the three programs end with ALL PASS (Rust 14 of 14, Python 7 of 7, Wolfram 11 of 11);
the document built with no error and no line in the margin; its pages were looked at.

**Not yet made:** Vds and its symmetry breaking; the dynamics of the non-compact gauge fields; that the unbroken group
has no further discrete elements; the registry of the symbols.

## Q3. Lord's paper, read and checked (29 November 2026, 19:24 PST)

The supplementary document S2 "Lord's gauge theory of gravitation, read and understood" (.md, .tex, .pdf) and three
programs that check Lord's Section 4 against Lord's own definitions: the Rust program `qg_lord` (exact 2-jets of
polynomial fields), the independent Python check `check_lord.py` (exact polynomials), and the Wolfram Language script
`check_lord.wls` (symbolic), run with WolframScript 15.0.1 on the author's computer. The paper (SHA-256 checked, D3)
was read in full: Sections 1, 4 and 5 from page images, Sections 2 and 3 from its text layer.

**What a later session must remember (item [7](iii)).** Conventions of Lord: $\eta=\mathrm{diag}(1,-1,-1,-1)$;
$\sigma^a=(\mathbb 1,\sigma_k)$, $\bar\sigma^a=(\mathbb 1,-\sigma_k)=-\varepsilon\sigma^{a\rm T}\varepsilon$; the Dirac
matrices $\gamma^a=\begin{pmatrix}0&\sigma^a\\\bar\sigma^a&0\end{pmatrix}$ are the project's; Lord's $\gamma_5=-i\gamma^0
\gamma^1\gamma^2\gamma^3$ is minus the project's; Lord's $C=\mathrm{diag}(\varepsilon,-\varepsilon)$ equals the project's
$i\gamma^2\gamma^0$. Dictionary: Lord's $\Gamma_a$ = spinor connection $\Sigma_a$; $g$ = $g_{\rm L}$; $a_{abc}$ =
Yang-Mills fields of the local SL(2,C); $C_{ba}{}^e$ = frame connection coefficients $\mathcal C_{ba}{}^e$; $h_a^\mu$ =
tetrad $e_a{}^\mu$; $\Gamma_{\mu\nu}{}^\rho$ = affine connection with the first index the slot of the vector and the
second the direction. Corrected equations: F1, (4.2) needs $\sigma^a(x)=S\sigma^aS^\dagger$ for the Clifford relation
with $\eta$; F2, (4.14) and (4.31): $\Sigma_a\to\mathbb S\Sigma_a\mathbb S^{-1}+(d_a\mathbb S)\mathbb S^{-1}$; F3, (4.16)
and (4.32): $a_{abc}\to a_{abc}-\frac1{4g_{\rm L}}\mathrm{tr}[\gamma'_{bc}(d_a\mathbb S)\mathbb S^{-1}]$; F4, (4.20):
$\mathcal C_{ba}{}^e=2g_{\rm L}a_{ab}{}^e+\frac14\mathrm{tr}[(d_a\gamma_b)\gamma^e]$; F5, (4.48): $\Omega_{\mu\nu}=\frac14
R_{\mu\nu\rho\sigma}\gamma^{\rho\sigma}$ with the full sum, and $\Sigma_\mu=-\frac14\omega_{\mu ab}\gamma^{ab}$; F6,
misprints of indices in (4.37), (4.38). Verified as printed: (4.3)-(4.5), (4.24), (4.25), (4.43), (4.45), (4.46).
Association: Lord's group of changes of representation, in the gauge of constant Dirac matrices, is the local
SL(2,C) acting on the spinor index of the dark spinor and on the frame index of the tetrad, i.e. the Lorentz part of
ncg = SU(2,2) (theorem in S2, Section 9).

**Checks at this delivery:** Rust 12 of 12, Python 12 of 12, Wolfram 12 of 12 (ALL PASS each); the document built with
no error and no line in the margin; its pages were looked at.

**Not yet made:** the gravitational coupling of the dark spinor (item [7](v), (vi)); the remaining items.

## Q4. The two-stage breaking (29 November 2026, 19:34 PST)

Decision D9: the breaking is realized in two stages (put to the author in the thread at about 19:33 PST; work continues
with it unless the author objects). Stage I: the pseudoscalar condensate $\langle\bar\Upsilon_{\rm ds}i\gamma_5
\Upsilon_{\rm ds}\rangle$ breaks SU(2,2) to $\mathrm{SL}(2,\mathbb C)\times\mathrm{SO}(1,1)_D$ (unbroken dimension 11 with
cg). Stage II: the spin-zero pair $(C\gamma_5)\otimes(i\sigma_2\sigma_3)$ leaves $\mathrm{SL}(2,\mathbb C)\times\mathrm
U(1)_{T_3}$ (7), plus the discrete $\mathbb Z_2$. Programs extended: Rust qg_group 16/16, Python 9/9, Wolfram 13/13; S1
updated (the single-stage condensate of case 4 is kept as an alternative not used).

## Q5. Field theory of the dark spinor and the potential Vds (29 November 2026, 19:47 PST)

The supplementary document S3 (.md, .tex, .pdf, with two figures) and its programs: Rust qg_vds (exact Grassmann
algebra of 16 generators for the Euler-Lagrange terms; the closed-form stage-I effective potential), Python
check_vds.py (an independent Grassmann algebra; Gauss-Legendre quadrature), Wolfram check_vds.wls (symbolic integral,
FindRoot, FindMinimum, uniqueness of the invariant Hermitian form on the six spin pairs, the figures). Vds =
$-G_S(\bar\psi\psi)^2-G_A\kappa^{AB}J_AJ_B-G_D\Phi^\dagger H\Phi$ with the SU(2,2)-invariant form
$H=\mathrm{diag}(-1,1,1,-1,-1,-1)$ on the pairs; mass term $m\bar\psi\psi$. Results with cutoff $\Lambda=1$,
$G_P=1.2G_c$, $G_S=0.8G_c$: pseudoscalar condensate with dynamical mass $M_0\approx0.366\Lambda$ at $m=0$; exact
relations $\sigma_0=mG_S/(G_P-G_S)$ and $m_c=M_0(1-G_S/G_P)$.

**Checks at this delivery:** Rust 10/10, Python 9/9, Wolfram 7/7; the document built without errors; pages and figures
looked at.

**Not yet made:** stage II (the superfluid by CJT, HS and KS), the effective Lagrangians and Veff, the gravitational
coupling, the dark sector, the article.

## Q6. Stage II, the superfluid, part 1 (29 November 2026, 19:59 PST)

Supplementary document S4 (part 1) and its programs: Rust qg_superfluid (8/8: Nambu-Gorkov spectrum by
diagonalization, HS potential and gap equation, CJT functional below HS and equal at the gap, KS functional with a
quartic correction, first excited state at the Fermi momentum, Cooper instability, the zeugon share of the pair
strength), Python check_superfluid.py (5/5, null spaces instead of diagonalization), Wolfram check_superfluid.wls
(5/5, three figures). Benchmark (units of the cutoff): M = M0 of stage I, mu = 0.6, G = G_D + G_Z with G_D = 3; gap
2 Delta0 about 0.18. Finding stated plainly: the zeugon is the only attractive gauge exchange but supplies about one
sixth of the pair strength here; the pairing is driven by Vds.

**Not yet made:** S4 part 2 (effective Lagrangians with kinetic parts, Veff, second Higgs mechanism, SFBSv, evolution),
the gravitational coupling, the dark sector, the MASTER provenance of the symbols, the article.

## Q8. The breaking at the zeugon level (30 November 2026, 04:48 PST)

Decision D10, ordered by the author on 30 Nov 2026 at 04:47 PST ("symmetry BREAKS TWICE. At the zeugon level, and then
at the Veff level for the superfluid"): the stage-I condensate of Vds is the isovector pseudoscalar
$\langle\bar\Upsilon_{\rm ds}i\gamma_5\tau_3\Upsilon_{\rm ds}\rangle$; it breaks $G$ to $\mathrm{SL}(2,\mathbb C)\times
\mathrm{UNK}\times\mathrm U(1)_{\rm custodial}$ (dimension 9, $\mathrm{UNK}\supset\mathrm{SO}(1,1)_D\times\mathrm U(1)_{\rm N}$);
$W^1$, $W^2$ become massive there and the zeugon remains. Stage II (the pair) breaks $D$ and $N$; final
$\mathrm{SL}(2,\mathbb C)\times\mathrm U(1)_{T_3}$. Programs updated: group (Rust 16/16, Python 9/9, Wolfram 13/13), Vds
(Rust 11/11, Python 10/10, Wolfram 8/8); S1 and S3 revised; the stage-I numbers are unchanged (each isospin member
acquires the same mass).

## Q10. Bibliography (30 November 2026, 05:38 PST)

The author answered on 30 Nov 2026 ("yes list my work"): the article lists the author's four published papers
(J. Math. Phys. 25, 204 (1984); 26, 1363 (1985); Nuovo Cimento B 105, 31 (1990); J. Math. Phys. 51, 042501 (2010)) for
credit; every result is still derived in full in the text.

## Q11. An estimate of the cosmological constant (30 November 2026, 06:06 PST)

The author asked on 30 Nov 2026 to combine the statement that the condensations computed here lower the energy with
the vacuum energy density of quantum field theory into an estimate of the cosmological constant, with provenance.
Delivered: the program qg_lambda (Rust; committed first at 127bcaf), its independent check check_lambda.py (Python:
exact per-mode integral with rational numbers, degrees of freedom counted field by field, the observed density through
the critical density in particle-data units), check_lambda.wls (Wolfram: symbolic integral, built-in constants and units,
the figure lambda_cutoff), and the document S5. The manuscript's section on dark energy now states the estimate.

**Checks at this delivery.** Rust 5/5, Python 5/5, Wolfram 5/5, each ALL PASS; the three agree on $\rho_\Lambda$, $c$,
$\Lambda_*$ and the Planck mismatch to the rounding of data/lambda.tsv; S5 and the manuscript build without error,
overfull box, undefined reference or missing character.

**Result.** The dark sector cancels the $\Lambda^4$ term ($N_B=N_F=8$); the remaining condensation energy matches the
observed magnitude for a cutoff of about 15 meV, but its sign is negative. The condensation does not explain the
positive dark energy.

**Not yet made.** The zero-point terms of the massive $W^{1,2}$; an estimate in dimensional regularization.

## Q12. The mass of $W^1$, $W^2$ at the first breaking (30 November 2026, 06:12 PST)

Delivered: in the vacuum of the first breaking ($\psi=e^{-i\pi\gamma_5\tau_3/4}\chi$) the gauge fields $W^1$, $W^2$ couple to
axial currents of $\chi$ and the zeugon to a vector current (checks B08, C11, W09, exact); the mass
$m_{W^{1,2}}^2=g_{\rm I}^2f_W^2$ from the energy of the vacuum in a constant gauge potential, with the vector (zeugon) value
subtracted as the cutoff artifact, equals the closed form of the decay constant (checks B09, C12, W10). Documents: S3
(first Higgs mechanism) and the manuscript (Section on the first breaking) state the derivation and the value.

**Checks at this delivery.** qg_vds 13/13, check_vds.py 12/12, check_vds.wls 10/10, ALL PASS; Rust (Simpson in two
dimensions, finite differences with Richardson extrapolation), Python (analytic second derivative, Gauss-Legendre) and
Wolfram (Eigenvalues of the Hamiltonian, D, NIntegrate) agree on $f_W^2$ to better than $10^{-6}$.

**Not yet made.** The self-consistent zeugon share of the pair coupling with these masses (S08 of the superfluid program
still uses an assumed $m_W$); the screening mass of the zeugon.

## Q13. The gauge share of the pairing with computed masses (30 November 2026, 06:18 PST)

Delivered: checks S13, S14 (Rust), P06, P07 (Python), X06, X07 (Wolfram): the screening mass of the zeugon derived
(Debye), the masses of $W^{1,2}$ from the first breaking plus the pair, the axial coupling of $W^{1,2}$ (Yukawa part twice
as strong in the spin-zero pair, plus a contact part from the absorbed Goldstone mode, reported and not added), and the
window of low density where the zeugon dominates. Error E5 corrected (below). S4 Section 6 and the manuscript revised.

**Checks at this delivery.** qg_superfluid 14/14, check_superfluid.py 7/7, check_superfluid.wls 7/7, ALL PASS.

**Result.** At the benchmark density the gauge bosons together repel and the pairing is driven by Vds; the zeugon
dominates only for $k_F<k_F^*$. This bears on the author's requirement that the zeugon mediate the pairing.

**Not yet made.** The gap in the zeugon-dominated window; the status of the contact term (double counting with Vds);
the screening of $W^{1,2}$ by the axial charge of the medium.

## Q14. The bound spin-zero pair in the vacuum (30 November 2026, 06:22 PST)

Delivered: checks S15 (Rust, Numerov shooting), P08 (Python, finite differences and inverse iteration), X08 (Wolfram,
NDEigenvalues): in the vacuum the zeugon (minus the fermion-number boson) binds a spin-zero u-d pair with a
Coulomb-like potential; the short-range repulsion of $W^{1,2}$ and its contact part change the binding energy by a few
per cent. In the zeugon-dominated window of low density the contact model fails (no gap below the cutoff); the
superfluid there is the condensate of these bound pairs. S4 Section 6 and the manuscript state it.

**Checks at this delivery.** qg_superfluid 15/15, check_superfluid.py 8/8, check_superfluid.wls 8/8, ALL PASS; the three
binding energies agree to better than $2\times10^{-3}$.

**Not yet made.** Scattering length and sound speed of the dilute gas of pairs; the crossover between bound pairs and
Cooper pairs.

## Q15. Effective Lagrangians and the second breaking in S4 (30 November 2026, 06:25 PST)

Delivered: S4 Section 8, the effective Lagrangian $Z_t|\partial_t\Delta|^2-Z_s|\nabla\Delta|^2-V_{\rm eff}$ for HS, CJT and KS
(kinetic and potential parts), the phase-mode speed, the amplitude mode at twice the gap, and the masses of the second
Higgs mechanism (fermion-number boson; pair contribution to $W^{1,2}$; massless zeugon). New independent checks of the
Rust results S09 to S12: P09 (Python: $Z_t$ by quadrature, the amplitude mode by a five-point difference) and X09
(Wolfram: $Z_s$ from the twisted $16\times16$ Nambu-Gorkov matrix with 12-point panels, $Z_t$, $v_s$, the pair masses).

**Checks at this delivery.** qg_superfluid 15/15, check_superfluid.py 9/9, check_superfluid.wls 9/9, ALL PASS.

**Not yet made.** The evolution in time (Wolfram NDSolve with the IDA method); the mass of the dilation field.

## Q16. Evolution of the pair field in time (30 November 2026, 06:28 PST)

Delivered: S16 (Rust, Runge-Kutta), P10 (Python, velocity Verlet with a Chebyshev-interpolated force), X10 (Wolfram,
NDSolve with the IDA method of SUNDIALS on the differential-algebraic form): the oscillation of a homogeneous pair field
after a quench to $\Delta_0/2$; energy conservation; the period equals the turning-point integral. Figure
superfluid_quench; S4 Section 8.

**Checks at this delivery.** qg_superfluid 16/16, check_superfluid.py 10/10, check_superfluid.wls 10/10, ALL PASS.

**Not yet made.** Damping (decay into quasiparticle pairs); evolution with spatial structure.

## Q17. The oscillating condensate as a source of gravity (30 November 2026, 06:32 PST)

Delivered: S17 (Rust), P11 (Python, turning-point integrals instead of time averages; RK4 with interpolated potential),
X11 (Wolfram, NIntegrate; flat FLRW universe solved with the IDA method): the equation of state of a homogeneous
oscillation of the pair condensate averaged over a period tends to $w=0$ (dust) for small amplitude; in a flat FLRW
universe $\rho a^3$ tends to a constant. Figure superfluid_flrw; S4 Section 8; the manuscript's paragraph on dark
matter.

**Checks at this delivery.** qg_superfluid 17/17, check_superfluid.py 11/11, check_superfluid.wls 11/11, ALL PASS.

**Not yet made.** A static self-gravitating example; torsion; the relic abundance.

## Q18. Torsion (30 November 2026, 06:36 PST)

Delivered: S18 (Rust, Hellmann-Feynman derivatives of the Nambu-Gorkov energy, with the number density as a control),
P12 (Python, exact rotation and parity identities), X12 (Wolfram, eigenvectors): the axial current, which sources
torsion in Einstein-Cartan theory and in Lord's theory with an independent connection, vanishes in the spin-zero ground
state. S4 Section 8 and the manuscript's section on gravitation.

**Checks at this delivery.** qg_superfluid 18/18, check_superfluid.py 12/12, check_superfluid.wls 12/12, ALL PASS.

**Not yet made.** A static self-gravitating example; torsion from excitations with spin.

## Q19. The manuscript brought up to date (30 November 2026, 06:38 PST)

The abstract and the Summary of the manuscript now state the results of Q11 to Q18 (vacuum energy, masses of
$W^{1,2}$, the gauge share of the pairing, the bound pair, evolution, dilution in FLRW, torsion) and what is not
established. The abstract was shortened to fit the title page of REVTeX.

**Checks at this delivery.** The manuscript builds without error, overfull box, undefined reference or missing
character (8 pages); every number in it comes from a placeholder.

## Q20. A static self-gravitating example (30 November 2026, 06:43 PST)

Delivered: S19 (Rust, shooting with Runge-Kutta), P13 (Python, self-consistent relaxation with inverse iteration and
Gauss's law), X13 (Wolfram, NDSolve shooting): the ground state of the Schroedinger-Poisson equations for condensed
pairs, a static self-gravitating ball; the scale-free coefficient $c_{99}$ of $R_{99}=c_{99}\hbar^2/(GM_{\rm b}m^2)$ and the
virial theorem. S4 Section 8.

**Checks at this delivery.** qg_superfluid 19/19, check_superfluid.py 13/13, check_superfluid.wls 13/13, ALL PASS.

**Not yet made.** The relativistic ball; the effect of the interaction between pairs (scattering length).

# 5. Errors and their repair

| no. | time (PST) | error | how found | repair |
|:--|:--|:------|:------|:------|
| E1 | 29 Nov 2026, 18:59 | The first version of check G14 (Rust) and W11 (Wolfram) claimed $g^2=-\mathbb 1$ for $g=i(\mathbb 1_4\otimes i\sigma_1)$; in fact $g=-(\mathbb 1_4\otimes\sigma_1)$ and $g^2=+\mathbb 1$ | both programs reported FAIL on that part of the check | the statement was corrected to $g^2=+\mathbb 1$ ($g$ generates a group $\mathbb Z_2$) in the programs and the document; all checks pass |
| E2 | 29 Nov 2026, 19:50 | In S3 (commit aad01f5, not yet pushed) the pair term of Vds had the sign that attracts $\psi^{\rm T}C\gamma_5\psi$, and S1 named $C\gamma_5\otimes i\sigma_2\sigma_3$ as the stage II pair. In the stage-I vacuum, $\psi=e^{-i\pi\gamma_5/4}\chi$ with $\chi$ of ordinary mass, and $\psi^{\rm T}C\psi=-i\chi^{\rm T}C\gamma_5\chi$: the ordinary s-wave pair of massive fermions is $\psi^{\rm T}C\psi$ | found while setting up stage II, confirmed by a Wolfram computation of the rotated pair matrices | the sign of the pair term in Vds and the field equation in S3 corrected; S1 now names $C\otimes i\sigma_2\sigma_3$ (the group programs had already verified that both choices leave SL(2,C) x U(1)_T3); delivery Q5b |
| E3 | 29 Nov 2026, 19:59 | The times of the entries Q4, Q5 and E2 (and Q3, rounded) were estimated instead of read from the clock, against the author's rule | noticed while writing the entry Q6 | corrected to the times of the corresponding commits, which git takes from the clock; every later time is read with `TZ=America/Los_Angeles date` first |
| E4 | 30 Nov 2026, 04:48 | With the redesign D10 the rotation to ordinary mass is $e^{-i\pi\gamma_5\tau_3/4}$, which leaves the u-d pairs unchanged; the s-wave pair is then $\Upsilon^{\rm T}(C\gamma_5\otimes i\sigma_2\sigma_3)\Upsilon$ and the correction made in E2 had to be reverted | the programs B07, C10, W08 rewritten for the isovector rotation | the pair term of Vds attracts the $C\gamma_5$ channel again; S1 and S3 revised |
| E5 | 30 Nov 2026, 06:18 | The contact strength of a Yukawa exchange in the pair channel was written $-g^2q_1q_2\ln(1+4k_F^2/m^2)/(8k_F^2)$ without derivation; the derivation (Fermi-surface average $\ln(1+4k_F^2/m^2)/(4k_F^2)$, and $\lambda=8G$ for the two BCS channels of $\Omega_{\rm HS}$) gives $1/(32k_F^2)$ | the independent Python check P06, which averages over the Fermi surface by quadrature, disagreed by a factor 4 with the closed form used in Rust before the factor $1/8$ was derived | the factor derived and corrected in all three programs and in S4; $G_Z$ and the benchmark $G$, gap and masses recomputed (all numbers come from the programs) |
