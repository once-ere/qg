#!/usr/bin/env wolframscript
(* check_lord.wls: checks of the equations of Section 4 of E. A. Lord, "General relativity from gauge invariance",
   Proc. Camb. Phil. Soc. 69, 423 (1971), against Lord's own definitions, in exact arithmetic.

   Lord's conventions are used here (not those of the project): eta = diag(1,-1,-1,-1); sigma^mu = (1, sigma),
   sigma-bar^mu = (1, -sigma); epsilon = {{0,1},{-1,0}}; gamma^mu = {{0, sigma^mu}, {sigma-bar^mu, 0}};
   gamma_{ab} = (1/2)(gamma_a gamma_b - gamma_b gamma_a); D_a psi = d_a psi - Gamma_a psi (4.13);
   Gamma_a = (1/2) g a_{abc} gamma^{bc} (4.15); for vectors D_nu v_rho = d_nu v_rho - Gamma_{rho nu}^sigma v_sigma, the
   first index of Gamma being the slot of the vector and the second the direction of the derivative (4.37)-(4.38).
   Space-time dependence is given by polynomials in the coordinates x0..x3 with rational coefficients; every
   derivative is exact. Every check states a fact; PASS means the fact was verified.

   L01 (4.3): sigma-bar^a = -eps (sigma^a)^T eps gives (1, -sigma) for Lord's sigma^a.
   L02 (4.2)-(4.5): with S(x) unimodular, sigma -> S sigma S^dagger gives sigma-bar -> (S^dagger)^-1 sigma-bar S^-1
       and gamma -> S gamma S^-1 with S = diag(S, (S^dagger)^-1).
   L03 (4.2): for ARBITRARY Hermitian sigma^a the products sigma^a sb^b + sigma^b sb^a are 2 G^{ab} times the unit
       matrix with G different from eta: the Clifford relation with eta needs sigma^a(x) = S(x) sigma^a S(x)^dagger.
   L04 (1.13): Lord's gamma5 = -i g0 g1 g2 g3 = diag(1,1,-1,-1) (the opposite sign of the project's gamma5).
   L05 (4.31) as printed, Gamma -> S Gamma S^-1 + S d_a S^-1, does NOT make D_a psi covariant;
       Gamma -> S Gamma S^-1 + (d_a S) S^-1 does. (The same holds for (4.14).)
   L06 (4.15): tr(gamma_bc Gamma_a) = -4 g a_abc, hence a_abc = -(1/(4g)) tr(gamma_bc Gamma_a).
   L07 (4.32) as printed does NOT reproduce the transformed Gamma; a_abc -> a_abc - (1/(4g)) tr[gamma_bc (d_a S) S^-1],
       with gamma_bc the TRANSFORMED matrices S gamma_bc S^-1,
       does.
   L08 (4.19): d_a gamma_b - [Gamma_a, gamma_b] is a combination of the gamma_e; its coefficients are
       C_ba^e = 2 g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e]; (4.20) as printed (g a + (1/2) tr) is NOT equal to them.
   L09 (4.24)-(4.25): the C_bae of L08 satisfy C_bae = -C_eab and C_fe^f = 0.
   L10 (4.43): the symmetric part of a metric connection with torsion T is as printed.
   L11 (4.45)-(4.46): [D_mu, D_nu] v_rho = R_{mu nu rho}^sigma v_sigma + T_{mu nu}^sigma D_sigma v_rho with R as printed.
   L12 (4.47)-(4.48): with a tetrad and a spin connection, D gamma = 0 requires Gamma_mu = -(1/4) omega_{mu ab}
       gamma^{ab}, and d_nu Gamma_mu - d_mu Gamma_nu + [Gamma_mu, Gamma_nu] = (1/4) R_{mu nu rho sigma} gamma^{rho sigma}
       with the summation convention over all rho, sigma: Lord's factor 1/2 holds only if the sum runs over rho < sigma.

   HOW TO RUN (from the top folder of the repository):  wolframscript -file code/wolfram/check_lord.wls
   It writes reports/lord_wolfram.txt. *)

out = {"check_lord.wls: Lord's Section 4 against Lord's definitions (" <> $Version <> ")"};
nfail = 0; ntot = 0;
check[name_, ok_, detail_] := (ntot++; If[! TrueQ[ok], nfail++];
   AppendTo[out, name <> ": " <> If[TrueQ[ok], "PASS", "FAIL"] <> " (" <> detail <> ")"]);

X = {x0, x1, x2, x3}; eps = {{0, 1}, {-1, 0}}; s0 = IdentityMatrix[2]; ps = PauliMatrix /@ {1, 2, 3};
sig = {s0, ps[[1]], ps[[2]], ps[[3]]}; eta = DiagonalMatrix[{1, -1, -1, -1}]; id4 = IdentityMatrix[4];
bar[s_] := -eps.Transpose[s].eps; cc[m_] := m /. Complex[a_, b_] :> Complex[a, -b];
gam[s_] := Table[ArrayFlatten[{{0, s[[a]]}, {bar[s[[a]]], 0}}], {a, 4}];
allZero[e_] := AllTrue[Flatten[{Simplify[e]}], # === 0 &];

check["L01 (4.3) gives sigma-bar = (1, -sigma)", bar /@ sig == {s0, -ps[[1]], -ps[[2]], -ps[[3]]}, "Lord's sigma^a"];

S = {{1, x0 + 2 x1^2 + I x2}, {0, 1}}.{{1, 0}, {3 x3 - I x0 x1, 1}}.{{1, x2 x3 + I/2}, {0, 1}};
Sd = Transpose[cc[S]]; S4 = ArrayFlatten[{{S, 0}, {0, Inverse[Sd]}}];
sigx = Table[S.sig[[a]].Sd, {a, 4}]; g0 = gam[sig]; gx = gam[sigx];
ok2 = Simplify[Det[S]] === 1 &&
   allZero[(bar /@ sigx) - Table[Inverse[Sd].bar[sig[[a]]].Inverse[S], {a, 4}]] &&
   allZero[gx - Table[S4.g0[[a]].Inverse[S4], {a, 4}]];
check["L02 (4.4)-(4.5) transformation laws", ok2, "S(x) a polynomial unimodular 2x2 matrix"];

sg = {{{2, 1}, {1, 1}}, {{0, I}, {-I, 1}}, {{1, 0}, {0, 3}}, {{1, 2}, {2, 0}}};
Gm = Table[(sg[[a]].bar[sg[[b]]] + sg[[b]].bar[sg[[a]]])[[1, 1]]/2, {a, 4}, {b, 4}];
propId = And @@ Flatten@Table[Module[{m = sg[[a]].bar[sg[[b]]] + sg[[b]].bar[sg[[a]]]}, m == m[[1, 1]] s0], {a, 4}, {b, 4}];
check["L03 arbitrary Hermitian sigma: Clifford relation with a metric G not equal to eta", propId && Gm =!= eta,
  "G = " <> ToString[Gm, InputForm]];

g5L = -I g0[[1]].g0[[2]].g0[[3]].g0[[4]];
check["L04 (1.13) Lord's gamma5 = diag(1,1,-1,-1)", g5L == DiagonalMatrix[{1, 1, -1, -1}], "opposite sign to the project's gamma5"];

psi = Table[p[k] @@ X, {k, 4}]; GamA = Table[Array[gg[a, #1, #2] &, {4, 4}], {a, 4}];
covQ[Gnew_] := allZero[Table[D[S4.psi, X[[a]]] - Gnew[[a]].S4.psi - S4.(D[psi, X[[a]]] - GamA[[a]].psi), {a, 4}]];
prt = Table[S4.GamA[[a]].Inverse[S4] + S4.D[Inverse[S4], X[[a]]], {a, 4}];
crt = Table[S4.GamA[[a]].Inverse[S4] + D[S4, X[[a]]].Inverse[S4], {a, 4}];
c5p = covQ[prt]; c5c = covQ[crt];
check["L05 (4.31) printed not covariant; +(d S) S^-1 covariant", (! c5p) && c5c,
  "printed covariant: " <> ToString[c5p] <> ", corrected covariant: " <> ToString[c5c]];

gU = gx; gL = eta.gU; pt = {x0 -> 1/3, x1 -> -1/2, x2 -> 2/5, x3 -> 1/7};
gUU[b_, c_] := (gU[[b]].gU[[c]] - gU[[c]].gU[[b]])/2; gLL[b_, c_] := (gL[[b]].gL[[c]] - gL[[c]].gL[[b]])/2;
SeedRandom[7]; aa = Table[0, {4}, {4}, {4}];
Do[If[b < c, With[{r = RandomInteger[{-3, 3}]}, aa[[a, b, c]] = r; aa[[a, c, b]] = -r]], {a, 4}, {b, 4}, {c, 4}];
GamOf[a3_] := Table[(gc/2) Sum[a3[[a, b, c]] gUU[b, c], {b, 4}, {c, 4}], {a, 4}];
Gm4 = GamOf[aa];
k6 = Table[Simplify[(Tr[gLL[b, c].Gm4[[a]]] /. pt) + 4 gc aa[[a, b, c]]], {a, 4}, {b, 4}, {c, 4}];
check["L06 (4.15) tr(gamma_bc Gamma_a) = -4 g a_abc", allZero[k6], "64 components at a rational point"];

GamNew = Table[S4.Gm4[[a]].Inverse[S4] + D[S4, X[[a]]].Inverse[S4], {a, 4}] /. pt;
gUn = Table[S4.gU[[a]].Inverse[S4], {a, 4}] /. pt; gLn = eta.gUn;
gUUn[b_, c_] := (gUn[[b]].gUn[[c]] - gUn[[c]].gUn[[b]])/2; gLLn[b_, c_] := (gLn[[b]].gLn[[c]] - gLn[[c]].gLn[[b]])/2;
aNewTrue = Table[-(1/(4 gc)) Tr[gLLn[b, c].GamNew[[a]]], {a, 4}, {b, 4}, {c, 4}];
aCorr = Table[aa[[a, b, c]] - (1/(4 gc)) Tr[gLLn[b, c].(D[S4, X[[a]]].Inverse[S4] /. pt)], {a, 4}, {b, 4}, {c, 4}];
aPrnt = Table[aa[[a, b, c]] - (1/gc) Tr[gLLn[b, c].(S4.D[Inverse[S4], X[[a]]] /. pt)], {a, 4}, {b, 4}, {c, 4}];
reprod = allZero[Table[(gc/2) Sum[aNewTrue[[a, b, c]] gUUn[b, c], {b, 4}, {c, 4}], {a, 4}] - GamNew];
check["L07 (4.32) printed wrong; -(1/(4g)) tr[gamma_bc (d S) S^-1] right",
  reprod && allZero[aCorr - aNewTrue] && ! allZero[aPrnt - aNewTrue],
  "a' recovered from Gamma': " <> ToString[reprod]];

lhs[a_, b_] := D[gL[[b]], X[[a]]] - (Gm4[[a]].gL[[b]] - gL[[b]].Gm4[[a]]);
Cd = Table[Simplify[Tr[lhs[a, b].gU[[e]]]/4 /. pt], {b, 4}, {a, 4}, {e, 4}];
inSpan = And @@ Flatten@Table[allZero[(lhs[a, b] /. pt) - Sum[Cd[[b, a, e]] (gL[[e]] /. pt), {e, 4}]], {a, 4}, {b, 4}];
aMix = Table[Sum[eta[[e, e2]] aa[[a, b, e2]], {e2, 4}], {a, 4}, {b, 4}, {e, 4}];
Cprinted = Table[Simplify[(gc aMix[[a, b, e]] + Tr[D[gL[[b]], X[[a]]].gU[[e]]]/2) /. pt], {b, 4}, {a, 4}, {e, 4}];
Cright = Table[Simplify[(2 gc aMix[[a, b, e]] + Tr[D[gL[[b]], X[[a]]].gU[[e]]]/4) /. pt], {b, 4}, {a, 4}, {e, 4}];
check["L08 (4.20): C = 2 g a + (1/4) tr[(d gamma) gamma]; printed differs", inSpan && allZero[Cright - Cd] && ! allZero[Cprinted - Cd],
  "projection exact: " <> ToString[inSpan]];

Clow = Table[Sum[eta[[e, e2]] Cd[[b, a, e2]], {e2, 4}], {b, 4}, {a, 4}, {e, 4}];
anti = allZero[Table[Clow[[b, a, e]] + Clow[[e, a, b]], {b, 4}, {a, 4}, {e, 4}]];
trc = allZero[Table[Sum[Cd[[f, e, f]], {f, 4}], {e, 4}]];
check["L09 (4.24) C_bae = -C_eab and (4.25) C_fe^f = 0", anti && trc, "for the C of L08"];

gmet = {{1 + x0/3 + x1^2/5, x2/7, 0, x3/11}, {x2/7, -1 + x0 x3/2, x1/9, 0}, {0, x1/9, -1 - x2/4, x0/13}, {x3/11, 0, x0/13, -1 + x1 x2/3}};
p2 = {x0 -> 1/2, x1 -> -1/3, x2 -> 1/5, x3 -> 2/7};
dg = Table[D[gmet, X[[k]]] /. p2, {k, 4}];
SeedRandom[5]; Tl = Table[0, {4}, {4}, {4}];
Do[If[m < nu, With[{r = RandomInteger[{-4, 4}]}, Tl[[m, nu, rr]] = r; Tl[[nu, m, rr]] = -r]], {m, 4}, {nu, 4}, {rr, 4}];
Gl = Array[gaff, {4, 4, 4}];
eqs = Join[Flatten@Table[dg[[nu, rr, ss]] - Gl[[rr, nu, ss]] - Gl[[ss, nu, rr]] == 0, {nu, 4}, {rr, 4}, {ss, 4}],
   Flatten@Table[Gl[[m, nu, rr]] - Gl[[nu, m, rr]] == Tl[[m, nu, rr]], {m, 4}, {nu, 4}, {rr, 4}]];
solG = Solve[eqs, Flatten[Gl]]; GlS = Gl /. solG[[1]];
symPart = Table[(GlS[[m, nu, rr]] + GlS[[nu, m, rr]])/2, {m, 4}, {nu, 4}, {rr, 4}];
printed = Table[(dg[[nu, ss, m]] + dg[[m, nu, ss]] - dg[[ss, m, nu]] + Tl[[nu, ss, m]] + Tl[[m, ss, nu]])/2, {m, 4}, {nu, 4}, {ss, 4}];
check["L10 (4.43) symmetric part of the connection, as printed", Length[solG] == 1 && allZero[symPart - printed], "unique solution; last index lowered"];

Gs = Table[Gmf[m, nu, r] @@ X, {m, 4}, {nu, 4}, {r, 4}]; v = Table[vv[r] @@ X, {r, 4}];
W = Table[D[v[[r]], X[[nu]]] - Sum[Gs[[r, nu, s]] v[[s]], {s, 4}], {nu, 4}, {r, 4}];
DW[m_, nu_, r_] := D[W[[nu, r]], X[[m]]] - Sum[Gs[[nu, m, s]] W[[s, r]], {s, 4}] - Sum[Gs[[r, m, s]] W[[nu, s]], {s, 4}];
Tg = Table[Gs[[m, nu, r]] - Gs[[nu, m, r]], {m, 4}, {nu, 4}, {r, 4}];
Rp[m_, nu_, r_, s_] := D[Gs[[r, m, s]], X[[nu]]] - D[Gs[[r, nu, s]], X[[m]]] + Sum[Gs[[r, m, l]] Gs[[l, nu, s]] - Gs[[r, nu, l]] Gs[[l, m, s]], {l, 4}];
ok11 = allZero[Table[DW[m, nu, r] - DW[nu, m, r] - (Sum[Rp[m, nu, r, s] v[[s]], {s, 4}] + Sum[Tg[[m, nu, s]] W[[s, r]], {s, 4}]), {m, 4}, {nu, 4}, {r, 4}]];
check["L11 (4.45)-(4.46) as printed", ok11, "general symbolic connection and covector"];

gUc = g0; gLc = eta.gUc; gUUc[a_, b_] := (gUc[[a]].gUc[[b]] - gUc[[b]].gUc[[a]])/2;
e = IdentityMatrix[4] + {{x1/3, x2/5, 0, x0 x3/7}, {x0/4, x3^2/6, x1/9, 0}, {0, x0 x1/5, x2/8, x3/3}, {x3/10, 0, x0/7, x1 x2/4}};
ei = Inverse[e];
SeedRandom[11]; om = Table[0, {4}, {4}, {4}];
Do[If[a < b, With[{r = RandomInteger[{-3, 3}] + RandomInteger[{-2, 2}] X[[RandomInteger[{1, 4}]]]}, om[[mu, a, b]] = r; om[[mu, b, a]] = -r]], {mu, 4}, {a, 4}, {b, 4}];
omUD = Table[Sum[eta[[a, c]] om[[mu, c, b]], {c, 4}], {mu, 4}, {a, 4}, {b, 4}];
Gaff = Table[Sum[ei[[s, a]] (D[e[[a, rho]], X[[mu]]] + Sum[omUD[[mu, a, b]] e[[b, rho]], {b, 4}]), {a, 4}], {rho, 4}, {mu, 4}, {s, 4}];
gamCo = Table[Sum[e[[a, rho]] gLc[[a]], {a, 4}], {rho, 4}];
Gsp = Table[-(1/4) Sum[om[[mu, a, b]] gUUc[a, b], {a, 4}, {b, 4}], {mu, 4}];
p3 = {x0 -> 1/3, x1 -> -1/4, x2 -> 2/5, x3 -> 1/6};
dgam0 = And @@ Flatten@Table[allZero[(D[gamCo[[rho]], X[[mu]]] - (Gsp[[mu]].gamCo[[rho]] - gamCo[[rho]].Gsp[[mu]]) - Sum[Gaff[[rho, mu, s]] gamCo[[s]], {s, 4}]) /. p3], {mu, 4}, {rho, 4}];
Omg[mu_, nu_] := D[Gsp[[mu]], X[[nu]]] - D[Gsp[[nu]], X[[mu]]] + Gsp[[mu]].Gsp[[nu]] - Gsp[[nu]].Gsp[[mu]];
Rr[m_, nu_, r_, s_] := D[Gaff[[r, m, s]], X[[nu]]] - D[Gaff[[r, nu, s]], X[[m]]] + Sum[Gaff[[r, m, l]] Gaff[[l, nu, s]] - Gaff[[r, nu, l]] Gaff[[l, m, s]], {l, 4}];
gm = Transpose[e].eta.e; gmi = Inverse[gm];
gUp = Table[Sum[gmi[[r, s]] gamCo[[s]], {s, 4}], {r, 4}];
gco[a_, b_] := (gUp[[a]].gUp[[b]] - gUp[[b]].gUp[[a]])/2;
ok12 = True;
Do[Module[{Rl, lhsM, rhsM},
   Rl = Table[Sum[Rr[m0, n0, r, s2] gm[[s2, s]], {s2, 4}] /. p3, {r, 4}, {s, 4}];
   lhsM = Omg[m0, n0] /. p3; rhsM = (1/4) Sum[Rl[[r, s]] (gco[r, s] /. p3), {r, 4}, {s, 4}];
   ok12 = ok12 && allZero[lhsM - rhsM] && ! allZero[lhsM - 2 rhsM]], {m0, 1, 2}, {n0, 3, 4}];
check["L12 (4.47)-(4.48): Gamma_mu = -(1/4) omega gamma, curvature factor 1/4 (full sum)", dgam0 && ok12,
  "D gamma = 0: " <> ToString[dgam0] <> "; factor 1/2 with the full sum fails"];

AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/lord_wolfram.txt", txt, "Text"];
