#!/usr/bin/env wolframscript
(* check_vds.wls: the stage-I effective potential of Vds in the Wolfram Language, and the two figures of the document.

   W01 Integrate gives the closed form of I(M) = (1/(2 Pi^2)) Integrate[k^2 Sqrt[k^2 + M^2], {k, 0, 1}] used by the Rust
       program (compared symbolically at five values of M);
   W02 the critical coupling G_c = Pi^2/N_I (N_I = 2) from J(0) = 1/(4 Pi^2);
   W03 FindRoot of the gap equation 1/(2 G_P) = 2 N_I J(M) at G_P = 1.2 G_c gives the M0 of the Rust program (to 1e-9);
   W04 FindMinimum of V(sigma, pi) with m = 0.02 gives sigma0 = m G_S/(G_P - G_S) and the pi0 of the Rust program;
   W05 the pseudoscalar phase ends at m_c = M0 (1 - G_S/G_P) (pi0^2 changes sign there);
   W07 the SU(2,2)-invariant Hermitian form on the six spin pairs is unique up to a factor: diag(-1,1,1,-1,-1,-1);
   W08 the stage-I vacuum in the variables chi of ordinary mass (psi = exp(-i Pi g5 tau3/4) chi) and the pairs in them;
   W09 in that vacuum W1, W2 couple to axial currents of chi, the zeugon W3 to a vector current;
   W10 the mass of W1, W2 at the first breaking from the energy of a constant twist (Eigenvalues, D, NIntegrate).
   Figures (written to figures/): vds_axes.pdf and .png, the potential along the pi axis and along the sigma axis;
   vds_contour.pdf and .png, the contour map of V(sigma, pi) for m = 0.
   Units: the momentum cutoff Lambda = 1; V in units of Lambda^4.

   HOW TO RUN (from the top folder):  wolframscript -file code/wolfram/check_vds.wls
   It reads data/vds.tsv (written by the Rust program) and writes reports/vds_wolfram.txt. *)

out = {"check_vds.wls: the stage-I potential of Vds (" <> $Version <> ")"};
nfail = 0; ntot = 0;
check[name_, ok_, detail_] := (ntot++; If[! TrueQ[ok], nfail++];
   AppendTo[out, name <> ": " <> If[TrueQ[ok], "PASS", "FAIL"] <> " (" <> detail <> ")"]);
vals = Association[Rule @@@ (StringSplit[#, "\t"] & /@ Select[StringSplit[Import["data/vds.tsv", "Text"], "\n"], # != "" &])];
num[k_] := ToExpression[StringReplace[vals[k], "e" -> "*10^"]];
nI = 2;
iSym[m_] = Integrate[k^2 Sqrt[k^2 + m^2], {k, 0, 1}, Assumptions -> m > 0]/(2 Pi^2);
iRust[m_] := ((2 + m^2) Sqrt[1 + m^2] - m^4 Log[(1 + Sqrt[1 + m^2])/m])/(16 Pi^2);
check["W01 closed form of I(M)", And @@ Table[PossibleZeroQ[FullSimplify[iSym[m] - iRust[m]]], {m, {1/10, 3/10, 7/10, 1, 3/2}}], "symbolic at five values"];
jF[m_] := ((Sqrt[1 + m^2]) - m^2 Log[(1 + Sqrt[1 + m^2])/m])/(4 Pi^2);
j0 = Integrate[k, {k, 0, 1}]/(2 Pi^2);
gc = 1/(4 nI j0);
check["W02 critical coupling G_c = Pi^2/N_I", gc == Pi^2/2 && Abs[N[gc, 20] - num["G_c"]] < 10^-9, "G_c = " <> ToString[N[gc, 12]]];
gp = 6/5 gc; gs = 4/5 gc;
m0 = mm /. FindRoot[1/(2 gp) == 2 nI jF[mm], {mm, 0.3}, WorkingPrecision -> 30];
check["W03 gap root M0", Abs[m0 - num["M0"]] < 10^-9, "M0 = " <> ToString[NumberForm[m0, 12]]];
vF[s_, p_, m_] := s^2/(4 gs) + p^2/(4 gp) - 2 nI (iRust[Sqrt[(m + s)^2 + p^2]] - 1/(8 Pi^2));
mexp = 1/50;
sol = FindMinimum[vF[s, p, mexp], {{s, 0.03}, {p, 0.35}}, WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20];
s0 = s /. sol[[2]]; p0 = p /. sol[[2]];
check["W04 minimum with m = 0.02", Abs[s0 - mexp gs/(gp - gs)] < 10^-9 && Abs[s0 - num["sigma0_m"]] < 10^-9 && Abs[p0 - num["pi0_m"]] < 10^-9,
  "sigma0 = " <> ToString[NumberForm[s0, 12]] <> ", pi0 = " <> ToString[NumberForm[p0, 12]]];
mc = m0 (1 - gs/gp);
pi2[mx_] := m0^2 - (mx + mx gs/(gp - gs))^2;
check["W05 end of the pseudoscalar phase at m_c = M0 (1 - G_S/G_P)", pi2[0.9 mc] > 0 && pi2[1.1 mc] < 0, "m_c = " <> ToString[NumberForm[mc, 12]]];

(* figures: colour-blind-safe colours (blue, orange) and different dash patterns, readable in black and white *)
Quiet[CreateDirectory["figures"]];
axes = Plot[{1000 vF[0, x, 0], 1000 vF[x, 0, 0]}, {x, -0.55, 0.55}, PlotRange -> {-0.7, 2.5},
   PlotStyle -> {{RGBColor[0, 114/255, 178/255], Thickness[0.006]}, {RGBColor[230/255, 159/255, 0], Thickness[0.006], Dashing[{0.03, 0.015}]}},
   Frame -> True, FrameLabel -> {"field value  (units of the cutoff \[CapitalLambda])", "V  (units of 10^-3 \[CapitalLambda]^4)"},
   PlotLegends -> Placed[LineLegend[{"along \[Pi] (pseudoscalar), \[Sigma] = 0", "along \[Sigma] (scalar), \[Pi] = 0"}], {0.5, 0.82}],
   PlotLabel -> "Stage I potential of Vds: G_P = 1.2 G_c, G_S = 0.8 G_c, m = 0", ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/vds_axes.pdf", axes]; Export["figures/vds_axes.png", axes, ImageResolution -> 200];
cont = ContourPlot[1000 vF[s, p, 0], {s, -0.6, 0.6}, {p, -0.6, 0.6}, Contours -> 18, ColorFunction -> "TemperatureMap",
   ContourLabels -> None, FrameLabel -> {"\[Sigma] / \[CapitalLambda]", "\[Pi] / \[CapitalLambda]"},
   PlotLabel -> "V(\[Sigma], \[Pi]) in units of 10^-3 \[CapitalLambda]^4 (m = 0); minima at \[Pi] = \[PlusMinus]M0",
   Epilog -> {PointSize[0.02], Black, Point[{{0, m0}, {0, -m0}}]}, PlotLegends -> Automatic, ImageSize -> 480, BaseStyle -> {FontSize -> 12}];
Export["figures/vds_contour.pdf", cont]; Export["figures/vds_contour.png", cont, ImageResolution -> 200];
check["W06 figures written", FileExistsQ["figures/vds_axes.pdf"] && FileExistsQ["figures/vds_contour.pdf"], "figures/vds_axes, figures/vds_contour"];

s1 = {PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]}; s0 = IdentityMatrix[2];
sg = {s0, s1[[1]], s1[[2]], s1[[3]]}; sgb = {s0, -s1[[1]], -s1[[2]], -s1[[3]]};
gm = Table[ArrayFlatten[{{0, sg[[k]]}, {sgb[[k]], 0}}], {k, 4}]; g5 = I gm[[1]].gm[[2]].gm[[3]].gm[[4]]; id4 = IdentityMatrix[4];
cc = I gm[[3]].gm[[1]];
lor = Flatten[Table[(gm[[a]].gm[[b]] - gm[[b]].gm[[a]])/4, {a, 4}, {b, a + 1, 4}], 1];
su22 = Join[lor, Table[I gm[[k]].(id4 - g5)/2, {k, 4}], Table[I gm[[k]].(id4 + g5)/2, {k, 4}], {g5/2}];
basis = Join[{cc, cc.g5}, Table[cc.gm[[k]].g5, {k, 4}]];
rho[X_] := Table[Tr[ConjugateTranspose[basis[[j]]].(Transpose[X].basis[[k]] + basis[[k]].X)]/4, {j, 6}, {k, 6}];
Hm = Array[hh, {6, 6}];
eqs = Flatten[Table[ConjugateTranspose[rho[X]].Hm + Hm.rho[X], {X, su22}]];
solH = Solve[Join[Thread[ComplexExpand[Re[eqs]] == 0], Thread[ComplexExpand[Im[eqs]] == 0]], Flatten[Hm]];
Hs = Hm /. solH[[1]]; fr = Variables[Hs];
check["W07 the invariant Hermitian form on the six pairs is unique up to a factor: diag(-1,1,1,-1,-1,-1)",
  Length[fr] == 1 && ((Hs /. fr[[1]] -> 1) == DiagonalMatrix[{-1, 1, 1, -1, -1, -1}] || (Hs /. fr[[1]] -> -1) == DiagonalMatrix[{-1, 1, 1, -1, -1, -1}]),
  "free parameters: " <> ToString[Length[fr]]];

rR = MatrixExp[-I Pi/4 KroneckerProduct[g5, PauliMatrix[3]]]; s2s3 = I PauliMatrix[2].PauliMatrix[3];
g0x = KroneckerProduct[gm[[1]], IdentityMatrix[2]]; ig5t = KroneckerProduct[I g5, PauliMatrix[3]];
check["W08 psi = exp(-i Pi g5 tau3/4) chi: psi-bar i g5 tau3 psi = chi-bar chi; the u-d pairs are unchanged",
  Simplify[ConjugateTranspose[rR].g0x.ig5t.rR] == g0x && Simplify[Transpose[rR].KroneckerProduct[cc.g5, s2s3].rR] == KroneckerProduct[cc.g5, s2s3] &&
   Simplify[Transpose[rR].KroneckerProduct[cc, s2s3].rR] == KroneckerProduct[cc, s2s3], "MatrixExp, exact"];

tau = Table[PauliMatrix[k], {k, 3}];
cur[mu_, a_] := Simplify[ConjugateTranspose[rR].g0x.KroneckerProduct[gm[[mu]], tau[[a]]].rR];
check["W09 stage-I vacuum: W1, W2 couple to the axial currents (-g^mu g5 tau2, +g^mu g5 tau1), the zeugon to the vector current g^mu tau3",
  And @@ Flatten[Table[{cur[mu, 1] == -g0x.KroneckerProduct[gm[[mu]].g5, tau[[2]]], cur[mu, 2] == g0x.KroneckerProduct[gm[[mu]].g5, tau[[1]]],
      cur[mu, 3] == g0x.KroneckerProduct[gm[[mu]], tau[[3]]]}, {mu, 4}]], "MatrixExp, exact, four values of mu"];
al = Table[gm[[1]].gm[[k]], {k, 2, 4}]; sigz = g5.al[[3]];
hA[px_, py_, pz_, mq_, q_] := px al[[1]] + py al[[2]] + pz al[[3]] + mq gm[[1]] + q sigz;
eA[px_, py_, pz_, mq_, q_] := Sort[Flatten[Table[{1, -1} Sqrt[px^2 + py^2 + (Sqrt[mq^2 + pz^2] + sgn q)^2], {sgn, {1, -1}}]]];
pt = {3/10, 1/5, 1/7, 2/5, 1/11};
mW0 = num["M0"];
(* Omega = -sum of the positive energies (Dirac sea) *)
f2int = -NIntegrate[p^2 Sin[th] 2 Pi/(2 Pi)^3 (D[Sum[2 Sqrt[(p Sin[th])^2 + (Sqrt[mW0^2 + (p Cos[th])^2] + sgn qq)^2] - 2 Sqrt[(p Sin[th])^2 + mW0^2 + (p Cos[th] + sgn qq)^2], {sgn, {1, -1}}], {qq, 2}] /. qq -> 0),
   {p, 0, 1}, {th, 0, Pi}, WorkingPrecision -> 25, PrecisionGoal -> 12]/4;
f2cl = mW0^2/(2 Pi^2) NIntegrate[k^2/(k^2 + mW0^2)^(3/2), {k, 0, 1}, WorkingPrecision -> 25];
check["W10 mass of W1, W2 at the first breaking: spectrum with the axial twist (Eigenvalues) and f_W^2 = (1/4) d^2(Omega_A - Omega_V)/dq^2 = M^2/(2 Pi^2) int k^2/E^3",
  TrueQ[FullSimplify[Sort[Eigenvalues[hA @@ pt]] == eA @@ pt]] && Abs[f2int/f2cl - 1] < 10^-8 && Abs[f2cl/num["f2_W"] - 1] < 10^-6,
  "f_W^2 = " <> ToString[CForm[N[f2int, 9]]] <> " (twist), " <> ToString[CForm[N[f2cl, 9]]] <> " (integral); m_W = g_I f_W = " <> ToString[N[Sqrt[f2cl], 6]]];
AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/vds_wolfram.txt", txt, "Text"];
