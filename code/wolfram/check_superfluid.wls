#!/usr/bin/env wolframscript
(* check_superfluid.wls: stage II, the spin-zero superfluid of dark spinors, in the Wolfram Language, and the three
   figures of the document on the superfluid.

   X01 NIntegrate and FindRoot solve the gap equation 1/G = 4 sum_k (1/E_- + 1/E_+) and reproduce the Rust gap;
   X02 the HS potential at the gap equals the Rust value;
   X03 the CJT functional equals the HS potential at the gap and lies below it elsewhere (five points);
   X04 the 16 x 16 Nambu-Gorkov matrix has eigenvalues +-E_- and +-E_+, each four times (Eigenvalues, one momentum);
   X05 figures written;
   X06 the gauge share of the pair coupling with computed masses; X07 the window of low density where the zeugon dominates;
   X08 the bound spin-zero pair in the vacuum;
   X09 the stiffness Z_s of the twisted condensate, Z_t, the phase-mode speed and the pair masses;
   X10 the evolution after a quench, with the IDA method (differential-algebraic), and its figure;
   X11 the oscillating condensate as a source of gravity: equation of state, flat FLRW universe (IDA), figure;
   X12 torsion: the axial current of the ground state vanishes;
   X13 a static self-gravitating ball of condensed pairs (Schroedinger-Poisson).
   Figures (figures/): superfluid_potentials (Omega_HS, Gamma_CJT = E_KS(lambda = 0), E_KS(lambda)), superfluid_spectrum
   (quasiparticle energies), superfluid_gap (the gap as a function of the coupling G). Units: cutoff Lambda = 1.

   HOW TO RUN (from the top folder):  wolframscript -file code/wolfram/check_superfluid.wls
   It reads data/superfluid.tsv and the three curve files of the Rust program, and writes reports/superfluid_wolfram.txt. *)

out = {"check_superfluid.wls: the superfluid by HS, CJT and KS (" <> $Version <> ")"};
nfail = 0; ntot = 0;
check[name_, ok_, detail_] := (ntot++; If[! TrueQ[ok], nfail++];
   AppendTo[out, name <> ": " <> If[TrueQ[ok], "PASS", "FAIL"] <> " (" <> detail <> ")"]);
readTsv[f_] := Association[Rule @@@ (StringSplit[#, "\t"] & /@ Select[StringSplit[Import[f, "Text"], "\n"], # != "" &])];
v = readTsv["data/superfluid.tsv"]; num[k_] := ToExpression[StringReplace[v[k], "e" -> "*10^"]];
mm = num["M"]; mu = num["mu"]; gg = num["G"];
eps[k_] := Sqrt[k^2 + mm^2]; em[k_, d_] := Sqrt[(eps[k] - mu)^2 + 4 d^2]; ep[k_, d_] := Sqrt[(eps[k] + mu)^2 + 4 d^2];
kf = Sqrt[mu^2 - mm^2];
sumk[f_] := NIntegrate[k^2 f[k], {k, 0, kf, 1}, WorkingPrecision -> 20, PrecisionGoal -> 12, MaxRecursion -> 30]/(2 Pi^2);
sinv[d_?NumericQ] := sumk[1/em[#, d] + 1/ep[#, d] &];
egF[d_?NumericQ] := -2 sumk[(em[#, d] - Abs[eps[#] - mu]) + (ep[#, d] - (eps[#] + mu)) &];
fF[d_?NumericQ] := -4 d sinv[d];
omHS[d_?NumericQ] := d^2/gg + egF[d];
cjt[d_?NumericQ] := egF[d] - 2 d fF[d] - gg fF[d]^2;
d0 = dd /. FindRoot[1/gg == 4 sinv[dd], {dd, 0.08, 0.05, 0.12}, WorkingPrecision -> 20];
check["X01 gap equation (NIntegrate, FindRoot)", Abs[d0 - num["Delta0"]] < 10^-7, "Delta0 = " <> ToString[NumberForm[d0, 10]]];
check["X02 HS potential at the gap", Abs[omHS[d0] - num["Omega0"]] < 10^-9, "Omega = " <> ToString[CForm[N[omHS[d0], 7]]]];
check["X03 CJT equals HS at the gap and lies below elsewhere", Abs[cjt[d0] - omHS[d0]] < 10^-12 && And @@ Table[cjt[x] <= omHS[x], {x, {0.02, 0.05, 0.12, 0.2, 0.25}}], "five points"];
s0 = IdentityMatrix[2]; s = PauliMatrix /@ {1, 2, 3}; sg = {s0, s[[1]], s[[2]], s[[3]]}; sgb = {s0, -s[[1]], -s[[2]], -s[[3]]};
gm = Table[ArrayFlatten[{{0, sg[[k]]}, {sgb[[k]], 0}}], {k, 4}]; g5 = I gm[[1]].gm[[2]].gm[[3]].gm[[4]]; cc = I gm[[3]].gm[[1]];
kmat = KroneckerProduct[cc.g5, I s[[2]].s[[3]]];
hOf[kv_] := KroneckerProduct[mm gm[[1]] + Sum[kv[[a]] gm[[1]].gm[[a + 1]], {a, 3}] - mu IdentityMatrix[4], s0];
bdg[kv_, d_] := ArrayFlatten[{{hOf[kv], 2 d ConjugateTranspose[kmat]}, {2 d kmat, -Transpose[hOf[-kv]]}}];
kk = 0.47; dt = 0.07; kv = kk {1, 2, 2}/3;
evs = Sort[Eigenvalues[N[bdg[kv, dt], 30]]];
an = Sort[Join[Table[em[kk, dt], 4], Table[ep[kk, dt], 4], Table[-em[kk, dt], 4], Table[-ep[kk, dt], 4]]];
check["X04 Nambu-Gorkov eigenvalues +-E_-, +-E_+ (four times each)", Max[Abs[evs - an]] < 10^-12, "largest deviation " <> ToString[CForm[N[Max[Abs[evs - an]], 3]]]];

readCurves[f_] := Module[{rows = Select[StringSplit[Import[f, "Text"], "\n"], # != "" &]}, ToExpression[StringReplace[StringSplit[#, "\t"], "e" -> "*10^"]] & /@ Rest[rows]];
pot = readCurves["data/superfluid_potentials.tsv"]; spc = readCurves["data/superfluid_spectrum.tsv"]; gsc = readCurves["data/superfluid_gapscan.tsv"];
blue = RGBColor[0, 114/255, 178/255]; orange = RGBColor[230/255, 159/255, 0]; green = RGBColor[0, 158/255, 115/255];
Quiet[CreateDirectory["figures"]];
f1 = ListLinePlot[{pot[[All, {1, 2}]] /. {x_, y_} :> {2 x, 10^4 y}, pot[[All, {1, 3}]] /. {x_, y_} :> {2 x, 10^4 y}, pot[[All, {1, 5}]] /. {x_, y_} :> {2 x, 10^4 y}},
   PlotStyle -> {{blue, Thickness[0.006]}, {orange, Thickness[0.006], Dashing[{0.03, 0.015}]}, {green, Thickness[0.005], Dashing[{0.008, 0.012}]}},
   Frame -> True, FrameLabel -> {"trial gap 2\[CapitalDelta]  (units of \[CapitalLambda])", "energy density  (units of 10^-4 \[CapitalLambda]^4)"},
   PlotLegends -> Placed[LineLegend[{"HS: \[CapitalOmega]_HS", "CJT = KS (\[Lambda] = 0)", "KS with \[Lambda] = " <> v["lambda_KS"]}], {0.3, 0.75}],
   PlotLabel -> "Effective potentials of the superfluid (M = M0, \[Mu] = 0.6 \[CapitalLambda])", PlotRange -> All, ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/superfluid_potentials.pdf", f1]; Export["figures/superfluid_potentials.png", f1, ImageResolution -> 200];
f2 = ListLinePlot[{spc[[All, {1, 2}]], spc[[All, {1, 4}]]}, PlotStyle -> {{blue, Thickness[0.006]}, {orange, Thickness[0.005], Dashing[{0.03, 0.015}]}},
   Frame -> True, FrameLabel -> {"momentum k  (units of \[CapitalLambda])", "excitation energy  (units of \[CapitalLambda])"},
   PlotLegends -> Placed[LineLegend[{"paired: E_-(k)", "unpaired: |\[CurlyEpsilon]_k - \[Mu]|"}], {0.7, 0.8}],
   Epilog -> {Dashed, Gray, Line[{{kf, 0}, {kf, 0.6}}]}, PlotLabel -> "Quasiparticle energies; the gap opens at the Fermi momentum k_F",
   PlotRange -> {0, 0.6}, ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/superfluid_spectrum.pdf", f2]; Export["figures/superfluid_spectrum.png", f2, ImageResolution -> 200];
f3 = ListLinePlot[gsc, PlotStyle -> {blue, Thickness[0.006]}, PlotMarkers -> {Automatic, 7}, Frame -> True,
   FrameLabel -> {"pair coupling G  (units of \[CapitalLambda]^-2)", "gap 2\[CapitalDelta]0  (units of \[CapitalLambda])"},
   PlotLabel -> "The gap as a function of the pair coupling (\[Mu] = 0.6 \[CapitalLambda])", ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/superfluid_gap.pdf", f3]; Export["figures/superfluid_gap.png", f3, ImageResolution -> 200];
check["X05 figures written", And @@ (FileExistsQ /@ {"figures/superfluid_potentials.pdf", "figures/superfluid_spectrum.pdf", "figures/superfluid_gap.pdf"}), "three figures"];

(* X06, X07: the gauge share of the pair coupling with computed masses, and the zeugon-dominated window.
   G = -g^2 q1 q2 <1/(q^2 + m^2)>_FS / 8 (two BCS channels, Delta_g = 2 Delta); Debye masses m^2 = g^2 sum q^2 mu k_F/pi^2;
   W1, W2 couple axially: singlet spin sum 3 + k^2/m^2 = 2 (k^2+m^2)/(k^2+m^2)... i.e. Yukawa factor 2 plus a contact. *)
vdsv = readTsv["data/vds.tsv"]; nv[k_] := ToExpression[StringReplace[vdsv[k], "e" -> "*10^"]];
gI = num["g_I"]; gN = 3/10;
avgFS[kx_, m_] := NIntegrate[1/(2 kx^2 (1 - c) + m^2), {c, -1, 1}, WorkingPrecision -> 20]/2/8;
mWt = Sqrt[nv["m_W_stage1"]^2 + num["m_W_pair"]^2];
mDx = Sqrt[gI^2 (1/2) mu kf/Pi^2]; mBx = Sqrt[num["m_B"]^2 + gN^2 2 mu kf/Pi^2];
sp = {{0, 1/Sqrt[2], -1/Sqrt[2], 0}};
spin = Table[(Conjugate[sp].KroneckerProduct[PauliMatrix[i], PauliMatrix[j]].Transpose[sp])[[1, 1]], {i, 3}, {j, 3}];
kvv = {k1, k2, k3};
axf = Simplify[-Sum[spin[[i, j]] (KroneckerDelta[i, j] + kvv[[i]] kvv[[j]]/mm2), {i, 3}, {j, 3}]];
gz6 = gI^2/4 avgFS[kf, mDx]; gw6 = -2 gI^2/4 2 avgFS[kf, mWt]; gb6 = -gN^2 avgFS[kf, mBx];
check["X06 gauge share with computed masses (singlet spin sum 3 + k^2/m^2, Debye masses, NIntegrate) agrees with Rust",
  Simplify[axf - (3 + (k1^2 + k2^2 + k3^2)/mm2)] === 0 && Max[Abs[{gz6 - num["G_Z_c"], gw6 - num["G_W_c"], gb6 - num["G_B_c"], mDx - num["m_D_derived"]}]] < 2*^-4 && gz6 + gw6 + gb6 < 0,
  "G_Z = " <> ToString[N[gz6, 5]] <> ", G_W = " <> ToString[N[gw6, 5]] <> ", G_B = " <> ToString[N[gb6, 5]] <> ", net " <> ToString[N[gz6 + gw6 + gb6, 5]]];
netW[x_?NumericQ] := Module[{mux = Sqrt[mm^2 + x^2]}, gI^2/4 avgFS[x, Sqrt[gI^2 (1/2) mux x/Pi^2]] - gI^2 avgFS[x, nv["m_W_stage1"]] - gN^2 avgFS[x, Sqrt[gN^2 2 mux x/Pi^2]]];
ksW = Exp[lk /. FindRoot[netW[Exp[lk]] == 0, {lk, Log[0.005], Log[0.05]}, Method -> "Brent", WorkingPrecision -> 20]];
check["X07 zeugon-dominated window k_F < k_F* (FindRoot) agrees with Rust", Abs[ksW/num["kF_star"] - 1] < 10^-4, "k_F* = " <> ToString[N[ksW, 6]]];
(* X08 the bound spin-zero pair in the vacuum: lowest eigenvalue of -u''/(2 m_r) + V u (NDEigenvalues, finite elements) *)
mrB = mm/2; mW1 = nv["m_W_stage1"];
alB = (gI^2/4 - gN^2)/(4 Pi); aB = 1/(alB mrB);
vB[r_] := (-(gI^2/4) + gN^2)/(4 Pi r) + gI^2 Exp[-mW1 r]/(4 Pi r);
(* NDEigenvalues returns the eigenvalues of smallest magnitude; the shift s = 2 |E_Coulomb| makes the ground state the
   one of smallest magnitude (E_n + s > |E_Coulomb| for every excited state) *)
sB = alB^2 mrB;
eB = First[NDEigenvalues[{-u''[r]/(2 mrB) + (vB[r] + sB) u[r], DirichletCondition[u[r] == 0, True]}, u[r], {r, 10^-4, 40 aB}, 1,
    Method -> {"PDEDiscretization" -> {"FiniteElement", "MeshOptions" -> {"MaxCellMeasure" -> 0.5}}}]] - sB;
check["X08 the bound spin-zero pair in the vacuum (NDEigenvalues) agrees with Rust", eB < 0 && Abs[eB/num["E_bind"] - 1] < 2*^-3,
  "E_bind = " <> ToString[CForm[N[eB, 6]]] <> ", Coulomb " <> ToString[CForm[N[-alB^2 mrB/2, 6]]]];
(* X09 Z_s (phase stiffness in space) from the twisted condensate Delta0 exp(2 i q z): BdG blocks h(k + q z) and
   -h(-k + q z)^T; energy -(1/2) sum of positive eigenvalues integrated over |k| < 1 with 12-point Gauss-Legendre panels
   (Rust: 8-point), minus the same twist without pairing (cutoff artifact); Z_s = [Omega(q) - Omega(0)]/(4 q^2 Delta0^2),
   Richardson-extrapolated from q = 0.01, 0.02. Then v_s = Sqrt[Z_s/Z_t] and the pair masses m_W = Sqrt[2 Z_s g_I^2] Delta0,
   m_B = Sqrt[2 Z_s (2 g_N)^2] Delta0 from Z_s. *)
d0v = num["Delta0"];
bdgTw[kv_, qz_, d_] := ArrayFlatten[{{hOf[kv + {0, 0, qz}], 2 d ConjugateTranspose[kmat]}, {2 d kmat, -Transpose[hOf[-kv + {0, 0, qz}]]}}];
{glx, glw} = Transpose[Table[{(Cos[Pi (i - 1/4)/(12 + 1/2)]), 0}, {i, 12}]];
glPair = Module[{x}, Transpose[{x /. NSolve[LegendreP[12, x] == 0, x, WorkingPrecision -> 30],
      With[{xs = x /. NSolve[LegendreP[12, x] == 0, x, WorkingPrecision -> 30]}, 2/((1 - xs^2) (D[LegendreP[12, y], y] /. y -> xs)^2)]}]];
edges = Join[{0.}, Table[(kf - 0.08) i/8, {i, 8}], Table[kf - 0.08 + 0.16 i/40, {i, 40}], Table[kf + 0.08 + (1 - kf - 0.08) i/8, {i, 8}]];
omTw[qz_, d_] := Module[{sum = 0.},
   Do[With[{a0 = edges[[j]], b0 = edges[[j + 1]]},
      Do[With[{k = (a0 + b0)/2 + (b0 - a0)/2 N[pk[[1]]], wk = N[pk[[2]]]},
         sum += (b0 - a0)/2 wk k^2 Sum[N[pc[[2]]] (-1/2) Total[Select[Eigenvalues[N[bdgTw[{k Sqrt[1 - N[pc[[1]]]^2], 0, k N[pc[[1]]]}, qz, d]]], # > 0 &]], {pc, glPair}]],
        {pk, glPair}]], {j, Length[edges] - 1}];
   sum/(4 Pi^2)];
omT[qz_] := omTw[qz, d0v] - omTw[qz, 0];
o0 = omT[0]; zs1 = (omT[0.01] - o0)/(4 0.01^2 d0v^2); zs2 = (omT[0.02] - o0)/(4 0.02^2 d0v^2);
zsW = (4 zs1 - zs2)/3;
ztW = sumk[1/em[#, d0v]^3 + 1/ep[#, d0v]^3 &];  (* sumk integrates over 0 < k < 1 with k_F as a break point *)
check["X09 Z_s from the twisted condensate (12-point panels), Z_t, v_s and the pair masses agree with Rust",
  Abs[zsW/num["Z_s"] - 1] < 5*^-3 && Abs[ztW/num["Z_t"] - 1] < 1*^-3 && Abs[Sqrt[zsW/ztW]/num["v_s"] - 1] < 5*^-3 &&
   Abs[Sqrt[2 zsW gI^2] d0v/num["m_W_pair"] - 1] < 5*^-3 && Abs[Sqrt[2 zsW (2 gN)^2] d0v/num["m_B"] - 1] < 5*^-3,
  "Z_s = " <> ToString[N[zsW, 6]] <> ", Z_t = " <> ToString[N[ztW, 6]] <> ", v_s = " <> ToString[N[Sqrt[zsW/ztW], 6]]];
(* X10 evolution after a quench to Delta0/2, solved as a differential-algebraic system with the IDA method of
   SUNDIALS (NDSolve, Method -> "IDA"): x' = v, 2 Z_t v' = -f, f = V'(x) (algebraic), V'(x) = 2 x/G - 8 x sum(1/E_- + 1/E_+)
   tabulated at 61 points and interpolated; the period from the returns to the lower turning point (WhenEvent); figure. *)
vpTab = Table[{x, 2 x/gg - 8 x sinv[x]}, {x, Subdivide[0.45 d0v, 1.5 d0v, 60]}];
vpI = Interpolation[vpTab, InterpolationOrder -> 5];
ret = {};
solE = NDSolve[{xq'[t] == vq[t], 2 ztW vq'[t] == -fq[t], fq[t] == vpI[xq[t]], xq[0] == d0v/2, vq[0] == 0, fq[0] == vpI[d0v/2],
     WhenEvent[vq[t] == 0 && xq[t] < d0v, AppendTo[ret, t]]}, {xq, vq, fq}, {t, 0, 3.2 num["T_quench"]},
   Method -> {"IDA"}, AccuracyGoal -> 12, PrecisionGoal -> 12, MaxStepSize -> num["T_quench"]/400];
tIDA = If[Length[ret] >= 2, (Last[ret] - First[ret])/(Length[ret] - 1), Indeterminate];
fig4 = Plot[Evaluate[xq[t]/d0v /. First[solE]], {t, 0, 3 num["T_quench"]}, PlotStyle -> {blue, Thickness[0.005]}, Frame -> True,
   FrameLabel -> {"time  (units of 1/\[CapitalLambda])", "\[CapitalDelta](t) / \[CapitalDelta]0"}, GridLines -> {None, {1}},
   PlotLabel -> "Amplitude oscillation after a quench to \[CapitalDelta]0/2 (IDA)", ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/superfluid_quench.pdf", fig4]; Export["figures/superfluid_quench.png", fig4, ImageResolution -> 200];
check["X10 evolution after a quench (NDSolve with the IDA method): period agrees with Rust; figure written",
  NumericQ[tIDA] && Abs[tIDA/num["T_quench"] - 1] < 1*^-4 && FileExistsQ["figures/superfluid_quench.pdf"],
  "period " <> ToString[N[tIDA, 8]] <> " (Rust " <> v["T_quench"] <> ")"];
(* X11 the oscillating condensate as a source of gravity: <w> by NIntegrate over the turning points (interpolated V);
   flat FLRW (H = Sqrt[rho/(3 m^2)], H = 0.05 omega_A at the start) solved as a differential-algebraic system with IDA;
   figure of the pair field and of rho a^3. *)
vTab = Table[{x, omHS[x]}, {x, Subdivide[0.45 d0v, 1.5 d0v, 60]}];
vI = Interpolation[vTab, InterpolationOrder -> 5];
v0 = omHS[d0v];
wAvg[x0_] := Module[{e0 = vI[x0], x1, xa, xb, tp, kk, uu},
   x1 = xr /. FindRoot[vI[xr] == e0, {xr, If[x0 < d0v, 1.01 d0v, 0.5 d0v], If[x0 < d0v, 1.49 d0v, 0.99 d0v]}, Method -> "Brent", WorkingPrecision -> 20];
   {xa, xb} = Sort[{x0, x1}];
   tp = 2 NIntegrate[(xb - xa)/2 Sin[th] Sqrt[ztW/(e0 - vI[(xa + xb)/2 - (xb - xa)/2 Cos[th]])], {th, 0, Pi}, WorkingPrecision -> 20, PrecisionGoal -> 10];
   kk = 2 NIntegrate[(xb - xa)/2 Sin[th] Sqrt[ztW (e0 - vI[(xa + xb)/2 - (xb - xa)/2 Cos[th]])], {th, 0, Pi}, WorkingPrecision -> 20, PrecisionGoal -> 10]/tp;
   uu = 2 NIntegrate[(xb - xa)/2 Sin[th] (vI[(xa + xb)/2 - (xb - xa)/2 Cos[th]] - v0) Sqrt[ztW/(e0 - vI[(xa + xb)/2 - (xb - xa)/2 Cos[th]])], {th, 0, Pi}, WorkingPrecision -> 20, PrecisionGoal -> 10]/tp;
   (kk - uu)/(kk + uu)];
wq = wAvg[d0v/2]; wsm = wAvg[0.95 d0v];
wAv = num["omega_A"]; m2F = (vI[d0v/2] - v0)/(3 (0.05 wAv)^2);
solF = NDSolve[{xf'[t] == vf[t], vf'[t] == -vpI[xf[t]]/(2 ztW) - 3 hf[t] vf[t], af'[t] == af[t] hf[t],
     hf[t] == Sqrt[(ztW vf[t]^2 + vI[xf[t]] - v0)/(3 m2F)], xf[0] == d0v/2, vf[0] == 0, af[0] == 1, hf[0] == Sqrt[(vI[d0v/2] - v0)/(3 m2F)]},
   {xf, vf, af, hf}, {t, 0, 60 2 Pi/wAv}, Method -> {"IDA"}, AccuracyGoal -> 12, PrecisionGoal -> 10, MaxStepSize -> 2 Pi/wAv/100];
aEnd = af[60 2 Pi/wAv] /. First[solF];
fig5 = Plot[Evaluate[{xf[t]/d0v} /. First[solF]], {t, 0, 60 2 Pi/wAv}, PlotStyle -> {{blue, Thickness[0.003]}}, Frame -> True, PlotPoints -> 2000, PlotRange -> All,
   FrameLabel -> {"time  (units of 1/\[CapitalLambda])", "\[CapitalDelta](t) / \[CapitalDelta]0"}, GridLines -> {None, {1}},
   PlotLabel -> "Pair field in an expanding universe (flat FLRW, IDA)", ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/superfluid_flrw.pdf", fig5]; Export["figures/superfluid_flrw.png", fig5, ImageResolution -> 200];
check["X11 oscillating condensate: <w> (NIntegrate) and the FLRW scale factor (IDA) agree with Rust; figure written",
  Abs[wq - num["w_quench"]] < 2*^-4 && Abs[wsm - num["w_small"]] < 2*^-5 && Abs[aEnd/num["a_end"] - 1] < 1*^-3 && FileExistsQ["figures/superfluid_flrw.pdf"],
  "<w> = " <> ToString[N[wq, 5]] <> " and " <> ToString[N[wsm, 4]] <> "; a = " <> ToString[N[aEnd, 6]]];
(* X12 torsion: the axial current of the spin-zero ground state from the eigenvectors of the Nambu-Gorkov matrix:
   <chi-dagger X chi>(k) = (1/2) sum over negative-energy eigenvectors v of v^dagger diag(X, -X^T) v (+ (1/2) tr X, zero for
   traceless X), for X = Sigma_z (summed over directions with Gauss-Legendre in cos theta and the azimuth, at three |k|)
   and X = g5 (at each k); the identity as a control gives the BCS occupation 2 (1 - xi/E_-) - 2 (1 - (eps + mu)/E_+). *)
sigZ = g5.gm[[1]].gm[[4]];
expX[kv_, xm_] := Module[{bm = N[bdgTw[kv, 0, d0v]], es, vs, xt},
   {es, vs} = Eigensystem[bm]; xt = ArrayFlatten[{{xm, 0}, {0, -Transpose[xm]}}];
   Chop[Total[Table[If[es[[i]] < 0, Conjugate[vs[[i]]].xt.vs[[i]]/(vs[[i]].Conjugate[vs[[i]]]), 0], {i, 16}]]/2, 10^-12]];
glc = glPair;
angAvg[kk_, xm_] := Sum[N[pc[[2]]]/2 Sum[expX[kk {Sqrt[1 - N[pc[[1]]]^2] Cos[ph], Sqrt[1 - N[pc[[1]]]^2] Sin[ph], N[pc[[1]]]}, xm], {ph, 0, 2 Pi - Pi/4, Pi/4}]/8, {pc, glc}];
sz = Max[Abs[Table[angAvg[kk, KroneckerProduct[sigZ, s0]], {kk, {0.2, kf, 0.8}}]]];
g5e = Max[Abs[Table[expX[{0.1, 0.2, kk}, KroneckerProduct[g5, s0]], {kk, {0.1, kf, 0.7}}]]];
ctrl = Table[{Re[expX[{0, 0, kk}, IdentityMatrix[8]]] + 4, 2 (1 - (eps[kk] - mu)/em[kk, d0v]) - 2 (1 - (eps[kk] + mu)/ep[kk, d0v]) + 4}, {kk, {0.2, kf, 0.8}}];
check["X12 torsion: <J5^z> and <J5^0> vanish in the spin-zero ground state (eigenvectors); the number density as a control",
  sz < 10^-10 && g5e < 10^-10 && Max[Abs[ctrl[[All, 1]] - ctrl[[All, 2]]]] < 10^-9,
  "largest |<Sigma_z>| = " <> ToString[CForm[N[sz, 3]]] <> ", largest |<g5>| = " <> ToString[CForm[N[g5e, 3]]] <> "; control deviation " <> ToString[CForm[N[Max[Abs[ctrl[[All, 1]] - ctrl[[All, 2]]]], 3]]]];
(* X13 static example: the Schroedinger-Poisson ground state (units hbar = G = m = 1) by shooting with NDSolve and
   bisection on eps; N R99 and the virial theorem. *)
spShoot[eps_?NumericQ] := Module[{sol, rEnd, fEnd},
   sol = NDSolve[{f''[r] + 2 f'[r]/r == 2 (vv[r] - eps) f[r], vv''[r] + 2 vv'[r]/r == 4 Pi f[r]^2,
      f[10^-6] == 1, f'[10^-6] == 0, vv[10^-6] == 0, vv'[10^-6] == 0,
      WhenEvent[f[r] < 0 || f[r] > 2, "StopIntegration"]}, {f, vv}, {r, 10^-6, 12}, WorkingPrecision -> 20, MaxSteps -> 10^6];
   rEnd = (f /. First[sol])["Domain"][[1, 2]]; fEnd = (f /. First[sol])[rEnd];
   {If[fEnd > 1, 1, -1], First[sol]}];
{lo, hi} = {0, 10};
Do[With[{mid = (lo + hi)/2}, If[First[spShoot[N[mid, 20]]] > 0, lo = mid, hi = mid]], {55}];
spSol = Last[spShoot[N[lo, 20]]];
fS = f /. spSol; dfS = Derivative[1][f] /. spSol;
rTurn = r /. FindMinimum[fS[r]^2 + 0 r, {r, 5, 3, (fS["Domain"][[1, 2]]) - 0.01}][[2]];
rTurn = Min[rTurn, fS["Domain"][[1, 2]]];
nOf[x_?NumericQ] := NIntegrate[4 Pi fS[r]^2 r^2, {r, 10^-6, x}];
nTot = nOf[rTurn];
r99 = rr /. FindRoot[nOf[rr] == 0.99 nTot, {rr, 2, 3}];
kinS = NIntegrate[1/2 dfS[r]^2 4 Pi r^2, {r, 10^-6, rTurn}];
wS = -NIntegrate[nOf[r] 4 Pi fS[r]^2 r, {r, 10^-6, rTurn}];
check["X13 static example: Schroedinger-Poisson ground state (NDSolve shooting): N R99 and the virial theorem agree with Rust",
  Abs[nTot r99/num["SP_NR99"] - 1] < 1*^-3 && Abs[(2 kinS + wS)/wS] < 1*^-3,
  "N R99 = " <> ToString[N[nTot r99, 6]] <> ", (2K + W)/|W| = " <> ToString[CForm[N[(2 kinS + wS)/Abs[wS], 3]]]];
AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/superfluid_wolfram.txt", txt, "Text"];
