#!/usr/bin/env wolframscript
(* check_superfluid.wls: stage II, the spin-zero superfluid of dark spinors, in the Wolfram Language, and the three
   figures of the document on the superfluid.

   X01 NIntegrate and FindRoot solve the gap equation 1/G = 4 sum_k (1/E_- + 1/E_+) and reproduce the Rust gap;
   X02 the HS potential at the gap equals the Rust value;
   X03 the CJT functional equals the HS potential at the gap and lies below it elsewhere (five points);
   X04 the 16 x 16 Nambu-Gorkov matrix has eigenvalues +-E_- and +-E_+, each four times (Eigenvalues, one momentum);
   X05 figures written;
   X06 the gauge share of the pair coupling with computed masses; X07 the window of low density where the zeugon dominates;
   X08 the bound spin-zero pair in the vacuum.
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
AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/superfluid_wolfram.txt", txt, "Text"];
