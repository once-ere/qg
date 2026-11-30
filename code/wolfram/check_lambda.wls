#!/usr/bin/env wolframscript
(* check_lambda.wls: the estimate of the cosmological constant (zero-point energy of quantum field theory plus the
   condensation energy of the first breaking) in the Wolfram Language, and the figure of the document.

   W01 Integrate gives the zero-point energy density of one massless degree of freedom, Lambda^4/(16 Pi^2), exactly;
   W02 the observed density rho_Lambda = Omega_Lambda 3 H0^2/(8 Pi G), converted to eV^4 with the built-in units and
       constants (Quantity, UnitConvert), agrees with the Rust value;
   W03 the coefficients c and the cutoffs Lambda* agree with the Rust values;
   W04 the Planck-cutoff mismatch agrees with the Rust value;
   W05 figure written.
   Figure (figures/): lambda_cutoff, |rho(Lambda)| = |c| Lambda^4 for the dark sector alone and with the Standard
   Model, against the observed rho_Lambda (log-log).

   HOW TO RUN (from the top folder):  wolframscript -file code/wolfram/check_lambda.wls
   It reads data/lambda.tsv and data/vds.tsv and writes reports/lambda_wolfram.txt. *)

out = {"check_lambda.wls: zero-point plus condensation energy versus the observed cosmological constant (" <> $Version <> ")"};
nfail = 0; ntot = 0;
check[name_, ok_, detail_] := (ntot++; If[! TrueQ[ok], nfail++];
   AppendTo[out, name <> ": " <> If[TrueQ[ok], "PASS", "FAIL"] <> " (" <> detail <> ")"]);
readTsv[f_] := Association[Rule @@@ (StringSplit[#, "\t"] & /@ Select[StringSplit[Import[f, "Text"], "\n"], # != "" &])];
num[a_, k_] := ToExpression[StringReplace[a[k], "e" -> "*10^"]];
v = readTsv["data/lambda.tsv"]; vds = readTsv["data/vds.tsv"];
vmin = num[vds, "Vmin"];
rel[a_, b_] := Abs[a/b - 1];

per = Integrate[(1/2) 4 Pi k^2 k/(2 Pi)^3, {k, 0, lam}];
check["W01 zero-point energy density per massless degree of freedom", Simplify[per - lam^4/(16 Pi^2)] === 0, ToString[per, InputForm]];

h0 = Quantity[67.4, "Kilometers"/"Seconds"/"Megaparsecs"];
rhoQ = 0.685*3 h0^2/(8 Pi Quantity["GravitationalConstant"]) Quantity["SpeedOfLight"]^2;
rhoEV4 = QuantityMagnitude[UnitConvert[rhoQ (Quantity["ReducedPlanckConstant"] Quantity["SpeedOfLight"])^3, "Electronvolts"^4]];
check["W02 observed rho_Lambda in eV^4", rel[rhoEV4, num[v, "rho_Lambda_eV4"]] < 2*^-3,
  "rho_Lambda = " <> ToString[CForm[N[rhoEV4, 5]]] <> " eV^4, Rust " <> v["rho_Lambda_eV4"]];

cd = 0/(16 Pi^2) + vmin; ca = (36 - 98)/(16 Pi^2) + vmin;
ld = (rhoEV4/Abs[cd])^(1/4) 1000; la = (rhoEV4/Abs[ca])^(1/4) 1000;
check["W03 c and Lambda*", Max[rel[cd, num[v, "c_dark"]], rel[ca, num[v, "c_all"]], rel[ld, num[v, "Lambda_dark_meV"]], rel[la, num[v, "Lambda_all_meV"]]] < 2*^-3,
  "c_dark = " <> ToString[CForm[N[cd, 5]]] <> ", c_all = " <> ToString[CForm[N[ca, 5]]] <> ", Lambda*_dark = " <> ToString[N[ld, 5]] <> " meV, Lambda*_all = " <> ToString[N[la, 4]] <> " meV"];

mpl = QuantityMagnitude[UnitConvert[Sqrt[Quantity["ReducedPlanckConstant"] Quantity["SpeedOfLight"]^5/Quantity["GravitationalConstant"]], "Electronvolts"]];
mis = Log10[Abs[ca] mpl^4/rhoEV4];
check["W04 Planck-cutoff mismatch", Abs[mis - num[v, "planck_mismatch_log10"]] < 0.06, "log10 = " <> ToString[N[mis, 5]] <> ", Rust " <> v["planck_mismatch_log10"]];

blue = RGBColor[0.12, 0.35, 0.65]; red = RGBColor[0.75, 0.2, 0.15];
fig = LogLogPlot[{Abs[cd] x^4, Abs[ca] x^4, rhoEV4}, {x, 10^-4, 10^-1},
   PlotStyle -> {{blue, Thickness[0.006]}, {red, Thickness[0.006]}, {Black, Dashed}}, Frame -> True,
   FrameLabel -> {"cutoff \[CapitalLambda]  (eV)", "|\[Rho](\[CapitalLambda])|  (eV^4)"},
   PlotLegends -> Placed[LineLegend[{"dark sector alone: condensation energy", "with the Standard Model zero-point energy", "observed \[Rho]_\[CapitalLambda]"}], {0.32, 0.82}],
   Epilog -> {PointSize[0.015], blue, Point[Log[{ld/1000, rhoEV4}]], red, Point[Log[{la/1000, rhoEV4}]]},
   PlotLabel -> "Vacuum energy density against the cutoff", ImageSize -> 520, BaseStyle -> {FontSize -> 12}];
Export["figures/lambda_cutoff.pdf", fig]; Export["figures/lambda_cutoff.png", fig, ImageResolution -> 200];
check["W05 figure written", FileExistsQ["figures/lambda_cutoff.pdf"], "lambda_cutoff"];

AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/lambda_wolfram.txt", txt, "Text"];
