#!/usr/bin/env wolframscript
(* check_group.wls: the checks of the gauge group cg x ncg = (SU(2)_I x U(1)_N) x SU(2,2) of the dark spinor,
   in the Wolfram Language, in exact arithmetic (integers, rationals and I; no floating-point number is used).

   It repeats, with the built-in linear algebra of the Wolfram Language (MatrixRank, NullSpace, RowReduce,
   Eigenvalues), the statements that the Rust program qg_group proves with its own exact arithmetic:
     W01 Clifford relations;  W02 g5 = diag(-1,-1,1,1);
     W03 the 15 generators of ncg keep psi-bar psi and are traceless;  W04 they are independent (real rank 15);
     W05 the Poincare subalgebra: translations commute and turn as a vector;
     W06 the trace form on ncg has 8 positive and 7 negative eigenvalues (non-compact), on cg 4 negative (compact);
     W07 C and C g5 are Lorentz scalars;
     W08 unbroken dimensions 11, 11, 11, 7, 7, 7 for the six condensates;
     W09 the chosen condensate (C + i C g5) x (isovector along 3) leaves exactly L1..L6 and T3;
     W10 isospin charge products +1/4, +1/4, -1/4 in the T3 = 0 triplet pair;
     W11 the discrete element g = i (1 x i s1) keeps the condensate, reverses T3, g^2 = +1;
     W12 stage I: <psi-bar i g5 tau3 psi> leaves Lorentz + D + T3 + N (dimension 9);
     W13 stage I + stage II (pair C g5 x i s2 s3): Lorentz + T3 (dimension 7).

   HOW TO RUN (from the top folder of the repository):
       wolframscript -file code/wolfram/check_group.wls
   It writes reports/group_wolfram.txt and prints the same lines. *)

out = {"check_group.wls: the gauge group in the Wolfram Language (" <> $Version <> ")"};
nfail = 0; ntot = 0;
check[name_, ok_, detail_] := (ntot++; If[! TrueQ[ok], nfail++];
   AppendTo[out, name <> ": " <> If[TrueQ[ok], "PASS", "FAIL"] <> " (" <> detail <> ")"]);

s0 = IdentityMatrix[2]; s = {PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
sig = {s0, s[[1]], s[[2]], s[[3]]}; sigb = {s0, -s[[1]], -s[[2]], -s[[3]]};
gam = Table[ArrayFlatten[{{0, sig[[m]]}, {sigb[[m]], 0}}], {m, 4}];
eta = DiagonalMatrix[{1, -1, -1, -1}]; id4 = IdentityMatrix[4];
g5 = I gam[[1]].gam[[2]].gam[[3]].gam[[4]]; g0 = gam[[1]];
pL = (id4 - g5)/2; pR = (id4 + g5)/2;

check["W01 Clifford relations", And @@ Flatten@Table[gam[[a]].gam[[b]] + gam[[b]].gam[[a]] == 2 eta[[a, b]] id4, {a, 4}, {b, 4}], "16 products"];
check["W02 g5 = diag(-1,-1,1,1)", g5 == DiagonalMatrix[{-1, -1, 1, 1}], "chiral basis"];

lor = Flatten[Table[(gam[[a]].gam[[b]] - gam[[b]].gam[[a]])/4, {a, 4}, {b, a + 1, 4}], 1];
trn = Table[I gam[[m]].pL, {m, 4}]; spc = Table[I gam[[m]].pR, {m, 4}]; dil = {g5/2};
ncg = Join[lor, trn, spc, dil];
check["W03 ncg keeps psi-bar psi, traceless", And @@ ((ConjugateTranspose[#].g0 + g0.# == 0 id4 && Tr[#] == 0) & /@ ncg), "15 generators"];
rv[x_] := Flatten[{Re[x], Im[x]}];
check["W04 ncg generators independent", MatrixRank[rv /@ ncg] == 15, "real rank " <> ToString[MatrixRank[rv /@ ncg]]];
okP = And @@ Flatten@Table[trn[[a]].trn[[b]] == trn[[b]].trn[[a]], {a, 4}, {b, 4}] &&
   And @@ Flatten@Table[MatrixRank[rv /@ Append[trn, l.p - p.l]] == 4, {l, lor}, {p, trn}];
check["W05 Poincare subalgebra", okP, "translations commute and turn as a vector"];

gram[g_] := Table[Re[Tr[x.y]], {x, g}, {y, g}];
ev = Eigenvalues[gram[ncg]];
iso = Table[KroneckerProduct[id4, I s[[a]]/2], {a, 3}]; nn = I IdentityMatrix[8];
cgList = Append[iso, nn]; evc = Eigenvalues[gram[cgList]];
check["W06 trace form: ncg (8+,7-), cg negative definite",
  Count[ev, _?Positive] == 8 && Count[ev, _?Negative] == 7 && Count[evc, _?Negative] == 4,
  "ncg " <> ToString[{Count[ev, _?Positive], Count[ev, _?Negative]}] <> ", cg negative " <> ToString[Count[evc, _?Negative]]];

cc = I gam[[3]].gam[[1]]; cg5 = cc.g5;
check["W07 C and C g5 are Lorentz scalars", And @@ Flatten@Table[Transpose[l].m + m.l == 0 id4, {m, {cc, cg5}}, {l, lor}], "6 Lorentz generators"];

gens = Join[KroneckerProduct[#, s0] & /@ ncg, iso, {nn}];
names = Join[Table["L" <> ToString[k], {k, 6}], Table["P" <> ToString[k], {k, 4}], Table["K" <> ToString[k], {k, 4}], {"D", "T1", "T2", "T3", "N"}];
unbroken[m_] := NullSpace[Transpose[rv[Transpose[#].m + m.#] & /@ gens]];
symIso = Table[I s[[2]].s[[a]], {a, 3}];
iso3 = symIso[[3]]; iso12 = symIso[[1]] + I symIso[[2]];
cases = {{cc, iso3}, {cg5, iso3}, {cc + cg5, iso3}, {cc + I cg5, iso3}, {cc + 2 I cg5, iso3}, {cc + I cg5, iso12}};
dims = Length[unbroken[KroneckerProduct[#[[1]], #[[2]]]]] & /@ cases;
check["W08 unbroken dimensions of six condensates", dims == {11, 11, 11, 7, 7, 7}, "found " <> ToString[dims]];

ub = RowReduce[unbroken[KroneckerProduct[cc + I cg5, iso3]]];
expected = Table[UnitVector[19, k], {k, {1, 2, 3, 4, 5, 6, 18}}];
check["W09 chosen condensate leaves L1..L6 and T3", Sort[ub] == Sort[expected],
  StringRiffle[Table[StringRiffle[MapThread[If[#1 =!= 0, ToString[#1] <> " " <> #2, Nothing] &, {v, names}], " + "], {v, ub}], ", "]];

u = {1, 0}; d = {0, 1}; st = (Flatten[Outer[Times, u, d]] + Flatten[Outer[Times, d, u]])/Sqrt[2];
prods = Table[st.KroneckerProduct[s[[a]]/2, s[[a]]/2].st, {a, 3}];
check["W10 isospin charge products in the T3 = 0 pair", prods == {1/4, 1/4, -1/4}, "found " <> ToString[prods, InputForm]];

gU = I KroneckerProduct[id4, I s[[1]]]; mC = KroneckerProduct[cc + I cg5, iso3]; t3g = iso[[3]];
check["W11 UNK: g = i (1 x i s1) keeps the condensate, reverses T3, g^2 = +1",
  Transpose[gU].mC.gU == mC && Inverse[gU].t3g.gU == -t3g && gU.gU == IdentityMatrix[8], "discrete unbroken element"];

phStab[G_] := NullSpace[Transpose[rv[#.G - G.#] & /@ gens]];
ig5 = KroneckerProduct[I g5, s[[3]]];
st1 = RowReduce[phStab[ig5]]; exp1 = Table[UnitVector[19, k], {k, {1, 2, 3, 4, 5, 6, 15, 18, 19}}];
check["W12 stage I: <psi-bar i g5 tau3 psi> leaves Lorentz + D + T3 + N (9); psi-bar psi leaves 19",
  Sort[st1] == Sort[exp1] && Length[phStab[IdentityMatrix[8]]] == 19, "dimension " <> ToString[Length[st1]]];
mP = KroneckerProduct[cc.g5, iso3];
st2 = RowReduce[NullSpace[Join[Transpose[rv[#.ig5 - ig5.#] & /@ gens], Transpose[rv[Transpose[#].mP + mP.#] & /@ gens]]]];
check["W13 stage I + stage II (C g5 x i s2 s3): Lorentz + T3 (7)", Sort[st2] == Sort[expected], "dimension " <> ToString[Length[st2]]];

AppendTo[out, "verdict: " <> ToString[ntot - nfail] <> " of " <> ToString[ntot] <> " checks pass: " <> If[nfail == 0, "ALL PASS", ToString[nfail] <> " FAILED"]];
txt = StringRiffle[out, "\n"] <> "\n";
WriteString[$Output, txt];
Export["reports/group_wolfram.txt", txt, "Text"];
