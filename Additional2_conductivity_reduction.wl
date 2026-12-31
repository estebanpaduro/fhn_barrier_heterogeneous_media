(* ::Package:: *)

(* Additional experiment 2: localized conductivity reduction, case (iv).
   This experiment is not included in the current version of the article

   "Propagation failure in heterogeneous FitzHugh--Nagumo systems
   via coupled upper and lower solutions"
   by Matías Courdurier and Esteban Paduro
   https://github.com/estebanpaduro/fhn_barrier_heterogeneous_media
*)


(* ::Section:: *)
(*Setup*)


(* Work in the folder that contains this file, both from the notebook interface
   and from the command line (wolframscript -file name.wl) *)
SetDirectory[Which[
  $InputFileName =!= "", DirectoryName[ExpandFileName[$InputFileName]],
  $ScriptCommandLine =!= {}, DirectoryName[ExpandFileName[First[$ScriptCommandLine]]],
  True, NotebookDirectory[]
]];

\[Tau] = 500;
\[Alpha] = 0.3;
\[Gamma] = 5;
xmin = -40;
xmax = 50;
maxtime = 400;
Needs["NDSolve`FEM`"]


(* ::Section:: *)
(*Additional experiment 2: barrier*)


(* Additional experiment 2: testing for a barrier. Case(iv): Localized abrupt geometric change *)
Clear[sg1, sg2, sg3, p, K, p1, h, f, v, g, g2, a, \[Delta], V1, W1]
filename = "Additional2a.pdf";
p = 11;
L = 0.8;
sg1 = 1;
sg2 = 1/(p + 1);
sg3 = 1;
K = 1.3;
vinf = 0.005;
p1 = p;
(* Must satisfy hypothesis H1 *)
f[v_] = v (1 - v) (v - \[Alpha]);
h[v_] = Min[f[-v], -f[v]];
If[h[K] - K/\[Gamma] < 0, Print["You must choose a larger K"]]

eqn = FindRoot[h[v] - v/\[Gamma] == 0, {v, 0.2}];
maxValuek = v /. eqn;

(* Step 1: the approach. *)
valuek = Min[1, maxValuek];
If[vinf > valuek, Print["You must choose a smaller vinf"]]

(* Step 3: The Summit *)
V1 = NDSolveValue[{sg1 v''[x] == Which[v[x] > vinf + 10^(-5), h[v[x]] - v[x]/\[Gamma], True, 0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]},
  v,
  {x, -10, 0}
];
V2 = NDSolveValue[{sg2 v''[x] == h[v[x]] - v[x]/\[Gamma], v[0] == V1[0],
  v'[0] == (2 p1 + p1^2) V1'[0]}, v, {x, 0, L}];
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L],
  v'[L] == (1/(2 p1 + p1^2)) V2'[L]}, v, {x, L, L + 10}];
(* Together *)
eqnx0 = FindRoot[V3[x] == K, {x, L + 0.5}];
x0 = x /. eqnx0;

VV[x_] = Which[x < 0, V1[x], x < L, V2[x], x < x0, V3[x], True, K];
barrier = Plot[{VV[x], -VV[x]}, {x, -3, 10},
  Frame -> True,
  PlotRange -> {-1.5, 1.5},
  PlotLegends -> Placed[LineLegend[{"", ""}, LegendMarkerSize -> 23], {Left, Top}],
  FrameTicksStyle -> Directive[FontSize -> 20],
  FrameTicksStyle -> Directive[FontSize -> 25],
  ImageSize -> Large
];
barrierAux = Plot[{VV[x], -VV[x]}, {x, -3, 10}];
rectangleHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {L, 2}]}];

(* Initial Data *)
pos = 5;
width = 4;
v0[x_] = Piecewise[{{0, x < pos - width},
  {0.5 (1 + Cos[Pi (x - pos)/width]), pos - width <= x <= pos + width}, {0, x > pos + width}}];
initialData = Plot[v0[x], {x, -4, 10}, PlotStyle -> {Black, Dashed},
  PlotLegends -> Placed[LineLegend[{""}, LegendMarkerSize -> 25], {Left, Top}]];

img = Show[barrier, rectangleHeterogeneity, barrierAux, initialData]
Export[filename, img]


(* ::Section:: *)
(*Additional experiment 2: simulations for different values of p*)


(* Additional experiment 2: Testing different values of p. Case(iv): Localized abrupt geometric change *)
filenamePrefix = "Additional2";
pos = 5;
width = 4;
Monitor[
  Do[
    Switch[case,
      1, suffix = "b.pdf"; p = 1.37; L = 0.8;,
      2, suffix = "c.pdf"; p = 1.38; L = 0.8;,
      3, suffix = "d.pdf"; p = 11; L = 0.8;
    ];
    r1 = 1; r2 = r1/(1 + p);
    rr[x_] = Piecewise[{{r1, x < 0}, {r2, x >= 0}}];
    aa[x_] = rr[x];
    bb[x_] = rr[x]^2;
    mesh = ToElementMesh[Line[{{xmin}, {xmax}}], MaxCellMeasure -> 0.05];
    {V1, W1} = NDSolveValue[{D[u[t, x], t] == (1/aa[x]) D[bb[x] D[u[t, x], x], x]
      + u[t, x] (1 - u[t, x]) (u[t, x] - \[Alpha]) - w[t, x]
      + NeumannValue[0, x == xmin || x == xmax],
        \[Tau] D[w[t, x], t] == u[t, x] - \[Gamma] w[t, x],
        u[0, x] == 0.5 (1 + Cos[Pi (x - pos)/width])*Boole[Abs[x - pos] <= width],
        w[0, x] == 0},
      {u, w},
      {t, 0, maxtime},
      Element[x, mesh],
      Method -> {"MethodOfLines", "SpatialDiscretization" -> {"FiniteElement"}}
    ];
    g2 = ListLinePlot3D[Table[Table[{t, x, V1[t, x]}, {x, xmin, xmax, 0.2}],
      {t, 0, maxtime, 25}],
      PlotRange -> {-0.5, 1.5},
      ScalingFunctions -> {"Reverse", None, None},
      (* AxesLabel->{"time","x axis","v axis"}, *)
      ViewPoint -> {5, 2, 3.5},
      Ticks -> {Table[k, {k, 0, 400, 100}], {-25, 0, 25, 50}, {0, 0.5, 1}},
      ImageSize -> Large,
      ImagePadding -> 30,
      LabelStyle -> 20
    ];
    Export[filenamePrefix <> suffix, g2]
    , {case, {1, 2, 3}}]
  , "Current: " <> filenamePrefix <> suffix]
Print["Done!"]
