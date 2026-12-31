(* ::Package:: *)

(* This file generates Figure 3 of the article

   "Propagation failure in heterogeneous FitzHugh--Nagumo systems
   via coupled upper and lower solutions"
   by Mat\[IAcute]as Courdurier and Esteban Paduro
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
xmin = -40;
xmax = 50;
maxtime = 400;
L = 1;
Needs["NDSolve`FEM`"]


(* ::Section:: *)
(*Experiment 2: barrier (Figure 3a)*)


(* Experiment 2: testing for a barrier. Case (i): Depressed Dynamics with Recovery diffusion *)
\[Gamma] = 4.97;
pos = 5;
width = 4;
vinf = 0.01;
Clear[sg1, sg2, sg3, p, K, p1, h, f, v, g, g2, a, \[Delta], V1, W1]
filename = "Fig3a.pdf";
sg1 = 1;
sg2 = 1;
sg3 = 1;
p = 3.7;
K = 1.3;
p1 = p;

f[v_] = v (1 - v) (v - \[Alpha]);
h[v_] = Min[f[-v], -f[v]];
If[h[K] - K/\[Gamma] < 0, Print["You must choose a larger K"]]

(* Must satisfy vg(v)<0 for v small *)
g[v_] = -v;
g2[v_] = Min[-g[v], g[-v]];

eqn = FindRoot[h[v] - v/\[Gamma] == 0, {v, 0.2}];
eqn2 = FindRoot[h[v] - v/\[Gamma] == 0, {v, 1.3}];
a1 = v /. eqn;
b = v /. eqn2;

(* Step 1: the approach. *)
a = Min[1, a1];
\[Delta] = 0.2 Min[1, a1];

(* Step 3: The Summit *)
V1 = NDSolveValue[{sg1 v''[x] == Which[v[x] > vinf + 10^(-5), h[v[x]] - v[x]/\[Gamma], True, 0],
  v[0] == a, v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, a}]]}, v,
  {x, -10, 0}];
V2 = NDSolveValue[{sg2 v''[x] == h[v[x]] - v[x]/\[Gamma] + p1 g2[v[x]], v[0] == V1[0],
  v'[0] == V1'[0]}, v, {x, 0, L}];
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L], v'[L] == V2'[L]}, v,
  {x, L, L + 10}];
(* Together *)
eqnx0 = FindRoot[V3[x] == K, {x, L + 0.5}];
x0 = x /. eqnx0;

VV[x_] = Which[x < 0, V1[x], x < L, V2[x], x < x0, V3[x], True, K];
h2[v_, x_] = Which[x <= 0, h[v] - v/\[Gamma], x < L, h[v] - v/\[Gamma] + p1 g2[v], True,
  h[v] - v/\[Gamma]];
barrier = Plot[{VV[x], -VV[x]}, {x, -3, 10},
  Frame -> True,
  PlotRange -> {-1.5, 1.5},
  PlotLegends -> Placed[LineLegend[{"", ""}, LegendMarkerSize -> 23], {Left, Top}],
  FrameTicks -> {{{-1, 0, 1}, None}, {{0, 5, 10}, None}},
  FrameTicksStyle -> Directive[FontSize -> 40],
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
(*Experiment 2: simulations for different values of p (Figures 3b-3d)*)


(* Experiment 2: Testing different values of p. Case (i): Depressed Dynamics with Recovery diffusion *)
filenamePrefix = "Fig3";
\[Gamma] = 5;
pos = 5;
width = 4;
Monitor[
  Do[
    Switch[case,
      1, suffix = "b.pdf"; p = 0.11; dd2 = 1;,
      2, suffix = "c.pdf"; p = 0.12; dd2 = 1;,
      3, suffix = "d.pdf"; p = 3.7; dd2 = 1;
    ];
    g[v_, x_] = -v*Boole[x > 0]*Boole[x < L];
    mesh = ToElementMesh[Line[{{xmin}, {xmax}}], MaxCellMeasure -> 0.1];
    {V1, W1} = NDSolveValue[{D[u[t, x], t] == Laplacian[u[t, x], {x}]
      + u[t, x] (1 - u[t, x]) (u[t, x] - \[Alpha]) - w[t, x] + p g[u[t, x], x]
      + NeumannValue[0, x == xmin || x == xmax],
        \[Tau] D[w[t, x], t] == dd2 Laplacian[w[t, x], {x}] + u[t, x] - \[Gamma] w[t, x]
          + NeumannValue[0, x == xmin || x == xmax],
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
      Ticks -> {{0, 200, 400}, {-30, 0, 30}, {0, 1}},
      ImageSize -> Large,
      ImagePadding -> 70,
      LabelStyle -> 40
    ];
    Export[filenamePrefix <> suffix, g2]
    , {case, {1, 2, 3}}]
  , "Current: " <> filenamePrefix <> suffix]
