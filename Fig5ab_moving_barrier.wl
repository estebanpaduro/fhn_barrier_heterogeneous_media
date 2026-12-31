(* ::Package:: *)

(* This file generates Figures 5a and 5b of the article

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

\[Gamma] = 4;
\[Alpha] = 0.7;
K1 = 3;
ep = 0.001;
K2 = K1/\[Gamma];
c[ep_] = ep^0.5;
\[CurlyEpsilon] = 10^(-6);
deltaX = 50;
maxClimb = 5.9;
a = 1;
\[Tau] = 1/ep;
Print["Choosen speed:", c[ep]]
sg1 = 1;
sg2 = 1;
sg3 = 1;
xmin = -50;
xmax = 50;
maxtime = 20;

f[v_] = v (1 - v) (v - \[Alpha]);
h[v_] = Min[f[-v], -f[v]];

If[-f[K1] - K1^3/2 < 0, Print["You must choose a larger K1"]]
If[K1^3/2 - K2 <= 0, Print["You must choose a larger K1"]]
filename1 = "Fig5a.pdf";
filename2 = "Fig5b.pdf";

Needs["NDSolve`FEM`"]


(* ::Section:: *)
(*Experiment 3: construction of the barrier (Figure 5a)*)


(* Experiment 3. Figure 5a. Testing for a barrier. Homogeneous case *)
f[v_] = v (1 - v) (v - \[Alpha]);
h[v_] = Min[f[-v], -f[v]];
Amat = {{0, 1, 0}, {\[Alpha], c[ep], -1}, {ep/c[ep], 0, -ep \[Gamma]/c[ep]}};
\[Kappa] = Max[Eigenvalues[Amat]];
{VV1, UU1, WW1} = NDSolveValue[{
    s v'[s] == -v[s] + (1/\[Kappa]) u[s],
    s u'[s] == -(1/\[Kappa]) v[s] (1 - s v[s]) (s v[s] - \[Alpha]) + (c[ep]/\[Kappa] - 1) u[s]
      - (1/\[Kappa]) w[s],
    s w'[s] == ep/(\[Kappa] c[ep]) (v[s] - \[Gamma] w[s]) - w[s],
    v[\[CurlyEpsilon]] == a,
    u[\[CurlyEpsilon]] == \[Kappa] a,
    w[\[CurlyEpsilon]] == ep/(c[ep] \[Kappa] + ep \[Gamma])
  }, {v, u, w}, {s, \[CurlyEpsilon], 1}];
Print["Step 1: the approach"]
Print[Plot[{Exp[\[Kappa] x] VV1[Exp[\[Kappa] x]], Exp[\[Kappa] x] WW1[Exp[\[Kappa] x]]},
  {x, -3, 0}, PlotRange -> All, ImageSize -> Small]];
If[VV1[1] > 0,
  {V1, U1, W1} = NDSolveValue[{v'[x] == u[x],
      u'[x] == h[v[x]] + c[ep] u[x] - w[x],
      w'[x] == ep/c[ep] (v[x] - \[Gamma] w[x]),
      v[0] == VV1[1],
      u[0] == UU1[1],
      w[0] == WW1[1]
    }
    , {v, u, w}, {x, 0, maxClimb}];
  Print["Step 2: The Climb"];
  Print[Plot[V1[x], {x, 0, maxClimb}, ImageSize -> Small]];

  If[Max[Table[V1[x], {x, 0, maxClimb, 0.1}]] > K1,
    Print["Construction Successful"]
  ]
]


(* ::Section:: *)
(*Experiment 3: drawing the barrier (Figure 5a)*)


(* Drawing the barrier *)
eqn = FindRoot[V1[xx] == K1, {xx, maxClimb}];
x0 = xx /. eqn;
{W2} = NDSolveValue[{w'[x] == ep/c[ep] (K1 - \[Gamma] w[x]),
    w[x0] == W1[x0]
  }
  , {w}, {x, x0, x0 + deltaX}];
g1 = Plot[{Piecewise[{{Exp[\[Kappa] x] VV1[Exp[\[Kappa] x]], x <= 0},
  {V1[x], (x > 0) && (x <= x0)}, {K1, x > x0}}],
    -Piecewise[{{Exp[\[Kappa] x] VV1[Exp[\[Kappa] x]], x <= 0}, {V1[x], (x > 0) && (x <= x0)},
      {K1, x > x0}}],
    Piecewise[{{Exp[\[Kappa] x] WW1[Exp[\[Kappa] x]], x <= 0}, {W1[x], (x > 0) && (x <= x0)},
      {W2[x], x > x0}}],
    -Piecewise[{{Exp[\[Kappa] x] WW1[Exp[\[Kappa] x]], x <= 0}, {W1[x], (x > 0) && (x <= x0)},
      {W2[x], x > x0}}]
  },
  {x, -5, 20},
  Frame -> True,
  PlotRange -> {-3.5, 3.5},
  PlotLegends -> Placed[LineLegend[{"", "", "", ""}, LegendMarkerSize -> 23], {Left, Top}],
  FrameTicksStyle -> Directive[FontSize -> 20],
  ImageSize -> Large];
g2 = Plot[{K1, K2}, {x, 0, 50},
  PlotStyle -> {{Dashed, ColorData[97, 1]}, {Dashed, ColorData[97, 3]}}];
labelK1 = Graphics[Text[Style["K1", FontSize -> 20], {-1, K1}, {0, 0}]];
labelK2 = Graphics[Text[Style["K2", FontSize -> 20], {-1, K2}, {0, 0}]];

pos = 6.7;
width = 3.2;
scale = 3;
v0[x_] = Piecewise[{{0, x < pos - width},
  {0.5 scale (1 + Cos[Pi (x - pos)/width]), pos - width <= x <= pos + width},
  {0, x > pos + width}}];
initialData = Plot[v0[x], {x, -4, 10}, PlotStyle -> {Black, Dashed},
  PlotLegends -> Placed[LineLegend[{""}, LegendMarkerSize -> 25], {Left, Top}]];
img = Show[g1, g2]
Export[filename1, img]


(* ::Section:: *)
(*Experiment 3: solutions for different initial data (Figure 5b)*)


(* Experiment 3. Figure 5b. Testing for different initial values. Homogeneous case *)
barrierV[x_] = Piecewise[{{Exp[\[Kappa] x] VV1[Exp[\[Kappa] x]], x <= 0},
  {V1[x], (x > 0) && (x <= x0)}, {K1, x > x0}}];
g1a = Plot[{},
  {x, -10, 15},
  Frame -> True,
  PlotRange -> {{-10, 15}, {-3.5, 3.5}},
  PlotLegends -> Placed[LineLegend[{"", ""}, LegendMarkerSize -> 23], {Left, Top}],
  FrameTicksStyle -> Directive[FontSize -> 20],
  ImageSize -> Large
];
g1b = Table[Plot[barrierV[x + c[ep] t],
    {x, -30, 30},
    PlotRange -> {-3.5, 3.5},
    PlotStyle -> Directive[StandardBlue, Opacity[(10 + t)/31], Thick],
    PlotPoints -> 300
  ], {t, 0, 20, 5}];
g1c = Table[Plot[-barrierV[x + c[ep] t],
    {x, -30, 30},
    PlotStyle -> Directive[StandardOrange, Opacity[(10 + t)/31], Thick],
    PlotPoints -> 300
  ], {t, 0, 20, 5}];

filenamePrefix = "Fig5";
pos = 5;
width = 4;
plotList = {g1a, g1b, g1c};
Monitor[
  Do[
    Switch[case,
      1, subfigure = "Initial Data 1"; pos = 3; width = 6; scale = 1.02; lineColor = DarkGray;,
      2, subfigure = "Initial Data 2"; pos = 6.7; width = 3.2; scale = 3; lineColor = Pink;
    ];
    mesh = ToElementMesh[Line[{{xmin}, {xmax}}], MaxCellMeasure -> 0.1];
    {VVV1, WWW1} = NDSolveValue[{D[u[t, x], t] == Laplacian[u[t, x], {x}]
      + u[t, x] (1 - u[t, x]) (u[t, x] - \[Alpha]) - w[t, x]
      + NeumannValue[0, x == xmin || x == xmax],
      \[Tau] D[w[t, x], t] == u[t, x] - \[Gamma] w[t, x],
        u[0, x] == 0.5 scale (1 + Cos[Pi (x - pos)/width])*Boole[Abs[x - pos] <= width],
        w[0, x] == 0},
      {u, w},
      {t, 0, maxtime},
      Element[x, mesh],
      Method -> {"MethodOfLines", "SpatialDiscretization" -> {"FiniteElement"}}
    ];
    g2 = ListLinePlot[Table[Table[{x, VVV1[t, x]}, {x, -5, 15, 0.2}],
      {t, {0, 0.15, 0.8, 2, 4, 8}}],
      PlotRange -> All,
      PlotStyle -> Table[Directive[lineColor, Opacity[o], Thick],
        {o, {0.3, 0.4, 0.5, 0.7, 0.8, 1.0}}]
    ];
    AppendTo[plotList, g2];
    , {case, {1, 2}}]
  , "Current: " <> subfigure]
Print["Done!"]
img2 = Show[plotList]
Export[filename2, img2]
