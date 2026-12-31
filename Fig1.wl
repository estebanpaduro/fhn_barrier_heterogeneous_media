(* ::Package:: *)

(* This file generates Figure 1 of the article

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
\[Alpha] = 0.4;
K = 1.5;
f[v_] = v (1 - v) (v - \[Alpha]);
h[v_] = Min[f[-v], -f[v]];
eqn = FindRoot[h[v] - v/\[Gamma] == 0, {v, 0.2}];
eqn2 = FindRoot[h[v] - v/\[Gamma] == 0, {v, 1.3}];
maxValuek = v /. eqn;
v0 = v /. eqn2;
If[\[Alpha] \[Gamma] <= 1, "\[Alpha] and \[Gamma] do not satisfy the assumptions"]
If[-f[K] - K/\[Gamma] < 0, "K must be larger"]


(* ::Section:: *)
(*Case (i): additive heterogeneity distributed over an interval (Figure 1a)*)


(* Case (i): Additive heterogeneity, distributed over an interval *)
(* This fall in the second class, requires V3'(L)>M = Sqrt[M2],
where M2 =- 2Integrate[h[v]-v/\[Gamma],{v,maxValuek ,v0}]/sg3,
this implies V3'>=\[Delta]p>0 for x>L *)
filename = "Fig1a.pdf";
sg1 = 1;
sg2 = 1;
sg3 = 1;

(* Heterogeneity: Must satisfy vg(v)<0 for v small *)
g[v_] = -v;
g2[v_] = Min[-g[v], g[-v]];

(* Step 1: the approach *)
valuek = 0.5 Min[1, maxValuek];
\[Delta] = 0.9 (maxValuek - valuek);
vinf = 0.05 valuek;
Print["Value of vinf used: ", vinf];
V1 = NDSolveValue[{sg1 v''[x] == Piecewise[{{h[v[x]] - v[x]/\[Gamma], v[x] > vinf + 10^(-5)}},
  0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]
  },
  v, {x, -10, 0}
];

(* Step 2: The climb *)
(* Compute the required speed needed in Step 3 *)
M = Sqrt[-2 Integrate[h[v] - v/\[Gamma], {v, maxValuek, v0}]/sg3];
vel = M + 0.1;
Print["Velocity M required in step 3: ", M];

eqnp1 = FindRoot[1/sg2 (h[valuek + \[Delta]] - (valuek + \[Delta])/\[Gamma]
  + p g2[valuek])/(V1'[0] + vel) == vel/\[Delta], {p, 1}];
p1 = p + 0.001 /. eqnp1;
Print["Parameter p estimated with mean value theorem: ", Replace[p, eqnp1]];

V2 = NDSolveValue[{sg2 v''[x] == h[v[x]] - v[x]/\[Gamma] + p1 g2[v[x]], v[0] == V1[0],
  v'[0] == V1'[0]}, v, {x, 0, 0.2}, AccuracyGoal -> 10];
eqn3 = FindRoot[V2[x] == valuek + \[Delta], {x, 0.05}];
L = x /. eqn3;
Print["Parameter L calculated with the numerical solution of the ODE: ", L]

(* Step 3: The Summit *)
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L], v'[L] == V2'[L]}, v,
  {x, L, L + 10}];
(* Together *)
eqnx0 = FindRoot[V3[x] == K, {x, L + 1}];
x0 = x /. eqnx0;
Print["Value of x0 obtained from the numerical solution of the ODE for v3: ", x0]
VV[x_] = Piecewise[{{V1[x], x < 0}, {V2[x], x >= 0 && x < L}, {V3[x], x >= L && x < x0}}, K];
h2[v_, x_] = Piecewise[{{h[v] - v/\[Gamma] + p1 g2[v], x >= 0 && x < L}}, h[v] - v/\[Gamma]];

(* Draw full barrier *)
barrier = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -3, 5},
  Frame -> True,
  PlotRange -> {-1.8, 1.8},
  PlotLegends -> Placed[{"", "", "", ""}, {Left, Top}],
  LabelStyle -> 24,
  ImageSize -> Large
];
barrierAux = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -3, 5}];
regionHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {L, 2}]}];

img = Show[barrier, regionHeterogeneity, barrierAux];
Print[img];
Export[filename, img]


(* ::Section:: *)
(*Case (ii): segment with depressed dynamics (Figure 1b)*)


(* Case (ii): Segment with depressed dynamics *)
filename = "Fig1b.pdf";
sg1 = 1;
sg2 = 1;
sg3 = 1;

(* Step 1: the approach *)
valuek = 0.95 Min[1, maxValuek];
vinf = 0.2 valuek;
Print["Value of vinf used: ", vinf];
V1 = NDSolveValue[{sg1 v''[x] == Piecewise[{{h[v[x]] - v[x]/\[Gamma], v[x] > vinf + 10^(-4)}},
  0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]
  },
  v,
  {x, -20, 0}
];

(* Step 2: The climb *)
(* Compute the value of p required for step 3 *)
pmin = (v0 - valuek)/V1'[0];
Print["Value v0 required for Step 3: ", v0];
Print["Parameter p estimated with explicit formula: ", pmin];
p1 = pmin + 0.001;
L = p1;
Print["Value of L calculated from p: ", L];
V2 = NDSolveValue[{sg2 v''[x] == 0, v[0] == V1[0], v'[0] == V1'[0]}, v, {x, 0, L}];

(* Step 3: The Summit *)
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L], v'[L] == V2'[L]}, v,
  {x, L, L + 10}];
eqnx0 = FindRoot[V3[x] == K, {x, 51}];
x0 = x /. eqnx0;
Print["Parameter x0 calculated with numerical solution of V3: ", x0];

VV[x_] = Piecewise[{{V1[x], x < 0}, {V2[x], x >= 0 && x < L}, {V3[x], x >= L && x < x0}}, K];
barrier = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]},
  {x, -20, L + 10},
  Frame -> True,
  PlotRange -> {-1.8, 1.8},
  PlotLegends -> Placed[{"", "", "", ""}, {Left, Top}],
  LabelStyle -> 24,
  ImageSize -> Large
];
barrierAux = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -10, L + 10}];
regionHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {L, 2}]}];

img = Show[barrier, regionHeterogeneity, barrierAux]
Export[filename, img]


(* ::Section:: *)
(*Case (iii): abrupt change in the geometry (Figure 1c)*)


(* Case (iii): Abrupt change in the geometry *)
filename = "Fig1c.pdf";
sg1 = 1;
L = 0;

(* Step 1: the approach *)
valuek = 0.9 Min[1, maxValuek];
vinf = 0.2 valuek;
Print["Value of vinf used: ", vinf];
V1 = NDSolveValue[{sg1 v''[x] == Piecewise[{{h[v[x]] - v[x]/\[Gamma], v[x] > vinf + 10^(-5)}},
  0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]
  },
  v,
  {x, -10, 0}
];

(* Step 2: The climb *)
(* We compute the change on the slope required on step 3 *)
boundDerivativeV3Squared[p_] = (1 + p)^4 V1'[0]^2;
requiredSlopeSquared[p_] = -(1 + p) 2 Integrate[h[v] - v/\[Gamma], {v, maxValuek, v0}];
eqnp = FindRoot[boundDerivativeV3Squared[p] == requiredSlopeSquared[p], {p, 6}];
Print["Parameter p estimated with integral formula: ", Replace[p, eqnp]];
p1 = Replace[p, eqnp] + 0.1;

(* Step 3: The Summit *)
sg3 = 1/(1 + p1);
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[0] == V1[0],
  v'[0] == V1'[0] + ((1 + p1)^2 - 1) V1'[0]}, v, {x, 0, 10}];
eqnx0 = FindRoot[V3[x] == K, {x, 1}];
x0 = x /. eqnx0;
Print["Parameter x0 calculated with numerical solution of V3: ", x0];

VV[x_] = Piecewise[{{V1[x], x < 0}, {V3[x], x >= 0 && x < x0}}, K];
sigma[x_] = Which[x < 0, sg1, True, sg3];
barrier = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]},
  {x, -2, 4},
  Frame -> True,
  PlotRange -> {-1.8, 1.8},
  PlotLegends -> Placed[{"", "", "", ""}, {Left, Top}],
  LabelStyle -> 24,
  ImageSize -> Large
];
barrierAux = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -2, 4}];
regionHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {5, 2}]}];

img = Show[barrier, regionHeterogeneity, barrierAux];
Print[img];
Export[filename, img];


(* ::Section:: *)
(*Case (iv): conductivity reduction in a compact region (Figure 1d)*)


(* Case (iv): An heterogeneity in the conductivity changing only in a compact region *)
filename = "Fig1d.pdf"
sg1 = 1;
sg3 = 1;
(* Step 1: the approach *)
valuek = 0.9 Min[1, maxValuek];
vinf = 0.2 valuek;
Print["Value of vinf used: ", vinf];

V1 = NDSolveValue[{sg1 v''[x] == Piecewise[{{h[v[x]] - v[x]/\[Gamma], v[x] > vinf + 10^(-5)}},
  0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]},
  v,
  {x, -10, 0}
];
(* Step 2: The climb *)
(* We compute the change on the value required on step 3 *)
Dv1[p_] = 0;
Dv2[p_] = ((1 + p)^2 - 1) V1'[0];
Print["Parameter Delta1 required for Step 3: ", v0 - valuek];
(* In the construction the only condition for p is to ensure motonicity in [0,L] *)
eqnp = FindRoot[(1/(1 + p)) (0.5 Dv2[p]^2 + V1'[0] Dv2[p])
  + Integrate[h[v] - v/\[Gamma], {v, valuek, v0}] == 0, {p, 7.7}];
Print["Parameter p estimated with integral formula: ", Replace[p, eqnp]];
p1 = p + 0.001 /. eqnp;
sg2 = 1/(1 + p1);
(* Once we have chosen p, we select the value of L so that we reach 
the required value that guarantees monotonicity for x>L, which is given by v0 *)
V2 = NDSolveValue[{sg2 v''[x] == h[v[x]] - v[x]/\[Gamma], v[0] == V1[0],
  v'[0] == (sg1^2/sg2^2) V1'[0]}, v, {x, 0, 10}];
eqn3 = FindRoot[V2[x] == v0, {x, 1}];
L = x /. eqn3;

(* Step 3: The Summit *)
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L],
  v'[L] == V2'[L] (sg2^2/sg3^2)}, v, {x, L, L + 10}];
eqnx0 = FindRoot[V3[x] == K, {x, 7}];
x0 = x /. eqnx0;
Print["Parameter x0 calculated with numerical solution of V3: ", x0];

VV[x_] = Piecewise[{{V1[x], x < 0}, {V2[x], x >= 0 && x < L}, {V3[x], x >= L && x < x0}}, K];
barrier = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]},
  {x, -6, 8},
  Frame -> True,
  PlotRange -> {-1.8, 1.8},
  PlotLegends -> Placed[{"", "", "", ""}, {Left, Top}],
  LabelStyle -> 24,
  ImageSize -> Large
];
regionHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {L, 2}]}];
barrierAux = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -6, 8}];

img = Show[barrier, regionHeterogeneity, barrierAux]
Export[filename, img]


(* ::Section:: *)
(*Case (v): conductivity increase in a compact region (Figure 1e)*)


(* Case (v): An heterogeneity in the conductivity changing only in a compact region *)
filename = "Fig1e.pdf";
sg1 = 1;
sg3 = 1;

(* Step 1: the approach *)
valuek = 0.3 Min[1, maxValuek];
vinf = 0.2 valuek;
Print["Value of vinf used: ", vinf];
valueTildek = 0.9 Min[1, maxValuek];

V1 = NDSolveValue[{sg1 v''[x] == Piecewise[{{h[v[x]] - v[x]/\[Gamma], v[x] > vinf + 10^(-5)}},
  0],
    v[0] == valuek,
    v'[0] == Sqrt[2] Sqrt[(1/sg1) Integrate[h[u] - u/\[Gamma], {u, vinf, valuek}]]},
  v,
  {x, -10, 0}
];

(* Step 2: The climb *)
(* Compute first compute the required slope for the step 3* *)
boundDerivativeV3Squared[p_] = V1'[0]^2 + ((1 + p)^3/sg1) Integrate[h[v] - v/\[Gamma],
  {v, valuek, valueTildek}];
requiredSlopeSquared[p_] = -(1/sg3) Integrate[h[v] - v/\[Gamma], {v, valueTildek, v0}];
eqnp = FindRoot[boundDerivativeV3Squared[p] == requiredSlopeSquared[p], {p, 1}];
p1 = p + 0.1 /. eqnp;
sg2 = (1 + p1);
Print["Corresponding value of p: ", Replace[p, eqnp]];

V2 = NDSolveValue[{sg2 v''[x] == h[v[x]] - v[x]/\[Gamma],
    v[0] == V1[0],
    v'[0] == (sg1^2/sg2^2) V1'[0]
  },
  v,
  {x, 0, 25}
];
eqn3 = FindRoot[V2[x] == valueTildek, {x, 1}];
L = x /. eqn3;

(* Step 3: The Summit *)
V3 = NDSolveValue[{sg3 v''[x] == h[v[x]] - v[x]/\[Gamma], v[L] == V2[L],
  v'[L] == V2'[L] (sg2^2/sg3^2)}, v, {x, L, L + 10}];
eqnx0 = FindRoot[V3[x] == K, {x, L + 1}];
x0 = x /. eqnx0;
Print["Parameter x0 calculated with numerical solution of V3: ", x0];

VV[x_] = Piecewise[{{V1[x], x < 0}, {V2[x], x >= 0 && x < L}, {V3[x], x >= L && x < x0}}, K];
barrier = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]},
  {x, -8, 26},
  Frame -> True,
  PlotRange -> {-1.8, 1.8},
  PlotLegends -> Placed[{"", "", "", ""}, {Left, Top}],
  LabelStyle -> 24,
  ImageSize -> Large
];
regionHeterogeneity = Graphics[{LightGray, Rectangle[{0, -2}, {L, 2}]}];
barrierAux = Plot[{VV[x], -VV[x], VV[x]/\[Gamma], -VV[x]/\[Gamma]}, {x, -8, 26}];

img = Show[barrier, regionHeterogeneity, barrierAux];
Print[img];
Export[filename, img];
