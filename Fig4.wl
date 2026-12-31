(* ::Package:: *)

(* This file generates Figure 4 of the article

   "Propagation failure in heterogeneous FitzHugh--Nagumo systems
   via coupled upper and lower solutions"
   by Matías Courdurier and Esteban Paduro
   https://github.com/estebanpaduro/fhn_barrier_heterogeneous_media

   It uses the saved results in simulation4a.wl and simulation4b.wl.
   To compute them again, run Fig4_simulations.wl (this takes a long time).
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
(*Figure 4a: plot from the saved simulations*)


(* Use this to draw the plots from previously saved simulations *)
simulation4a = Import["simulation4a.wl"];
filename = "Fig4a.pdf";
simulationRescaled = SortBy[simulation4a, #[[1;;2]]&] /. {x_, y_, z_} :> {x, y, Min[z, 1]};
img = ListDensityPlot[
  simulationRescaled,
  Mesh -> None,
  InterpolationOrder -> 0,
  PlotRange -> {Full, Full, {0, 1}},
  PlotRangeClipping -> False,
  (* FrameLabel->{"p axis","L axis"}, *)
  ColorFunction -> (ColorData["GrayTones"][1 - 0.8*Round[#]]&),
  ColorFunctionScaling -> False,
  FrameTicksStyle -> Directive[FontSize -> 20],
  ImageSize -> Medium
]
Export[filename, Rasterize[img, "Image", ImageResolution -> 300, Background -> None]]


(* ::Section:: *)
(*Figure 4b: plot from the saved simulations*)


(* Use this to draw the plots from previously saved simulations *)
simulation4b = Import["simulation4b.wl"];
filename = "Fig4b.pdf";
simulationRescaled = SortBy[simulation4b, #[[1;;2]]&] /. {x_, y_, z_} :> {x, y, Min[z, 1]};
img = ListDensityPlot[
  simulationRescaled,
  Mesh -> None,
  InterpolationOrder -> 0,
  PlotRange -> {Full, Full, {0, 1}},
  PlotRangeClipping -> False,
  (* FrameLabel->{"p axis","D axis"}, *)
  ColorFunction -> (ColorData["GrayTones"][1 - 0.8*Round[#]]&),
  ColorFunctionScaling -> False,
  FrameTicksStyle -> Directive[FontSize -> 25],
  ImageSize -> Large
]
Export[filename, Rasterize[img, "Image", ImageResolution -> 300, Background -> None]]
