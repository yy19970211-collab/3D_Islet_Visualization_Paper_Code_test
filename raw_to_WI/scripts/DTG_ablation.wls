(* ============================================================================
   Ablation cohort (18 islets): automatic WI extraction from raw_data.
   Executes the islet's own 3D analysis notebook (manual delta annotation; export
   cells skipped), loads the user-provided testmean/slowseg selections from
   segfeature/, appends the automatic batch wave-origin analysis, FRC and average_*
   calculations, and exports the 12 standard .mat outputs (including
   10G_1_round_rlt.mat and 10G_abla_rlt.mat). $IterationLimit = Infinity is set
   so long notebooks and wave analyses complete without the default iteration cap.
   Usage:
     wolframscript -file DTG_ablation.wls <Islet> [rawCohortRoot] [outCohortRoot]
   Paths (no absolute paths are embedded):
     rawCohortRoot = <package>/raw_data/ablation/DTG_ablation_Interagted
     outCohortRoot = <package>/rerun_WIs/ablation
   The package root comes from WI_PACKAGE_ROOT, else from this script's
   location, else the current directory. WI_RAW_ROOT and WI_OUT_ROOT override
   the raw_data and rerun_WIs roots.
   ============================================================================ *)
$IterationLimit = Infinity;
args = Rest[$ScriptCommandLine];
If[Length[args] < 1,
  Print["usage: wolframscript -file DTG_ablation.wls <Islet> [rawCohortRoot] [outCohortRoot]"];
  Exit[2]];
isl = args[[1]];
pkgRoot = Which[
   StringQ[Environment["WI_PACKAGE_ROOT"]] && StringLength[Environment["WI_PACKAGE_ROOT"]] > 0,
     Environment["WI_PACKAGE_ROOT"],
   StringQ[$InputFileName] && StringLength[$InputFileName] > 0,
     ParentDirectory[ParentDirectory[DirectoryName[ExpandFileName[$InputFileName]]]],
   True, Directory[]];
rawBase = If[StringQ[Environment["WI_RAW_ROOT"]] && StringLength[Environment["WI_RAW_ROOT"]] > 0,
   Environment["WI_RAW_ROOT"], FileNameJoin[{pkgRoot, "raw_data"}]];
outBase = If[StringQ[Environment["WI_OUT_ROOT"]] && StringLength[Environment["WI_OUT_ROOT"]] > 0,
   Environment["WI_OUT_ROOT"], FileNameJoin[{pkgRoot, "rerun_WIs"}]];
rawGroupRoot = If[Length[args] >= 2, args[[2]], FileNameJoin[{rawBase, "ablation", "DTG_ablation_Interagted"}]];
outCohortRoot = If[Length[args] >= 3, args[[3]], FileNameJoin[{outBase, "ablation"}]];
root = rawGroupRoot;
outroot = outCohortRoot;
dir = FileNameJoin[{root, isl}];
segdir = FileNameJoin[{dir, "segfeature"}];
requiredInputs = {"calcium.mat", "position.mat", "segtime.mat", "cells.mat"};
missingInputs = Select[requiredInputs, (! FileExistsQ[FileNameJoin[{dir, #}]]) &];
If[missingInputs =!= {},
  Print["ERROR: missing raw inputs in ", dir, ": ", missingInputs];
  Exit[2]];
segRequired = {"testmean10G1.mat", "testmean10Gabla.mat", "slowse10G1.mat", "slowse10Gabla.mat"};
segMissing = Select[segRequired, (! FileExistsQ[FileNameJoin[{dir, "segfeature", #}]]) &];
If[segMissing =!= {},
  Print["ERROR: missing segfeature inputs in ", segdir, ": ", segMissing];
  Exit[2]];

If[! FileExistsQ[FileNameJoin[{dir, "3D all labeled analysis v4_0.nb"}]],
  Print["ERROR: analysis notebook not found in ", dir];
  Exit[2]];
If[! DirectoryQ[outCohortRoot], CreateDirectory[outCohortRoot]];
If[! DirectoryQ[FileNameJoin[{outCohortRoot, isl}]],
  CreateDirectory[FileNameJoin[{outCohortRoot, isl}]]];
Print["==== ", isl, " ===="];
Print["raw dir: ", dir];
Print["out dir: ", FileNameJoin[{outCohortRoot, isl}]];
$HistoryLength = 0;

(* ---------- execute the notebook cells (their manual annotation) ---------- *)
nb = Quiet@Get[FileNameJoin[{dir, "3D all labeled analysis v4_0.nb"}]];
cells = Cases[nb, Cell[c_BoxData, "Input", ___] :> c[[1]], Infinity];
Do[
  box = cells[[i]];
  helds = If[Head[box] === List, ToExpression[#, StandardForm, HoldComplete] & /@ box, {ToExpression[box, StandardForm, HoldComplete]}];
  Do[If[Head[h] === HoldComplete,
     e = h /. HoldPattern[NotebookDirectory[]] :> (dir <> "\\");
     If[! FreeQ[e, Export], Null, Quiet@ReleaseHold[e]]], {h, helds}];
  , {i, Length[cells]}];
Print["==== ", isl, " ====  notebook executed; imgg ", Dimensions[imgg]];

(* ---------- override testmean / slowseg from segfeature ---------- *)
loadTM[f_] := Module[{x}, x = Import[FileNameJoin[{segdir, f}]];
   Which[x === {}, {}, Dimensions[x] === {1, 0}, {}, True, x[[1]]]];
loadSL[f_] := Module[{x}, x = Import[FileNameJoin[{segdir, f}]];
   Which[x === {}, {}, Dimensions[x] === {1, 0}, {}, True, Flatten[x]]];
testmean10G1 = loadTM["testmean10G1.mat"];
testmean10Gabla = loadTM["testmean10Gabla.mat"];
slowseg10G1 = loadSL["slowse10G1.mat"];
slowseg10Gabla = loadSL["slowse10Gabla.mat"];
Print["  segfeature: nOsc10G1=", Length[testmean10G1], "  nOsc10Gabla=", Length[testmean10Gabla],
      "  slow10G1=", slowseg10G1, "  slow10Gabla=", slowseg10Gabla];

(* ---------- injected helpers (identical to only3D_rerun_islet.wls) ---------- *)
FIRSTact[signal_, ampvalue_, ampmin_] := Module[{tempo, amp}, amp = Max[signal] - Min[signal];
  If[amp < ampmin, {Length[signal], 0, amp}, tempo = FirstPosition[normalizes[signal], n_ /; n > ampvalue][[1]]; {tempo, amp*(ampvalue/tempo), amp}]];
FRCactive[set_, ampthre_, fir_: 0.25, end_: 0.75] := Module[{norms, firtime, endtime},
  If[Max[set] - Min[set] < ampthre, 1000, norms = normalizes[set];
    firtime = FirstPosition[norms, n_ /; n > fir][[1]];
    endtime = Max[FirstPosition[norms, n_ /; n > end][[1]], firtime + 1]; Mean[{firtime, endtime}]]];
actvelocity[set_, fir_: 0.25, end_: 0.75] := Module[{norms, firtime, endtime},
  norms = normalizes[set]; firtime = FirstPosition[norms, n_ /; n > fir][[1]];
  endtime = Max[FirstPosition[norms, n_ /; n > end][[1]], firtime + 1];
  {(set[[endtime]] - set[[firtime]])/(endtime - firtime), (norms[[endtime]] - norms[[firtime]])/(endtime - firtime), firtime, endtime}];
angleFunction[x_, y_] := Mod[ArcTan[x, y], 2*Pi];
specexp2[cwt_, sT1_, sT2_] := Module[{values, scales}, values = cwt[All, "Values"][[All, sT1 ;; sT2]]; scales = Reverse[Values[cwt["Scales"]]]; Sqrt[(Total[Abs[#1]^2] &) /@ values*scales]];
intspecexp2[signal_, wavesele_, sT1_, sT2_] := Module[{cwt}, cwt = ContinuousWaveletTransform[signal, GaborWavelet[wavesele], {16, 12}]; specexp2[cwt, sT1, sT2]];
fastwavefunc[matrix_] := Module[{},
  If[Dimensions[matrix][[2]] < 20, Return[{{}, {}}]];
  movamatrix = Table[MovingAverage[matrix[[i]], 3], {i, 1, Length[matrix]}];
  avgmovm = Mean[movamatrix];
  waveshift = Table[Join[aligncorr[movamatrix[[j]], avgmovm, 10, 10, 0.03], {j}], {j, Length[movamatrix]}];
  iptshift = DeleteCases[waveshift, n_ /; n[[1]] < -9 || n[[1]] > 9 || n[[2]] < 0.6];
  waveorder = ReverseSortBy[iptshift, First][[All, -1]]; cutoff = 20;
  wavenum = IntegerPart[0.05*Length[waveorder]];
  If[Length[waveorder] < cutoff || wavenum < cutoff, Return[{{}, {}}]];
  waveoriclusnum = DeleteCases[FindClusters[thredposi[[waveorder[[cutoff ;; wavenum]], 1 ;; 2]] -> Range[cutoff, wavenum]], n_ /; Length[n] < 15];
  savewaveori = (waveorder[[#1]] &) /@ waveoriclusnum;
  groupwavenum = Module[{a}, a = ReverseSortBy[Normal[GroupBy[iptshift, First]], First]; Table[a[[i, 2]][[All, -1]], {i, Length[a]}]];
  meannewposi = (Mean[thredposi[[#1]]] &) /@ groupwavenum;
  proportion = Module[{proportion}, proportion = (Length[#1] &) /@ groupwavenum; N[proportion/Total[proportion]]];
  If[Length[proportion] < 2, Return[{savewaveori, {}}]];
  fir = FirstPosition[proportion, n_ /; n > 0.01][[1]];
  end = Length[proportion] - FirstPosition[Reverse[proportion], n_ /; n > 0.01][[1]] + 1;
  meanpath = meannewposi[[fir ;; end - 1]]; {savewaveori, meanpath}];
slowwavefunc[matrix_] := Module[{},
  If[Dimensions[matrix][[2]] < 20, Return[{{}, {}}]];
  movamatrix = Table[MovingAverage[matrix[[i]], 3], {i, 1, Length[matrix]}];
  slowclustrace = (Mean[movamatrix[[#1]]] &) /@ spaclusnum;
  slowcluswave = Table[wavelettrans[slowclustrace[[i]], 4], {i, Length[slowclustrace]}];
  slowmovamatrix = slowcluswave[[All, 2]][[All, 1 ;; 20]];
  slowavgmovm = Mean[slowmovamatrix];
  slowwaveshift = Table[Join[aligncorr[slowmovamatrix[[j]], slowavgmovm, 5, 5, 0.01], {j}], {j, Length[slowmovamatrix]}];
  slowiptshift = DeleteCases[slowwaveshift, n_ /; n[[1]] < -9 || n[[1]] > 9];
  If[slowiptshift === {}, Return[{{}, {}}]];
  saveslowwaveori = Flatten[spaclusnum[[Reverse[SortBy[Normal[GroupBy[slowiptshift, First]], First]][[1, 2]][[All, -1]]]]];
  groupwavenum = Module[{a}, a = ReverseSortBy[Normal[GroupBy[slowiptshift, First]], First]; Table[a[[i, 2]][[All, -1]], {i, Length[a]}]];
  spameanposi = (Mean[#1] &) /@ spaclus;
  meannewposi = (Mean[spameanposi[[#1]]] &) /@ groupwavenum;
  proportion = Module[{proportion}, proportion = (Length[#1] &) /@ groupwavenum; N[proportion/Total[proportion]]];
  If[Length[proportion] < 2, Return[{{saveslowwaveori}, {}}]];
  {{saveslowwaveori}, {}}];
wavechoice[matrix_, set_, num_] := Module[{len}, len = Dimensions[matrix][[2]]; If[MemberQ[set, num], slowwavefunc[matrix], fastwavefunc[matrix]]];

(* ---------- average_* per GCG 2.2/3.1 (segments: 2 = 10g, last = ablation) ---------- *)
st = First[segtime];
avg = Table[timetraceplus[Mean[imgg]][[st[[i]] ;; st[[i + 1]]]], {i, 1, Length[st] - 1}];
spectrum10g1 = intspecexp2[avg[[2, 600 ;; All, 2]], 4, 1, -1];
spectrumabla = intspecexp2[avg[[-1, 100 ;; All, 2]], 4, 1, -1];
exptspectrum = {spectrum10g1, spectrumabla};

(* ---------- FRC via FRCactive ---------- *)
testorig = (MovingAverage[#1, 10] &) /@ FRdata;
FRCorder = Module[{firend}, firend = (FRCactive[#1, 0.1] &) /@ testorig;
   SortBy[Table[{firend[[i]], i}, {i, Length[firend]}], First][[All, 2]]];
FRCnum = IntegerPart[0.03*Length[FRCorder]];
FRCclusnum = DeleteCases[FindClusters[thredposi[[FRCorder[[1 ;; FRCnum]], 1 ;; 2]] -> Range[FRCnum]], n_ /; Length[n] < 15];
FRCclus = (thredposi[[FRCorder[[#1]]]] &) /@ FRCclusnum;
FRCtime = (actvelocity[MovingAverage[#1, 10]] &) /@ FRdata;
threddist = 30; SeedRandom[12345];
FRCdelRan = Table[Count[(Norm[point - #1] &) /@ thredposi[[deltapsoi]], n_ /; n < threddist], {point, RandomSample[outliercells, FRCnum]}];
FRCdelTest = Table[Count[(Norm[point - #1] &) /@ thredposi[[deltapsoi]], n_ /; n < threddist], {point, Flatten[FRCclus, 1]}];
angPsi = (angleFunction[#1[[1]] - centerposi[[1]], #1[[2]] - centerposi[[2]]] &) /@ thredposi;
angPhi = (angleFunction[Norm[#1[[1 ;; 2]] - centerposi[[1 ;; 2]]], #1[[3]] - centerposi[[3]]] &) /@ thredposi;
FRCdiscenter = (Norm[centerposi - #1] &) /@ thredposi;

(* ---------- batch wave ---------- *)
spaclusnum = FindClusters[thredposi[[All, 1 ;; 2]] -> Range[Length[thredposi]], 100];
spaclus = (thredposi[[#1]] &) /@ spaclusnum;
rlt10G1 = Module[{inputset}, inputset = testmean10G1;
    Table[matrix = imgg[[All, inputset[[oscid, 1]] ;; inputset[[oscid, 2]]]]; waverlt = Quiet@Check[wavechoice[matrix, slowseg10G1, oscid], {{}, {}}]; waverlt, {oscid, 1, Length[inputset]}]];
rlt10Gabla = Module[{inputset}, inputset = testmean10Gabla;
    Table[matrix = imgg[[All, inputset[[oscid, 1]] ;; inputset[[oscid, 2]]]]; waverlt = Quiet@Check[wavechoice[matrix, slowseg10Gabla, oscid], {{}, {}}]; waverlt, {oscid, 1, Length[inputset]}]];
waveoriall10G1 = ReverseSortBy[({Length[#1], #1[[1]]} &) /@ Gather[Flatten[rlt10G1[[All, 1]]]], First];
waveoriall10Gabla = ReverseSortBy[({Length[#1], #1[[1]]} &) /@ Gather[Flatten[rlt10Gabla[[All, 1]]]], First];

outdir = FileNameJoin[{outroot, isl}]; If[! DirectoryQ[outdir], CreateDirectory[outdir]];
exp[name_, expr_] := (Export[FileNameJoin[{outdir, name}], expr]; Print["  wrote ", name]);
exp["average_trace.mat", avg];
exp["average_spectrum.mat", exptspectrum];
exp["FRC_posi.mat", thredposi[[FRCorder[[1 ;; FRCnum]]]]];
exp["FRC_Delta_Stat.mat", {FRCdelRan, FRCdelTest}];
exp["FR_Cell_Parameter.mat", FRCtime];
exp["Polar Coordinates.mat", Join[{{"Radius", "angle psi xy", "angle phi xy z"}}, Transpose[{FRCdiscenter, angPsi, angPhi}]]];
exp["testmean.mat", {testmean10G1, testmean10Gabla}];
exp["10G_1_round_rlt.mat", rlt10G1];
exp["10G_abla_rlt.mat", rlt10Gabla];
exp["10G_1_round_all_ori.mat", waveoriall10G1];
exp["10G_abla_all_ori.mat", waveoriall10Gabla];
Print["  nFRC=", FRCnum, " nOsc10G=", Length[testmean10G1], " nOscabla=", Length[testmean10Gabla],
      " nWaveClus10G=", Length[waveoriall10G1], " nWaveClusabla=", Length[waveoriall10Gabla], "  ALL DONE ", isl];

(* ---------- verify all expected outputs were written ---------- *)
expectedOutputs = {
   "average_trace.mat", "average_spectrum.mat", "FRC_posi.mat",
   "FRC_Delta_Stat.mat", "FR_Cell_Parameter.mat", "Polar Coordinates.mat", "testmean.mat",
   "10G_1_round_rlt.mat", "10G_abla_rlt.mat", "10G_1_round_all_ori.mat", "10G_abla_all_ori.mat"};
missingOutputs = Select[expectedOutputs,
   (! (FileExistsQ[FileNameJoin[{outdir, #}]] && FileByteCount[FileNameJoin[{outdir, #}]] > 0)) &];
If[missingOutputs =!= {},
  Print["ERROR: missing or empty outputs for ", isl, ": ", missingOutputs];
  Exit[1]];
Print["OUTPUT CHECK PASSED ", isl, " files=", Length[expectedOutputs]];
