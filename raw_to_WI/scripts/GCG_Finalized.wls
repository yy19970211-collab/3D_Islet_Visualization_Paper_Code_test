(* ============================================================================
   GCG Finalized cohort (12 islets): automatic WI extraction from raw_data.
   Executes each islet's own 3D analysis notebook (manual delta annotation; export
   cells skipped), then exports the 16 standard .mat outputs, including the two main
   wave-origin (WI) files: 10G_1_round_rlt.mat (10G) and 10G_glucagon_rlt.mat (GCG drug).
   Usage:
     wolframscript -file GCG_Finalized.wls <Islet> [rawCohortRoot] [outCohortRoot]
   Paths (no absolute paths are embedded):
     rawCohortRoot = <package>/raw_data/GCG/Finalized_data
     outCohortRoot = <package>/rerun_WIs/GCG
   The package root comes from WI_PACKAGE_ROOT, else from this script's
   location, else the current directory. WI_RAW_ROOT and WI_OUT_ROOT override
   the raw_data and rerun_WIs roots.
   ============================================================================ *)
$IterationLimit = Infinity;
SeedRandom[12345];  (* deterministic secondary exports; main WI unaffected *)
args = Rest[$ScriptCommandLine];
If[Length[args] < 1,
  Print["usage: wolframscript -file GCG_Finalized.wls <Islet> [rawCohortRoot] [outCohortRoot]"];
  Exit[2]];
islet = args[[1]];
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
rawGroupRoot = If[Length[args] >= 2, args[[2]], FileNameJoin[{rawBase, "GCG", "Finalized_data"}]];
outCohortRoot = If[Length[args] >= 3, args[[3]], FileNameJoin[{outBase, "GCG"}]];
root = rawGroupRoot;
rerunroot = outCohortRoot;
dir = FileNameJoin[{root, islet}];

requiredInputs = {"normdata.mat", "posi.mat", "segtime.mat", islet <> ".mat"};
missingInputs = Select[requiredInputs, (! FileExistsQ[FileNameJoin[{dir, #}]]) &];
If[missingInputs =!= {},
  Print["ERROR: missing raw inputs in ", dir, ": ", missingInputs];
  Exit[2]];

If[! FileExistsQ[FileNameJoin[{dir, "3D all labeled analysis v4_0.nb"}]],
  Print["ERROR: analysis notebook not found in ", dir];
  Exit[2]];
If[! DirectoryQ[outCohortRoot], CreateDirectory[outCohortRoot]];
If[! DirectoryQ[FileNameJoin[{outCohortRoot, islet}]],
  CreateDirectory[FileNameJoin[{outCohortRoot, islet}]]];
Print["==== ", islet, " ===="];
Print["raw dir: ", dir];
Print["out dir: ", FileNameJoin[{outCohortRoot, islet}]];
$HistoryLength = 0;

nb = Quiet@Get[FileNameJoin[{dir, "3D all labeled analysis v4_0.nb"}]];
cells = Cases[nb, Cell[c_BoxData, "Input", ___] :> c[[1]], Infinity];
Print["input cells: ", Length[cells]];

Do[
  box = cells[[i]];
  helds = If[Head[box] === List,
     ToExpression[#, StandardForm, HoldComplete] & /@ box,
     {ToExpression[box, StandardForm, HoldComplete]}];
  Do[
    If[Head[h] === HoldComplete,
      e = h /. HoldPattern[NotebookDirectory[]] :> (dir <> "\\");
      If[! FreeQ[e, Export],
        Print["  [cell ", i, "] skip export"],
        Quiet@ReleaseHold[e]];
    ],
    {h, helds}];
  , {i, Length[cells]}];

outdir = FileNameJoin[{rerunroot, islet}];
If[! DirectoryQ[outdir], CreateDirectory[outdir]];
guard[cond_, name_, expr_] := If[cond,
   (r = Quiet@Check[Export[FileNameJoin[{outdir, name}], expr], $Failed];
    Print[If[r === $Failed, "  FAIL ", "  wrote "], name]),
   Print["  skip ", name]];

Print["exporting to ", outdir];
guard[ValueQ[avg], "average_trace.mat", avg];
guard[ValueQ[exptspectrum], "average_spectrum.mat", exptspectrum];
guard[ValueQ[thredposi] && ValueQ[FRCorder] && ValueQ[FRCnum], "FRC_posi.mat", thredposi[[FRCorder[[1 ;; FRCnum]]]]];
guard[ValueQ[LGAposi], "LGA_posi.mat", LGAposi];
guard[ValueQ[FRCLGAran] && ValueQ[FRCLGAtest], "FRC_LGA_Stat.mat", {FRCLGAran, FRCLGAtest}];
guard[ValueQ[FRC\[Alpha]ran] && ValueQ[FRC\[Alpha]test], "FRC_Alpha_Stat.mat", {FRC\[Alpha]ran, FRC\[Alpha]test}];
guard[ValueQ[FRC\[Delta]ran] && ValueQ[FRC\[Delta]test], "FRC_Delta_Stat.mat", {FRC\[Delta]ran, FRC\[Delta]test}];
guard[ValueQ[FRCtime], "FR_Cell_Parameter.mat", FRCtime];
guard[ValueQ[FRCdiscenter] && ValueQ[ang\[Psi]] && ValueQ[ang\[Phi]], "Polar Coordinates.mat",
  Join[{{"Radius", "angle psi xy", "angle phi xy z"}}, Transpose[{FRCdiscenter, ang\[Psi], ang\[Phi]}]]];
guard[ValueQ[slowseg10G1] && ValueQ[slowseg10Ggcg], "slow_seg.mat", {slowseg10G1, slowseg10Ggcg}];
guard[ValueQ[testmean10G1] && ValueQ[testmean10Ggcg], "testmean.mat", {testmean10G1, testmean10Ggcg}];
guard[ValueQ[rlt10G1], "10G_1_round_rlt.mat", rlt10G1];
guard[ValueQ[rlt10Ggcg], "10G_glucagon_rlt.mat", rlt10Ggcg];
guard[ValueQ[waveoriall10G1], "10G_1_round_all_ori.mat", waveoriall10G1];
guard[ValueQ[waveoriall10Ggcg], "10G_glucagon_all_ori.mat", waveoriall10Ggcg];
Print["DONE ", islet];

(* ---------- verify all expected outputs were written ---------- *)
expectedOutputs = {
   "average_trace.mat", "average_spectrum.mat", "FRC_posi.mat",
   "LGA_posi.mat", "FRC_LGA_Stat.mat", "FRC_Alpha_Stat.mat", "FRC_Delta_Stat.mat",
   "FR_Cell_Parameter.mat", "Polar Coordinates.mat", "slow_seg.mat", "testmean.mat",
   "10G_1_round_rlt.mat", "10G_glucagon_rlt.mat", "10G_1_round_all_ori.mat", "10G_glucagon_all_ori.mat"};
missingOutputs = Select[expectedOutputs,
   (! (FileExistsQ[FileNameJoin[{outdir, #}]] && FileByteCount[FileNameJoin[{outdir, #}]] > 0)) &];
If[missingOutputs =!= {},
  Print["ERROR: missing or empty outputs for ", islet, ": ", missingOutputs];
  Exit[1]];
Print["OUTPUT CHECK PASSED ", islet, " files=", Length[expectedOutputs]];
