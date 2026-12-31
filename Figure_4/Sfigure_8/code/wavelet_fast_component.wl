(* S8 / Fig. 4C fast-component extraction from delta_calcium.mat.
   Mathematica 13.2; GaborWavelet[4], 16 octaves x 12 voices.
   Only the 10G and drug windows enter the period analyses; the 3G window is
   not processed.  Endpoint padding is 100 frames per analysis window (the
   first/last frame replicated), as in the original pipeline.

   Inputs:
     data/100nM_GCG/delta_calcium.mat               (all 231 recorded delta cells)
     work/100nM_CYN/delta_calcium_clean.mat         (131 cells after manual QC; kept in ID order)
     work/1uM_GCG/delta_calcium_clean.mat           (all 290 recorded delta cells)
   Outputs:
     work/<condition>/burst_all.csv                 (full-width burst matrix; 10G and drug windows filled)
*)

root = ParentDirectory[DirectoryName[$InputFileName]];

jobs = {
  {"100nM_GCG", "data/100nM_GCG/delta_calcium.mat", "work/100nM_GCG/burst_all.csv"},
  {"100nM_CYN", "work/100nM_CYN/delta_calcium_clean.mat", "work/100nM_CYN/burst_all.csv"},
  {"1uM_GCG", "work/1uM_GCG/delta_calcium_clean.mat", "work/1uM_GCG/burst_all.csv"}
};

(* 1-based inclusive windows: 10 mM glucose and drug, after the 600-s transient. *)
phases = {{"10G", 1201, 2400}, {"drug", 3001, 4200}};
pad = 100;

(* Fast component = inverse CWT after zeroing octaves 9..16. *)
burstFrom[cwt2_] := InverseContinuousWaveletTransform[
  WaveletMapIndexed[Function[c, 0*c], cwt2, {9|10|11|12|13|14|15|16, _}]
];

Do[
  {key, inRel, outRel} = job;
  inFile = FileNameJoin[{root, inRel}];
  outFile = FileNameJoin[{root, outRel}];
  If[!DirectoryQ[DirectoryName[outFile]],
    CreateDirectory[DirectoryName[outFile], CreateIntermediateDirectories -> True]];

  Print["[", key, "] reading ", inRel];
  raw = Import[inFile][[1]];
  {ncell, ntime} = Dimensions[raw];
  Print["[", key, "] ncell=", ncell, " ntime=", ntime, " (10G and drug windows only)"];

  burstAll = ConstantArray[0., {ncell, ntime}];
  Do[
    Do[
      {phname, a, b} = phases[[p]];
      seg = raw[[i, a ;; b]];
      segp = Join[ConstantArray[seg[[1]], pad], seg, ConstantArray[seg[[-1]], pad]];
      cwt2 = ContinuousWaveletTransform[segp, GaborWavelet[4], {16, 12}];
      bc = (burstFrom[cwt2])[[pad + 1 ;; -(pad + 1)]];
      burstAll[[i, a ;; b]] = bc;
      , {p, 1, Length[phases]}];
    If[Mod[i, 25] == 0, Print["[", key, "] cell ", i, " / ", ncell]];
    , {i, 1, ncell}];

  Export[outFile, burstAll, "CSV"];
  Print["[", key, "] wrote ", outRel, " shape=", Dimensions[burstAll]];
  Clear[raw, burstAll];
  , {job, jobs}];

Print["ALL DONE"];
Exit[];
