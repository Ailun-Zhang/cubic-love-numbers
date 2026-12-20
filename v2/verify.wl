(* Run Get["v2/verify.wl"] from the repository root in a fresh kernel.
   Individual checks also return their exact coefficients and residuals. *)
Block[{$Context="RNReproductionSuite`",
       $ContextPath={"System`"}},
 Module[{root=FileNameJoin[{DirectoryName[$InputFileName],"checks"}],
   load, items, reports, records, valid},
  load[file_] := Get[FileNameJoin[{root,file}]];
  items={
    {"AngularResponse.wl","AllPassed"},
    {"ThroatModes.wl","AllPassed"},
    {"ShapeOrder.wl","Pass"},
    {"OrientedTilt.wl","Pass"},
    {"ExternalBenchmark.wl","Checks"},
    {"EndMatter.wl","Verified"},
    {"signed_checks.wl","exactChecks"},
    {"horizon/harmonic_checks.wl","pass"},
    {"horizon/radial_checks.wl","pass"},
    {"horizon/weyl_exterior_checks.wl","pass"},
    {"response/run_all.wl","success"}
  };
  records=Association@Table[file->load[file],{file,items[[All,1]]}];
  valid[rnRecord_,what_]:=AssociationQ[rnRecord]&&Switch[what,
    "Checks",rnRecord[what]==={0,0,0},"exactChecks",rnRecord[what]===17,_,TrueQ[rnRecord[what]]];
  reports=Association@Table[pair[[1]]->valid[records[pair[[1]]],pair[[2]]],{pair,items}];
  <|"AllPassed"->And@@Values[reports],"Status"->reports,
    "Details"->records|>
 ]]
