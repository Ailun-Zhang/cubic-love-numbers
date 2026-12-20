(* Run Get["verify.wl"] from the repository root in a fresh kernel.
   Individual checks also return their exact coefficients and residuals. *)
Block[{$Context="RNReproductionSuite`",
       $ContextPath={"System`"}},
 Module[{root=DirectoryName[$InputFileName],
   load, items, reports, records, valid},
  load[file_] := Get[FileNameJoin[{root,file}]];
  items={
    {"away_from_extremality/every_charge/angular_response.wl","AllPassed"},
    {"away_from_extremality/route_b/throat_modes.wl","AllPassed"},
    {"away_from_extremality/angular/shape_order.wl","Pass"},
    {"away_from_extremality/angular/oriented_tilt.wl","Pass"},
    {"away_from_extremality/schwarzschild_check/worldline.wl","Verified"},
    {"away_from_extremality/angular/signed_checks.wl","exactChecks"},
    {"non_axisymmetric/harmonic_checks.wl","pass"},
    {"higher_levels/radial_checks.wl","pass"},
    {"exterior_sources/weyl_exterior_checks.wl","pass"},
    {"away_from_extremality/variational/run_all.wl","success"}
  };
  records=Association@Table[file->load[file],{file,items[[All,1]]}];
  AssociateTo[records,"worldline contractions"->records["away_from_extremality/schwarzschild_check/worldline.wl"]["Benchmark"]];
  AppendTo[items,{"worldline contractions","Checks"}];
  valid[rnRecord_,what_]:=AssociationQ[rnRecord]&&Switch[what,
    "Checks",rnRecord[what]==={0,0,0},"exactChecks",rnRecord[what]===17,_,TrueQ[rnRecord[what]]];
  reports=Association@Table[pair[[1]]->valid[records[pair[[1]]],pair[[2]]],{pair,items}];
  <|"AllPassed"->And@@Values[reports],"Status"->reports,
    "Details"->records|>
 ]]
