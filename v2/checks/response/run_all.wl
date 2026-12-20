(* Run Get["full/path/to/run_all.wl"]. Results returned as an Association.
   All calculations are local and use the standard Wolfram Language. *)
Module[{root=DirectoryName[$InputFileName],run,angles,radial,charges,
  primary,degree5,quadrupoles,items,success},
  run[f_] := Check[Get[FileNameJoin[{root,f}]],$Failed];
  radial=run["radial_checks.wl"];
  angles=run["angular_stf.wl"];
  charges=run["charge_checks.wl"];
  primary=RNActionAudit`catchResult;
  degree5=RNActionAudit`catchFive;
  quadrupoles=run["quartic_quadrupoles.wl"];
  items=<|"radial"->radial,"angles"->angles,"charges"->charges,
    "degree3"->primary,"degree5"->degree5,"independentQuadrupoles"->quadrupoles|>;
  success=AllTrue[Values[items],AssociationQ]&&TrueQ[
    radial["passed"]==46&&angles["passed"]==16&&charges["passed"]==15&&
    quadrupoles["coefficients"]=={-64/2835,136/2835}&&
    quadrupoles["actionExamples"]=={68/735,-256/59535}];
  <|"success"->success,"results"->items|>
]
