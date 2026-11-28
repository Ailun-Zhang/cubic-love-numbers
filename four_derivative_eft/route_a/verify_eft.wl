(* Rebuild the symbolic checks in a fresh kernel. Each component uses a
   separate Wolfram context. The numerical and PDF checks are documented
   in eft_detuning.md. No public source retrieval is needed for a rebuild. *)
Begin["EFTVerification`"];
ClearAll["EFTVerification`*"];
root=DirectoryName[$InputFileName];
run[name_]:=Module[{value=Get[FileNameJoin[{root,name<>".wl"}]]},
  If[value===$Aborted || value===$Failed,Print["Failure in ",name];Abort[]];
  value];
assert[name_,test_]:=If[TrueQ[test],AppendTo[passed,name],Print["Failed: ",name];Abort[]];
passed={};
run["bg_verify"];
run["polar_indicial"];
run["polar_frobenius"];
pair=run["resonance_pairing"];
quad=run["diag_f4_linear"];
inv=run["diag_invariant"];
run["bg_level3"];
run["rg_and_basis"];
assert["exterior, flux and independent product geometry",Last[RNBackgroundCheck`logLines]==="PASS: all listed residuals vanish through first order."];
assert["both polar towers and separate physical dipole",
  Cases[PolarIndicial`computed,Rule["five shifts (Q,D,O,3+,5-)",w_]:>w]==={{0,0,0,0,0}}];
frob=Cases[PolarFrobenius`output,Rule["coefficient fast z^(ell+1) log z (p_slow=1)",w_]:>w];
zeroes=Cases[PolarFrobenius`output,Rule["four EL residuals for each Frobenius equation",w_]:>w];
assert["all four exterior Euler equations at both multipoles",Dimensions[zeroes]==={2,7,4} && Union[Flatten[zeroes]]==={0}];
converted=(pair[[All,5]]/.{PairingRN`aa->aa,PairingRN`dd->dd})-
          (frob/.{PolarFrobenius`a->aa,PolarFrobenius`d->dd});
assert["two independent conversions including both Wilson coefficients",Factor /@ converted === {0,0}];
assert["independent four-dimensional Euler-Heisenberg quadrupole",quad["max absolute retained equation residual"]===0 &&
       quad["solutions with all logs forbidden"]===0 && quad["x^3 Log[x] F^2 coefficient per a Q"]===768/7];
assert["affine scalar, classical and linear derivatives, hypothetical detuning",inv["all identities"]];
assert["level-three pure-a cubics and full field-equation residuals",RNLevelThreeEH`lifted==={-96/7,12/5,-3/10,-5/54} && Union[Flatten[RNLevelThreeEH`full]]==={0}];
assert["flow solution, coincident powers, finite changes of source and invariant basis",RNRGCheck`checks===ConstantArray[0,7]];
summary=StringRiffle[("PASS  "<>#)& /@ passed,"\n"]<>"\n";
Export[FileNameJoin[{root,"verification_summary.txt"}],summary,"Text"];
Print[summary];
End[];
