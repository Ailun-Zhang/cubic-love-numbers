(* First-order exterior mode conversion from the quadratic static action.
   R_h=1, x=R-1, K=ell(ell+1).  The variables are log lapse U, log radial
   spatial metric factor V, log angular radius W, and electric potential P.
   An angular average is divided by the norm of the real harmonic. *)
ClearAll["PairingRN`*"];
Begin["PairingRN`"];
rr=1+x; nn=x/rr;
f1=-(8 aa-dd)/(5 rr)+2 aa/rr^2-4 dd/rr^4+7 dd/rr^5-(16 dd+2 aa)/(5 rr^6);
v1=Cancel[-f1/(2 nn^2)]; u1=Cancel[-v1+3 dd/(2 rr^4)];
(* Entries {U,V,W,P,U',V',W',U'',P'}.  Only P' of the background
   variation enters.  Formal mode with p=-ell-1 is a singular test field. *)
profile[{u_,v_,w_,p_}]:={u,v,w,p,D[u,x],D[v,x],D[w,x],D[u,{x,2}],D[p,x]};
slow[p_]:=Module[{f,j,k},
  f=3 nn^2 x^(p-2)/(2p-1)-x^p; j=f+2 x^p; k=8 x^(p-1)/(p-1);
  profile[{f/nn,-f/nn,k/2-f/nn,j}]//Cancel
];
fast[p_]:=profile[{nn x^p,-nn x^p,-nn x^p,nn^2 x^p}]//Cancel;
back=ReplacePart[profile[{u1,v1,0,0}],9->(aa/rr^2+4 dd/rr^5-(4 aa+9 dd/2)/rr^6)]//Cancel;
variables={ur,vr,wr,urr,pr};
brules=Thread[variables->{D[Log[nn],x],-D[Log[nn],x],1/rr,D[Log[nn],{x,2}],1/rr^2}];
(* Apply a directional variation to exp(iU+jV+kW) f(U',V',W',U'',P'). *)
var[f_,e_,h_]:=(e . h[[1;;3]]) f+Sum[h[[i+4]] D[f,variables[[i]]],{i,5}];
baseExp[e_]:=nn^(e[[1]]-e[[2]]) rr^e[[3]];
radTerm[{factor_,e_,f_},directions_]:=
  factor baseExp[e] (Fold[var[#1,e,#2]&,f,directions]/.brules);
rad0={{2,{1,1,0},1},{2,{1,-1,2},wr^2+2 ur wr},{2,{-1,-1,2},pr^2}};
radA={{4 aa,{-3,-3,2},pr^4}};
radD={{4 dd,{-1,-3,2},pr^2 (urr+ur^2-vr ur)}};
(* Angular gradient pair (i,j): candidates are U,V,W,P,U'. *)
ang0={{2,{1,1,0},1,1,3},{2,{1,1,0},1,2,3},{2,{1,1,0},1,1,2},
      {2,{-1,1,0},1,4,4}};
angA={{8 aa,{-3,-1,0},pr^2,4,4}};
angD={{4 dd,{-1,-1,0},pr^2,2,1},{8 dd,{-1,-1,0},pr,4,5},
      {8 dd,{-1,-1,0},pr (ur-wr),4,1},{-8 dd,{-1,-1,0},pr ur,4,2},
      {4 dd,{-1,-1,0},wr ur,4,4}};
angTerm[{b_,e_,f_,i_,j_},directions_,l_,h_,g_]:=
  b l(l+1) baseExp[e] (Fold[var[#1,e,#2]&,f,directions]/.brules) *
     (h[[i]]g[[j]]+h[[j]]g[[i]]);
pi1[h_]:=With[{er=nn^2 rr^2,ep=rr^2,ur0=D[Log[nn],x],wr0=1/rr,p0=1/rr^2,
       tr=h[[1]]-h[[2]]+2h[[3]],te=-h[[1]]-h[[2]]+2h[[3]]},
  {4 er (tr wr0+h[[7]]),0,4 er (tr (wr0+ur0)+h[[7]]+h[[5]]),
    4 ep (te p0+h[[9]])}];
mix[l_]:=Module[{h=slow[l],g=slow[-l-1],u=fast[l],pieces,wronskian,residues},
  pieces={radTerm[#,{h,g,back}]&/@rad0,radTerm[#,{h,g}]&/@Join[radA,radD],
    angTerm[#,{back},l,h,g]&/@ang0,angTerm[#,{},l,h,g]&/@Join[angA,angD]};
  residues=Total[Residue[Cancel[#],{x,0}]&/@#]&/@pieces;
  wronskian=Factor[u[[1;;4]].pi1[g]-g[[1;;4]].pi1[u]];
  (* Slow solution has unit b amplitude.  Divide by Q_l=2(l+1)/(2l-1).
     Fast solution is normalized to unit coefficient in P/x. *)
  {l,residues//Factor,wronskian,Factor[-Total[residues]/wronskian],
   Factor[-Total[residues]/wronskian (2l-1)/(2(l+1))]}
];
result=Table[mix[l],{l,2,3}];
If[StringQ[$InputFileName] && $InputFileName!="",
  Export[FileNameJoin[{DirectoryName[$InputFileName],"resonance_pairing_output.txt"}],
    StringRiffle[Join[{"ell, residue pieces (radial GR background, radial explicit, angular GR background, angular explicit), Wronskian, log/B, log/slow potential"},
      (ToString[#,InputForm]& /@ result)],"\n"],"Text"]];
End[];
PairingRN`result
