(* Exact spherical integration, independent of the Cartesian projector in Python.
   Reproduce either with Get[".../regularity_check.wl"] or wolframscript -file.
   Domain: mu = cos(theta) in [-1,1], real phi; radial checks at real r>0. *)
Module[{p, mu, radiusReg, basis, mode, h, seed, coeff, values, pole, tests, outcome},
  basis[l_, m_] := (1-mu^2)^(m/2) D[LegendreP[l,mu], {mu,m}];
  mode[l_, m_, f_] := If[m > l, 0,
    With[{q=basis[l,m]},
      Integrate[Expand[q f],{mu,-1,1}]/Integrate[Expand[q^2],{mu,-1,1}]
    ]
  ];
  (* Q^2 = (1-mu^2)^2 [1+cos(4 phi)]/8. *)
  h[l_, m_] := If[m>l, 0, mode[l,m,(1-mu^2)^2/8] basis[l,m]];
  seed[3,m_] := LegendreP[3,mu] (15 h[2,m]/28 - 55 h[4,m]/126);
  seed[5,m_] := LegendreP[3,mu] (-57 h[2,m]/22 + 1235 h[4,m]/396);
  coeff[l_,m_] := mode[l,m,seed[l,m]];
  values = {coeff[3,0],coeff[5,0],coeff[5,4]};
  pole = -20 (values[[1]]+values[[2]]);
  tests = {
    values === {-1/63,95/693,-19/49896},
    Expand[values[[3]] basis[5,4] + 95 mu (1-mu^2)^2/264] === 0,
    pole === -80/33,
    And@@Table[Expand[D[radiusReg^p Log[radiusReg],{radiusReg,p}]
                      -p! (Log[radiusReg]+HarmonicNumber[p])] === 0,
               {p,{2,3,4}}],
    Coefficient[Expand[-D[radiusReg^4 Log[radiusReg],{radiusReg,2}]/2],Log[radiusReg]]
      === -6radiusReg^2
  };
  outcome = <|"lambda3_m0"->values[[1]],"lambda5_m0"->values[[2]],
    "lambda5_cos4_in_basis"->values[[3]],"F_squared_log_north"->pole,
    "test_results"->tests|>;
  If[!And@@tests,Print[outcome];Abort[]];
  Print[outcome];
  outcome
]
