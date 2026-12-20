(* All tests are rational or polynomial identities at nonsingular real
   parameters. The Carleman check verifies the differential commutator only.
   No external data are used. *)
Module[{s,x,p,a,b,z,t,v,g,h,ang,omega,aa,bb,j,e0,q,n0,matrix,
  e,raw,den,cc,tor,k1,lapse,check,reports,tr,hh1,qq1,
  n,bl,al,jj,el,gl,hl,kl,radial,ricci,deltaa,series,
  axx,sy,sk,com,comid,trans,fast0,slow0,
  XU,XV,XDU,XDV,XDDU,XDDV,XGU,XGV,LU,LV,rx1,rx2},
  reports=<||>;
  check[key_,p0_]:=(AssociateTo[reports,key->TrueQ[p0]];If[!TrueQ[p0],Print[{key,p0}]]);
  (* Conjugated north-axis symbol (s h,q/s) with b=s beta, a=s alpha. *)
  omega=x+(1+x)/(2p)-(1-x)p/2;
  j=(1-x)(1+p)/2;
  n0={{0,-2},{0,0}}; e0=IdentityMatrix[2];
  aa=(1-x)p/(1+x-(1-x)p); bb=p/(1+p);
  h=1/omega+b;q=a omega^2;den=1-h q;
  matrix={{1+h q,-2h},{-2q,1+h q}}/den;
  raw=Together[(e0-n0 bb).matrix.(e0-n0 aa)-e0];
  e=2/den {{a omega (b omega-1+2j), -b+a((1-2j)^2+b omega)},
            {-a omega^2,a omega(1+b omega-2j)}};
  check["seed",Together[aa+bb-1/omega]===0&&Together[aa omega-j]===0];
  check["clearedJump",Map[Together,raw-e,{2}]===0e0];
  check["axisData",Map[Together,((e0+n0).(e0+e)-matrix)/.{x->1,p->1/z}/.z->0,{2}]===0e0];
  check["detCoset",Together[Det[matrix]-1]===0&&matrix[[1,1]]===matrix[[2,2]]];
  (* Exact Weyl semilinear system in the common-axis calculation. Variables XGU,XGV
     stand for the squared angular gradients. Laplacians cancel from both rows. *)
  jj=1+XU-XV;
  rx1=2+XDDU+3XDU+2XU-2((1+XU+XDU)^2+XGU)/jj;
  rx2=XDDV+3XDV+2XV+2((XDV+XV)^2+XGV)/jj;
  LU=XDDU-XDU-2XV-2((XDU+XV)^2+XGU)/jj;
  LV=XDDV+3XDV+2XV+2((XDV+XV)^2+XGV)/jj;
  check["semilinearWeyl",Together[rx1-LU]===0&&Together[rx2-LV]===0];
  (* First weight. h=1/s+hh1, w=s^2 qq1. *)
  qq1=a LegendreP[2,x]; hh1=b+a (LegendreP[2,x]-1)/3;
  ang[p0_]:=D[(1-x^2)D[p0,x],x];
  check["axisLegendre",Expand[{ang[qq1]+6qq1,ang[hh1]+2qq1}]==={0,0}];
  k1=4a (1-x^2);lapse=1/2-s(hh1+qq1)/2;
  tor=Together[D[(1+s k1)/lapse^2,s]/.s->0];
  check["tortoise",Expand[tor-8(a+b)]===0];
  (* Linear polar exterior. h0=1+1/s, delta b=bl s^n Y.
     The coefficient equations are divided by their nonzero radial monomials. *)
  hl=al s^n-3bl s^(n-2)/(2n-1);kl=8bl s^(n-1)/(n-1);
  radial[p0_]:=s^2 D[p0,{s,2}]+2s D[p0,s]-n(n+1)p0;
  ricci={s^2 D[kl,{s,2}]+2s D[kl,s]-8n bl s^(n-1),
    (n(n+1)-2)kl-4s D[kl,s]-s^2 D[kl,{s,2}],s D[kl,s]-8bl s^(n-1)};
  check["linearEinstein",FullSimplify[ricci=={0,0,0},Assumptions->s>0&&n>=2]];
  check["linearScalars",FullSimplify[{radial[bl s^n],radial[hl]-6bl s^(n-2)}=={0,0},
      Assumptions->s>0&&n>=2]];
  deltaa=bl (1+3/((2n-1)(1+s)^2))-al s^2/(1+s)^2;
  series=Factor/@Table[SeriesCoefficient[deltaa,{s,0,k}],{k,0,2}];
  trans={series[[1]],series[[3]]}/.{bl->(el-gl)/2,al->-(el+gl)/2};
  check["transfer",Factor[Det[Outer[D,trans,{gl,el}]]+(n+1)/(2n-1)]===0];
  check["rawFast",Together[trans[[2]]-(el+gl)/2-9(el-gl)/(2(2n-1))]===0];
  (* At the first log level n the linear Gaussian-null tensor amplitudes give
     T_{AB} and F_{rA} by one or two elementary radial integrations. *)
  slow0=(n-1)/(n+2); fast0=-1;
  tr[fn_]:={4fn/(n(n-1)),1-2fn/(n-1)};
  (* fn is -delta N after factoring out s^(n+1), so Z'=-tau/R^2. *)
  check["tensorLogs",FullSimplify[Join[tr[fast0],tr[slow0]]==
    {-4/(n(n-1)),(n+1)/(n-1),4/(n(n+2)),n/(n+2)},Assumptions->n>=2]];
  (* Angular A is represented by a time-dependent scalar to check [S,B].
     It commutes with g and d_T A is the only extra angular contribution. *)
  sy[f_]:=D[f,{t,2}]-axx[t] f+(g[t]^2+cc) f;
  sk[f_]:=-2g[t]D[f,t]-g'[t]f;
  com=Expand[sy[sk[v[t]]]-sk[sy[v[t]]]];
  comid=-4D[g'[t]v'[t],t]+(4g[t]^2g'[t]-g'''[t]-2g[t]axx'[t])v[t];
  check["weightedCommutator",Expand[com-comid]===0];
  <|"pass"->And@@Values[reports],"checks"->reports,"tortoiseResidue"->tor,
    "threeElectricCoefficients"->series,"n4MinusPlus"->(Join[tr[fast0],tr[slow0]]/.n->4)|>
]
