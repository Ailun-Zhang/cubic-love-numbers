(* Independent sectoral calculation of the cubic source. No archived maps or
   recurrence code are loaded. q counts the unit quadrupole, t the test tide,
   and t includes (n1+i n2)^m. Field equations are those of the static quotient. *)
Module[{run,c,results,z,q,t,ca,cb,cd,hj,mat},
 run[tower_,offset_] := Module[{j,m,tr,cc,ang,dg,rad,div,ssb,ssh,ssk,qq,
       bb,hh,kk,psi,vv,ww,expo,zz,b1,h1,b2,h2,k2,part,inv,project,mode,low,
       mp,slow,bs,hs,kts,oh,ob,lowerB,got,n,sh,expected},
   j = If[tower==="MP", c-1,c+1]; m = j-offset;
   tr[p_] := Module[{u=Expand[p]},Sum[Coefficient[Coefficient[u,q,i],t,k] q^i t^k,{i,0,2},{k,0,1}]];
   cc[p_,i_,k_] := Collect[Coefficient[Coefficient[Expand[p],q,i],t,k],z,Factor];
   part[p_,i_,k_] := q^i t^k cc[p,i,k];
   (* Angular scalar Laplacian on Y=(n1+i n2)^m times any polynomial of z. *)
   ang[p_] := (1-z^2)D[p,{z,2}]-2z D[p,z]-2m z t D[p,z,t]-m(m+1)t D[p,t];
   dg[p_,other_] := tr[(ang[tr[p other]]-p ang[other]-other ang[p])/2];
   rad[p_] := q D[p,q]+c t D[p,t];
   div[f_,g_,h_] := tr[ang[f]dg[g,h]+ang[g]dg[f,h]-ang[h]dg[f,g]+
                      dg[f,dg[g,h]]+dg[g,dg[f,h]]-dg[h,dg[f,g]]];
   (* Algebraic inversion by degree, since Delta(z^d Y) is triangular. *)
   inv[p_,l_,k_] := Module[{u=Expand[p],result=0,v,mm=k m},
     If[TrueQ[u===0],Return[0]];
     Do[v=Factor[Coefficient[u,z,d]/((l-mm-d)(l+mm+d+1))];
        result+=v z^d;
        If[d>=2,u-=d(d-1)v z^(d-2)],{d,Exponent[u,z],0,-2}];Expand[result]];
   (* orthogonal projection coefficients for L=m+offset and m+offset+2,
      relative to the leading input Y z^offset. Lower projected coefficient
      uses the beta integral with weight z^(2 offset) (1-z^2)^m. *)
   project[p_,step_] := Module[{mom,aver,co0,co2,ratio2,dmax,po},
     mom[k_] := Product[(2i+2offset+1)/(2i+2offset+2m+3),{i,0,k-1}];
     po=Expand[p];dmax=If[po===0,0,Floor[(Exponent[po,z]-offset)/2]];
     aver[delta_] := Sum[Coefficient[po,z,2k+offset]mom[k+delta],{k,0,dmax}];
     co0=Factor[aver[0]];
     co2=Factor[(aver[1]-mom[1]co0)/(mom[2]-mom[1]^2)];
     (* z^2 phi_{j,m} has exactly the following coefficient of phi_{j+2,m}. *)
     ratio2=Product[((j+i+1)^2-m^2)/((j+i+1)(2(j+i)+1)),{i,0,1}];
     If[step==0,co0,Factor[co2 ratio2]]];
   qq=q(3z^2-1)/2; mode=t z^offset;
   b1=qq/2+If[tower==="MP",0,(2j-1)mode/(2(j+1))];
   h1=-qq/2+If[tower==="MP",-mode,-3mode/(2(j+1))];
   bb=b1;hh=1+h1;kk=8b1;
   psi=2qq+4 (b1-qq/2)/c;
   (* keeping e^-2psi and (1-HB)^-1 to sufficient order *)
   vv:=rad[hh]-hh;ww:=rad[bb]+bb;
   expo:=tr[1-2psi+2psi^2];zz:=With[{a=tr[hh bb]},tr[1+a+a^2]];
   ssb[]:=tr[-kk ww-(expo-1)ang[bb]-2 tr[hh zz] tr[ww^2+expo dg[bb,bb]]];
   ssh[]:=tr[-kk vv-(expo-1)ang[hh]-2 tr[bb zz] tr[vv^2+expo dg[hh,hh]]];
   ssk[]:=tr[-kk^2/2-8 tr[zz^2]tr[vv ww]];
   bs=ssb[];
   b2=Sum[q^(2-k) t^k inv[cc[bs,2-k,k],3-k+k c,k],{k,0,1}];
   bb+=b2;
   kts=ssk[];
   k2=Sum[part[kts,2-k,k]/(3-k+k c),{k,0,1}];
   kk+=k2;
   psi+=Sum[part[k2,2-k,k]/(2(2-k+k c)),{k,0,1}];
   hs=ssh[];
   h2=Sum[q^(2-k) t^k inv[cc[hs,2-k,k],1-k+k c,k],{k,0,1}];
   hh+=h2;
   (* A quadratic tracefree shear p contributes +div(p grad f) to each source. *)
   sh[f_] := -8 (div[part[h1,1,0],part[b1,1,0],part[f,0,1]]/6+
    (div[part[h1,1,0],part[b1,0,1],part[f,1,0]]+
     div[part[h1,0,1],part[b1,1,0],part[f,1,0]])/((c+1)(c+2)));
   ob=cc[ssb[]+sh[b1],2,1];n=c+2;
   low=If[tower==="MP",2,0];
   lowerB=Factor[project[ob,low]/((n+1)(n+2)-(n-1)n)];
   (* At cubic order the trace equation adds 8B_n in k_n and the H equation
      adds k_n-2B_n. The rest of the cubic source is computed with H_n=B_n=0. *)
   oh=cc[ssh[]+sh[h1],2,1]+cc[ssk[],2,1]/(n+1);
   mp=Factor[-(project[oh,low]+6lowerB)/(2n-1)];
   slow=If[tower==="MP",0,Factor[(2(n+2)/(2n+1)) project[ob,2]/(2n+3)]];
   got={mp,slow};
   expected=mat[c,m][[All,If[tower==="MP",1,2]]];
   <|"tower"->tower,"j_minus_m"->offset, "secondOrderB"->Factor[cc[b2,2,0]],
     "residual"->(Factor/@(got-expected)), "direct"->got|>];
 ca[n_] := 6(n+4)(2n^2+7)/(n(n+1)^2(n+2)(2n-1)(2n+1)(2n+3)(2n+5));
 cb[n_] := 18(n-1)(n+4)/((n+1)(n+2)^2(2n+1)(2n+3)(2n+5)^2);
 cd[n_] := 6(n-1)(n+4)(2n^2+12n+25)/((n+1)(n+2)^3(n+3)(2n+3)(2n+5)^2(2n+7));
 hj[j_,m_] := ((j+1)^2-m^2)((j+2)^2-m^2);
 mat[n_,m_]:=m^2{{-ca[n]hj[n-1,m],cb[n](3n^2+9n+5-5m^2)},{0,-cd[n]hj[n+1,m]}};
 results={run["MP",0],run["second",0],run["second",1]};
 <|"pass"->And@@((#["residual"]==={0,0})&/@results),"checks"->results|>
]
