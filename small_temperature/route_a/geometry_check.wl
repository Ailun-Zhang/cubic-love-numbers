(* Compare the quotient Einstein tensor computed in coordinates with the
   radial ADM equations, away from a solution and with nonzero shear. *)
ClearAll["Global\`*"];
c={t,x,y}; ang={x,y}; d=t^2-1; om=DiagonalMatrix[{1/(1-x^2),1-x^2}]; io=Inverse[om];
pt={t->3,x->1/4,y->0}; val[q_]:=q/.pt;
la=1+(t-3)(1+x)/8+x y/7+y^2/9;
rb=1+(t-3)(1+y)/6+x/5+y/8+x y^2/3;
stream=(t+x)y^2/5+t x^2/11+x y/4;
v={-D[stream,y],D[stream,x]};
ss=Log[(t-1)/(t+1)]/2+(t-3)x y+x^2/8+y/5;
cc=Pi/6+(t-3)(x+1)/7+y^2/4+x y/11;
gam=d rb^2 om;
g=Join[{Join[{la^2+v.gam.v},gam.v]},MapThread[Prepend,{gam,gam.v}]];
metric=val[g]; inv=Inverse[metric];
dg=Table[val[D[g,c[[i]]]],{i,3}];
ddg=Table[val[D[g,c[[i]],c[[j]]]],{i,3},{j,3}];
christ[im_,der_]:=Table[Sum[im[[h,k]](der[[i,k,j]]+der[[j,k,i]]-der[[k,i,j]])/2,{k,3}],
 {h,3},{i,3},{j,3}];
ch=christ[inv,dg];
dch=Table[christ[-inv.dg[[i]].inv,dg]+christ[inv,ddg[[i]]],{i,3}];
ric=Table[Sum[dch[[k,k,i,j]]-dch[[j,k,i,k]]
 +Sum[ch[[k,k,p]]ch[[p,i,j]]-ch[[k,j,p]]ch[[p,k,i]],{p,3}],{k,3}],{i,3},{j,3}];
gr[q_]:=D[q,#]& /@ang;
lap[q_]:=Sum[D[(io.gr[q])[[i]],ang[[i]]],{i,2}];
vel[q_]:=D[q,t]-v.gr[q];
lie=Table[v.gr[om[[i,j]]]+Sum[D[v[[m]],ang[[i]]]om[[m,j]]+D[v[[m]],ang[[j]]]om[[i,m]],{m,2}],
 {i,2},{j,2}]; shear=io.lie/2;
den=d rb^2/la; shape=t/d+vel[Log[rb]]; ct=Cos[cc]^2;
kin=den(shape^2-Tr[shear.shear]/2-ct vel[ss]^2+vel[cc]^2);
ea=la (1-lap[Log[rb]]-ct gr[ss].io.gr[ss]+gr[cc].io.gr[cc])-kin;
eb=-lap[la]+2kin-2vel[den shape];
ch2=Table[Sum[io[[h,k]](D[om[[k,j]],ang[[i]]]+D[om[[k,i]],ang[[j]]]-D[om[[i,j]],ang[[k]]])/2,{k,2}],
 {h,2},{i,2},{j,2}];
vder=Table[Sum[D[den shear[[b,i]],ang[[b]]]-
 Sum[ch2[[m,b,i]]den shear[[b,m]],{m,2}],{b,2}],{i,2}];
ev=vder+gr[den shape]+2den(-shape gr[Log[rb]]+ct vel[ss]gr[ss]-vel[cc]gr[cc]);
source=val[ct Outer[Times,D[ss,#]& /@c,D[ss,#]& /@c]-Outer[Times,D[cc,#]& /@c,D[cc,#]& /@c]];
err=ric-2source; unit=val[Join[{1},-v]/la]; vol=val[la d rb^2];
test=FullSimplify[Join[{val[ea]+vol(unit.err.unit-Tr[inv.err]/2),
 val[eb]-vol unit.err.unit},val[ev]+vol (unit.err)[[2;;3]]/val[la]]];
If[test=!={0,0,0,0},Abort[]];
<|"independent coordinate Ricci vs. lapse, angular trace, two momentum equations"->test,
 "nonzero shear norm at check point"->val[Tr[shear.shear]]|>
