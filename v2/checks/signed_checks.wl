(* Revised RN Letter, targeted formula QA. Static real shapes. Sphere
   averages are dOmega/(4 Pi). x,y,u represent n1,n2,n3, z=Q/M.
   ca=Cos[alpha], sa=Sin[alpha]. No input data or scripts are loaded. *)
Begin["RNSignedQA`"];
RNSignedQAStore`old=$ContextPath;
$ContextPath={"System`"};
ClearAll["RNSignedQA`*"];
result=Catch[
tests={};
test[tag_,v_]:=If[AllTrue[Flatten[{v}],TrueQ[Together[Expand[#]]===0]&],AppendTo[tests,tag],Throw[{"FAILED",tag,v}]];
vars={x,y,u};rr=vars.vars;
av[p_]:=Total[Map[Function[r,If[AllTrue[First[r],EvenQ],
 Last[r] Times@@Factorial2[First[r]-1]/Factorial2[Total[First[r]]+1],0]],CoefficientRules[Expand[p],vars]]];
red[p_]:=PolynomialRemainder[Expand[p],sa^2+ca^2-1,sa];
br[p_,q_]:=Expand[vars.Cross[D[p,{vars}],D[q,{vars}]]];
lap[p_]:=Sum[D[p,{v,2}],{v,vars}];
(* Cartesian harmonic decomposition of a homogeneous polynomial of degree n. *)
top[p_,n_]:=Expand[Sum[(-1)^j rr^j Nest[lap,p,j]/(2^j j! Product[2n-2a+1,{a,1,j}]),{j,0,Floor[n/2]}]];
f3[p_]:=top[lap[p]/18,3]; (* degree-three trace of degree five *)
ip[p_,f_]:=av[p f]/av[p^2];
q=(3u^2-rr)/2;
o=(5(ca u+sa x)^3-3(ca u+sa x)rr)/2;
x3=3x(5u^2-rr)/2;
x5=15x(21u^4-14u^2 rr+rr^2)/8;
ot=x(x^2-3y^2);yt=(rr-9u^2)ot;
test["harmonic lifts",Join[lap/@{q,x3,x5,ot,yt},{red[lap[o]]}]];
test["S13 real means and coefficient",{av[x3^2]-6/7,av[x5^2]-15/11,
 red[av[o^2]-1/7],red[ip[x3,o]-sa(5ca^2-1)/4]}];
test["leading real projection",top[u^2 x3,5]-4x5/21];
test["oriented bracket sign",br[q,o]+3u(x D[o,y]-y D[o,x])];
b4=top[br[q,o],4];b2=lap[br[q,o]]/14;
test["S10 orientation norms",{red[av[b2^2]-27(1-ca^2)(1+15ca^2)/245],
 red[av[b4^2]-45(1-ca^2)(1+ca^2)/49]}];
h5=76top[br[q,b4],5]/99;
bridge=4k^9(1-(2119k^2+544k^4)/8151)/11025;
d5=Expand[h5 (bridge/.k->1)];
test["S14 and Fig. 5",{
 (bridge/.k->1)-448/1833975,red[ip[x5,h5]+304ip[x3,o]/231],
 red[ip[x5,d5]/(ip[x5,d5]/.{sa->1,ca->0})-sa(1-5ca^2)],
 red[ip[yt,h5]-95sa^3/22]}];
test["Eq. 15 full shape derivative",{
 (D[d5,sa]/.{sa->0,ca->1})+1024 x5/3185325,
 (D[h5,sa]/.{sa->0,ca->1})+304 x5/231}];
fsa=ip[x5,d5]/.{sa->Sin[aa],ca->Cos[aa]};
test["symmetric tilt bias",Normal[Series[(fsa-(fsa/.aa->-aa))/(2aa),{aa,0,2}]]+
    1024/3185325(1-17aa^2/12)];
test["extra zero retains azimuth 3",{
 ip[x5,h5]/.{sa->2/Sqrt[5],ca->1/Sqrt[5]},
 (ip[yt,h5]/.{sa->2/Sqrt[5],ca->1/Sqrt[5]})-76/(11Sqrt[5])}];
c2=16z^2(4+z^2)/11025;c4=8(2744+1541z^2+170z^4)/1091475;
pol=red[c2 av[b2^2]+c4 av[b4^2]];
test["Eq.14 dashed curve",(pol/.z->0)-64(1-ca^4)/3465];
p=q+ep(x^2-y^2)/2;
h=(5u^3-3u rr)/2+b ep u(x^2-y^2);
w=br[p,h];
test["S15 and S16 homogeneous lifts",{lap[p],lap[h],w-(3ep x y rr+(12b-15)ep x y u^2-2 b ep^2 x y(x^2-y^2))}];
w2=lap[w/.b->5/4]/14;w4=top[w/.b->5/4,4];
test["S17 entire shapes",{w2-3ep x y,w4+5ep^2 x y(x^2-y^2)/2,
 av[w2^2]-3ep^2/5,av[w4^2]-5ep^4/63,av[w2 w4]}];
d3=-top[br[p,w2],3] a2-f3[br[p,w4]]a4;
pr=3 a2 ep^2/5+5 a4 ep^4/63;
test["S18 entire D3",d3-6a2 ep^2(5u^3-3u rr)/10-(9a2 ep+5a4 ep^3/3)u(x^2-y^2)];
test["S18 projection and crossover",{av[d3 (h/.b->5/4)]-pr,
 (pr/.{a2->0,a4->(c4/.z->0)})-64ep^4/40095,
 (3 a2 eu/5-5a4 eu^2/63)/.eu->189a2/(25a4),
 av[p^2]-1/5-ep^2/15,av[(h/.b->5/4)^2]-1/7-5ep^2/84}];
(* PMP Table I and App D. Evaluate both fully summed STF contractions
   directly from solid harmonics. Use minus signs on the incident fields,
   the positive rank-5 test, and the compensating minus sign in the match. *)
tensor[f_,n_]:=Nest[D[#,{vars}]&,f,n];
ee=-tensor[q,2];
contract[f_,g_]:=Module[{oo=-tensor[f,3],tt=tensor[g,5],j1,j2},
 j1=Sum[(ee.ee)[[a,b]]tt[[a,b,i,j,l]]oo[[i,j,l]],{a,3},{b,3},{i,3},{j,3},{l,3}];
 j2=Sum[ee[[a,b]]ee[[c,d]]tt[[a,b,c,i,j]]oo[[d,i,j]],{a,3},{b,3},{c,3},{d,3},{i,3},{j,3}];
 {j1,j2,av[g^2],-128(-4j1+5j2)/(1290056625*11 av[g^2])}];
tri=contract[ot,yt];signed=contract[x3,x5];
test["Eqs. (20)-(21) triangle and oriented mode",{tri-{6912,-6912,128/385,1792/1061775},
 signed-{-48600,-29160,15/11,-1024/3185325}}];
test["Eq. (22) and slope inverse", {tri[[4]],signed[[4]]} 1833975/448-{76/11,-304/231}];
(* S149 uses Q=1, M->1. Keep the finite and limiting ratios apart. *)
sel=-2(m+1)^3(7m+4)(19/44)/24255;
grav=16(5488m^4+3207m^2-544)/52026975;
test["S149 signs and limits",{(sel/.m->1)+76/24255,
 (grav/.m->1)-4(76/11)/11025,(sel/grav/.m->1)+5/4,
 ((1/2-(-1/2))^2*4/5*(5/8-(-5/8)))/((-1)^2(-4/5))+5/4}];
<|"exactChecks"->Length[tests],"passes"->tests,"triangleJ1J2NormD"->tri,
  "tiltJ1J2NormD"->signed,"ratioAtM1"->(sel/grav/.m->1),"exampleRatioM5over4"->(sel/grav/.m->5/4)|>
];
$ContextPath=RNSignedQAStore`old;
End[];
RNSignedQA`result
