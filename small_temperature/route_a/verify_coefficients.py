"""Independent exact strong-field refit of every recoupling entry, including
zeros. Three distinct amplitude labels retain the full polarized tensor."""
from pathlib import Path
from itertools import combinations
from math import factorial,prod
import json
import sympy as sp
import coefficients as c
import direct_fields as f
import response as a
import radial_kernel as r

weights={'Q':(-1,1),'O':(-sp.Rational(5,4),sp.Rational(5,4)),
         'A':(sp.Rational(1,2),sp.Rational(1,2)),
         'B':(sp.Rational(1,2),sp.Rational(1,2)),'D':(0,1)}


def full_sources(group,harm,custom=None,with_fields=False):
    f.set_polarized(True)
    fields=[f.jet() for _ in range(5)]
    modes=[]
    for i,(typ,h) in enumerate(zip(group,harm)):
        l=c.degrees[typ]
        modes.append([])
        for kind,v in zip(('G','E'),weights[typ] if custom is None else custom[i]):
            if not v:
                continue
            modes[-1].append(((l,kind),v))
            for slot,p in zip((0,1,3),r.mode((l,kind))):
                fields[slot][1<<i]+=f.lift(p,True)*f.lift(h)*v
    for i,j in combinations(range(3),2):
        mask=(1<<i)+(1<<j)
        h,g=harm[i],harm[j]
        for lab,v in modes[i]:
            for lab2,w in modes[j]:
                tot=lab[0]+lab2[0]
                for L in range(abs(lab[0]-lab2[0]),tot+1):
                    if (tot-L)%2==0:
                        H=a.project(h*g,tot,L)
                        if H:
                            for slot,val in enumerate(r.second(lab,lab2,L)):
                                fields[slot][mask]+=f.lift(val,True)*f.lift(H)*v*w
                    elif L>=2:
                        H=a.project(a.bracket(h,g),tot-1,L)
                        if H:
                            fields[4][mask]-=f.lift(r.axial(lab,lab2,L),True)*f.lift(H)*v*w/r.J(L)
    eq=f.field_equations(fields)
    sphere=f.x*f.x+f.y*f.y+f.z*f.z-1
    for row in eq:
        for part in row[:7]:
            assert not part.rem([sphere]), 'pointwise lower-order residual'
    return (eq,fields) if with_fields else eq


def strong_row(l,group,sample):
    eq=full_sources(group,sample[1:])
    ls=f.solve_strong(eq,l,sample[0])
    den=prod(factorial(group.count(g)) for g in set(group))
    grav=ls.get('G',0)*a.legendre_ratio(l,'G')/den if l>1 else 0
    elec=ls['E']*a.legendre_ratio(l,'E')/den
    power=l+sum(c.degrees[v] for v in group)-3+2*group.count('D')+2*sum(v in 'AB' for v in group)+2*(l==1)
    correction=sp.Rational(sum(v in 'QO' for v in group)-sum(v in 'AB' for v in group)-2*group.count('D'),4)
    pair=(0,elec) if l==1 else (grav+elec,grav+elec)
    if power==9:
        return [0,0,*pair]
    return [*pair,0 if l==1 else correction*pair[0]+grav/2,
            (correction-sp.Rational(1,2))*elec if l==1 else correction*pair[1]+elec/2]


def verify():
    with open(Path(__file__).resolve().parent / 'angular_coefficients.json',encoding='utf-8') as fi:
        table={(r['l'],r['inputs'],r['j']):[sp.Rational(r[v]) for v in ('N7','Phi7','N9','Phi9')]
               for r in json.load(fi)}
    total=0
    for l in (1,3,5):
        for group in c.groups:
            ls=(l,*(c.degrees[g] for g in group))
            n=sum(ls[1:])
            p=l+n-3+2*group.count('D')+2*sum(g in 'AB' for g in group)+2*(l==1)
            if n<l or p>9:
                continue
            js,samples,frame=c.frame(ls,group[0]==group[1])
            want=frame*sp.Matrix([table.get((l,group,j),[0]*4) for j in js])
            # These measurements include two angular configurations beyond
            # the rank required to identify the full equivariant tensor.
            vals=sp.Matrix([strong_row(l,group,h) for h in samples])
            assert vals==want,(l,group,vals-want)
            print('L',l,group,'rank',len(js),'strong field projections',len(samples),'PASS',flush=True)
            total+=len(samples)
    f.set_polarized(False)
    print(total,'polarized field-equation projections reproduce the table')


if __name__=='__main__':
    verify()
