"""Full third-order representative, including the quotient metric and shift.

reconstruct(seeds) works at any fixed k with dimensionless Schwarzschild
seed amplitudes. The output is polynomial data plus regular degree
derivatives. Free growing modes can be reset at a specified matching scale.
"""
from pathlib import Path
import json
import sympy as sp
import coefficients as c
import direct_fields as f
import response as a
import radial_kernel as r


def growing_adjustment(l,kind,pol,logweight,k,scale):
    """Fix the third-order independent growing coefficient at radius scale.
    Transverse chi=sqrt(t^2-1)*w requires subleading polynomial coefficients."""
    m=2 if kind=='G' else 1
    if kind=='G':
        bare=r.number(pol[0].get((l,),sp.QQ.zero))
    else:
        bare=sum(((-1)**j*sp.binomial(sp.Rational(1,2),j)*r.number(v)
                  for (power,),v in pol[3].items()
                  if power>=l-1 and (power-l+1)%2==0
                  for j in [(power-l+1)//2]),sp.S.Zero)
    gamma=2*sp.harmonic(2*l)-sp.harmonic(l)-sp.harmonic(l-m)-sp.log(2)
    return -bare-logweight*(gamma+sp.log(scale/k))


def reconstruct(seeds,k=sp.S.One,scale=sp.S.One):
    f.set_polarized(False)
    fields=f.make_fields(seeds)
    eq=f.field_equations(fields)
    shift=f.shift_equation(fields)[3]
    logs=[f.Z]*4
    record=[]
    for l in range(10):
        for m,H in enumerate(c.real_basis(l)):
            pol,coeff=f.solve_strong(eq,l,H,profiles=True)
            ax=f.component(shift,H)
            if l>1:
                ax=(-2*ax).exquo(r.d)/(r.J(l)*(r.J(l)-2))
            else:
                assert not ax,(l,ax)
            for slot,v in enumerate([*pol,ax]):
                if v:
                    fields[slot][3]+=f.lift(v,True)*f.lift(H)
            for typ,weight in coeff.items():
                u,b,w=r.mode((l,typ))
                for slot,v in enumerate((2*u,r.zero,-b,-2*r.d*w)):
                    logs[slot]+=f.lift((2*l+1)*weight*v,True)*f.lift(H)
            if any(pol) or ax or any(coeff.values()):
                homogeneous={typ:growing_adjustment(l,typ,pol,coef,k,scale)
                             for typ,coef in coeff.items()}
                record.append(dict(l=l,basis_index=m,H=str(H),
                    polynomial=dict(zip(('u','b','a','w','shift_stream'),map(str,[*pol,ax]))),
                    regular_degree_derivatives={typ:str(v) for typ,v in coeff.items() if v},
                    add_regular_mode_at_matching_scale={typ:str(v) for typ,v in homogeneous.items() if v}))
    residual=f.field_equations(fields)
    sphere=f.x**2+f.y**2+f.z**2-1
    for row,correction in zip(residual,logs):
        for v in [*row[:3],row[3]+correction]:
            assert not v.rem([sphere]), 'scalar/Einstein residual'
    for v in f.shift_equation(fields):
        assert not v.rem([sphere]), 'axial momentum residual'
    flux=[[f.component(p,a.A.one) for p in row] for row in f.conserved_currents(fields)]
    assert flux==[[r.one,r.zero,r.zero,r.zero],[r.zero]*4,[r.zero]*4],flux
    return record,fields


def main():
    x,y,z,rad=a.x,a.y,a.z,a.r2
    t=x*(x*x-3*y*y)
    k=sp.Rational(9,40); m=sp.Rational(41,40)
    one=sp.S.One
    cases={'triangle_second':[(2,(3*z*z-rad)/2,-one/2,one/2),(3,t,-5*one/8,5*one/8)],
           'half_source':[(2,(x*x-y*y)/2,-one,0),(3,x*y*z,-5*one/4,0)],
           'axis_second':[(2,(3*z*z-rad)/2,-one/2,one/2),(3,(5*z**3-3*z*rad)/2,-5*one/8,5*one/8)],
           'balanced_crossed_dipole':[(1,x,1/m,one),(2,(3*z*z-rad)/2,-one/2,one/2)],
           'independent_mixed_towers':[(1,x+y,1/m,one),(2,x*y,-one/2,one/2),
                                       (2,(3*z*z-rad)/2,one,one),(3,t,-5*one/8,5*one/8),
                                       (3,x*y*z,one,one)]}
    results={}
    for name,data in cases.items():
        seeds=[]
        for l,H,g,e in data:
            for typ,v in [('G',m*g-e),('E',m*e-g)]:
                if v:
                    seeds.append(((l,typ),H,v*k**(l-1)))
        records,fields=reconstruct(seeds,k)
        results[name]={'k':str(k),'matching_scale':'1','linear_seeds':[[l,typ,str(h),str(v)] for (l,typ),h,v in seeds],
                       'quadratic':{slot:str(row[2]) for slot,row in zip(('u','b','a','w','shift_stream'),fields)},
                       'cubic':records}
        print(name,'through degree 9; scalar, metric, axial and three flux checks PASS;',len(records),'cubic harmonics',flush=True)
    with open(Path(__file__).resolve().parent / 'solution_examples.json','w',encoding='utf-8') as fi:
        json.dump(results,fi,indent=2)


if __name__=='__main__':
    main()
