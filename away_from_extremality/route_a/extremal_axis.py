"""Extremal logarithms extracted from the NONextremal strong solution;
also test every common-axis seed vertex at cubic order."""
from pathlib import Path
from itertools import combinations_with_replacement
import json
from math import factorial,prod
import sympy as sp
import coefficients as c
import direct_fields as f
import verify_coefficients as v
import response as a


def log_check():
    for L in (3,5):
        for group in ('QQD','QQO'):
            ls=(L,*(c.degrees[g] for g in group))
            js,samples,frame=c.frame(ls,True)
            measured=[]
            for sample in samples:
                eq=v.full_sources(group,sample[1:])
                logs=f.solve_strong(eq,L,sample[0])
                if L==5:
                    assert logs['G']+logs['E']==0
                den=prod(factorial(group.count(g)) for g in set(group))
                measured.append((logs['G']+logs['E'])/den if L==3 else (logs['E']-logs['G'])/(3*den))
            coeff=frame[:len(js),:].inv()*sp.Matrix(measured[:len(js)])
            assert frame*coeff==sp.Matrix(measured)
            expected={(3,'QQD'):{2:-sp.Rational(20,21),4:sp.Rational(5,7)},
                      (3,'QQO'):{2:sp.Rational(15,28),4:-sp.Rational(55,126)},
                      (5,'QQD'):{},(5,'QQO'):{2:-sp.Rational(57,22),4:sp.Rational(1235,396)}}[L,group]
            assert list(coeff)==[expected.get(j,0) for j in js]
            print('F3 L',L,group,'intermediate degrees',js,'overlap log',list(coeff),'PASS')
    f.set_polarized(False)


def axis_check():
    # In a common frame every allowed input and output is proportional to
    # its m=0 harmonic. Test each independent multispecies monomial.
    labels=[(1,'E'),(2,'G'),(2,'E'),(3,'G'),(3,'E')]
    count=0
    for tri in combinations_with_replacement(labels,3):
        tot=sum(l for l,s in tri)
        for L in range(1,tot+1):
            if (L+tot)%2:
                continue
            for kind in ('E',) if L==1 else ('G','E'):
                if (sum(s=='E' for l,s in tri)+(kind=='E'))%2:
                    continue
                idx=((L,kind),*tri)
                h=tuple(c.real_basis(l)[0] for l,s in idx)
                assert not a.vertex(idx,h),(idx,h)
                count+=1
    print(count,'allowed common-axis seed vertices, l=1..9: identically zero at finite k.')


def flux_check():
    labels=[('D','E'),('Q','G'),('Q','E'),('O','G'),('O','E')]
    total=0
    for tri in combinations_with_replacement(labels,3):
        ls=[c.degrees[typ] for typ,kind in tri]
        H=[c.real_basis(l)[0] for l in ls]
        eq,fields=v.full_sources(''.join(t[0] for t in tri),H,
            custom=[(int(s=='G'),int(s=='E')) for _,s in tri],with_fields=True)
        pol,coeff=f.solve_strong(eq,0,a.A.one,profiles=True)
        for slot,p in enumerate(pol):
            fields[slot][-1]+=f.lift(p,True)
        currents=f.conserved_currents(fields)
        for row in currents:
            assert all(not f.component(p,a.A.one) for p in row[1:])
        total+=1
    f.set_polarized(False)
    print(total,'polarized seed triples: zero perturbation of all three conserved target fluxes.')


def difference_check():
    with open(Path(__file__).resolve().parent / 'angular_coefficients.json',encoding='utf-8') as fi:
        for row in json.load(fi):
            L,S,j=[row[s] for s in ('l','inputs','j')]
            if L==3:
                d7,n9,e9=(sp.Rational(row[s]) for s in ('N7','N9','Phi9'))
                lam={('QQD',2):-sp.Rational(20,21),('QQD',4):sp.Rational(5,7),
                     ('QQO',2):sp.Rational(15,28),('QQO',4):-sp.Rational(55,126)}.get((S,j),0)
                assert e9-n9+sp.Rational(3,14)*d7==-sp.Rational(16,735)*lam
    print('L=3 difference identity for every row: PASS')


if __name__=='__main__':
    log_check()
    axis_check()
    flux_check()
    difference_check()
