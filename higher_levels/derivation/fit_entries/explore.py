from pathlib import Path
import json
import sympy as s

ROOT = Path(__file__).resolve().parents[2]
raw = json.loads((ROOT/'maps_A.json').read_text())

def tab(c,m,ell,row):
    r=raw[f'{c},{m}']
    return s.Rational(r['M'][row][r['cols'].index(ell)])

def step(j,m):
    return s.prod(t*t-m*m for t in (j+1,j+2))

if __name__=='__main__':
    for c in range(2,7):
        N=c+1
        aa=tab(c,1,c-1,0)/step(c-1,1)
        dd=tab(c,1,c+1,1)/step(c+1,1)
        b1,b2=tab(c,1,c+1,0),tab(c,2,c+1,0)/4
        g=(b2-b1)/3
        h=b1-g
        fr=lambda a: str(a)+' = '+str(s.factorint(abs(a.p)))+' / '+str(s.factorint(a.q))
        print('c:',c,'N',N,'\na:',fr(aa),'\nd:',fr(dd),'\ng:',fr(g),'h:',fr(h),' -h/g:',-h/g)
