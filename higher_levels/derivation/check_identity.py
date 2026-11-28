"""Cross-check the symbolic outputs of both field-equation derivations and the fit."""
from pathlib import Path
import json
import sympy as sp

here = Path(__file__).resolve().parent
c,m,n,u = sp.symbols("c m N u")
symbols = {x.name:x for x in (c,m,n,u)}
def read(name):
    return json.loads((here/name).read_text(encoding="utf-8-sig"))
def expr(value):
    return sp.sympify(value,locals=symbols)

gnc = read("derive_field/all_m.json")
polar = read("verify/symbolic_polar.json")
fit = read("fit_entries/result.json")["entries"]
names = {"mp":("M11","M21"),"black":("M12","M22")}
H = lambda j: ((j+1)**2-m**2)*((j+2)**2-m**2)
a = 6*(c+4)*(2*c**2+7)/(c*(c+1)**2*(c+2)*(2*c-1)*(2*c+1)*(2*c+3)*(2*c+5))
b = 18*(c-1)*(c+4)/((c+1)*(c+2)**2*(2*c+1)*(2*c+3)*(2*c+5)**2)
d = 6*(c-1)*(c+4)*(2*c**2+12*c+25)/((c+1)*(c+2)**3*(c+3)*(2*c+3)*(2*c+5)**2*(2*c+7))
reported = {"M11":-m**2*a*H(c-1),"M12":m**2*b*(3*c**2+9*c+5-5*m**2),
            "M21":sp.S.Zero,"M22":-m**2*d*H(c+1)}

residuals = {}
for column, keys in names.items():
    for row, key in enumerate(keys):
        diffs = [expr(gnc[column][row]),expr(polar[column]["derived"][row]),
                 expr(fit[key]).subs({n:c+1,u:m**2})]
        delta = [sp.cancel(value-reported[key]) for value in diffs]
        assert delta == [0,0,0], (key,delta)
        residuals[key] = list(map(str,delta))

N = c+1
alpha_lo = -18*N*(N-1)*(N-2)*(N+3)/((N+1)**2*(2*N+1)*(2*N+3)**2)
alpha_hi = -6*N*(N-2)*(N+3)*(2*N**2+8*N+15)/((N+1)**2*(2*N+3)**2*(2*N+5))
assert sp.cancel(reported["M12"].subs(m,N)-alpha_lo) == 0
assert sp.cancel(reported["M22"].subs(m,N)-4*alpha_hi/(N+2)) == 0
lower = read("polar/polar_finite.json")
checked = {}
for cs, cases in lower.items():
    C = int(cs)
    assert len(cases) == 2*C
    for label, pair in cases.items():
        ms,column=label.split(",")
        M=int(ms)
        for name, obs in zip(names[column], pair):
            assert sp.Rational(obs)==reported[name].subs({c:C,m:M}), (C,M,column,name)
    checked[cs]=2*len(cases)

summary = {"symbolic_residuals_against_equations_1_2_in_order_GNC_polar_fit":residuals,
           "two_sectoral_symbolic_residuals":[0,0],
           "finite_polar_entries_checked_by_c":checked}
(here/"identity_checks.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
print(json.dumps(summary))

