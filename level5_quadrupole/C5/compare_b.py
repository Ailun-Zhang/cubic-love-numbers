"""Compare exact sphere-integral cubic predictions with implementation B.

Run `python -B C5/compare_b.py` after B5/run.py --cubic and --cubic-do.
To check a single polarized calculation, use --sector do or --sector st.
"""
import argparse
import json
from pathlib import Path

import sympy as sp


DIR = Path(__file__).resolve().parent


def check(sectors):
    predictions = json.loads((DIR/'gaunt_check.json').read_text(encoding='utf-8'))[
        'B_witness_predicted_coefficients']
    q, d, o, s, h = sp.symbols('q d o s h')
    cases = {'st': ('cubic', (s, h), {'QQS': s, 'QQT': h}),
             'do': ('cubic_do', (q, d, o), {'QDD': q*d**2, 'QDO': q*d*o, 'QOO': q*o**2})}
    checked = {}
    for case in sectors:
        suffix, symbols, groups = cases[case]
        src = DIR.parent/'B5'/f't0_m0_{suffix}.json'
        output = json.loads(src.read_text(encoding='utf-8'))
        assert output['parameters'] == [str(v) for v in symbols]
        for field, multiplier in [('lambda', 1), ('F2', -24)]:
            count = 0
            for L in (4, 6):
                for m in range(-L, L+1):
                    polynomial = sp.Poly(output[field].get(f'{L},{m}', '0'), *symbols, domain=sp.QQ)
                    for group, monomial in groups.items():
                        pred = sp.Rational(predictions[str(L)][group][str(m)])*multiplier
                        assert polynomial.coeff_monomial(monomial) == pred, (L, m, group, field)
                        count += 1
            checked[f'{case}_{field}'] = count
    print(json.dumps(checked, indent=2))
    if len(sectors) == 2:
        (DIR/'b_comparison.json').write_text(json.dumps(checked, indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sector', choices=['do', 'st', 'all'], default='all')
    selection = parser.parse_args().sector
    check(('st', 'do') if selection == 'all' else (selection,))
