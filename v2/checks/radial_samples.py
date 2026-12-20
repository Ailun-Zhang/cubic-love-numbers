"""Record the input samples of the 100-digit fits in the original radial solver.

No changes to the differential equations or the extrapolation. This adapter
runs in its own process, intercepts the argument arrays of fit_zero, and
restores the original callable. Inputs use the dimensional gap K, not Q/M.
"""
from pathlib import Path
import csv
import sys
from fractions import Fraction

def main(repo, out):
    sys.path.insert(0, str(repo / 'away_from_extremality' / 'route_a'))
    import numerical_check as solver
    mp = solver.mp
    fit = solver.fit_zero
    radial = iter([(ell, m) for ell in (1, 3, 5) for m in range(1, min(ell, 2)+1)])
    channels = iter([(example, ell, field)
                     for example, degrees in [('triangle',(3,5)), ('half_gravity',(3,5)), ('crossed_dipole',(1,3))]
                     for ell in degrees for field in ('N','Phi') if (ell,field)!=(1,'N')])
    tails, moments = [], []
    def record(xs, ys):
        if len(xs)==11:
            ell, m = next(radial)
            for i, (x, y) in enumerate(zip(xs,ys)):
                t = 32*Fraction(3,2)**i
                assert mp.almosteq(x, (mp.mpf(t.denominator)/t.numerator)**2)
                tails.append((ell, m, str(t), mp.nstr(y, 100)))
        elif len(xs)==8:
            example, ell, field = next(channels)
            for j,(x,y) in enumerate(zip(xs,ys),4):
                s=Fraction(1,2**j)
                gap=2*s/(1-s*s)
                assert mp.almosteq(x,(mp.mpf(gap.numerator)/gap.denominator)**2)
                moments.append((example, ell, field, j, str(gap), 9 if ell==5 else 7, mp.nstr(y,100)))
        else:
            raise ValueError('Unexpected fit size')
        return fit(xs,ys)
    solver.fit_zero = record
    try:
        solver.fits()
    finally:
        solver.fit_zero = fit
    assert len(tails)==55 and len(moments)==88
    out.mkdir(exist_ok=True,parents=True)
    for name,header,rows in [
        ('radial_tails.csv',('ell','m','t_positive','parity_combination_times_t_to_ell_plus_1'),tails),
        ('gap_samples.csv',('example','ell','field','j','K','power','moment_over_K_to_power'),moments)]:
        with (out/name).open('w',encoding='ascii',newline='') as stream:
            wr = csv.writer(stream, lineterminator='\n')
            wr.writerow(header)
            wr.writerows(rows)
if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve(strict=True),Path(sys.argv[2]))
