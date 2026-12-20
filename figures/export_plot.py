"""Save the arrays used to plot each panel. Called on a scratch copy by reproduce.py."""
from pathlib import Path
from fractions import Fraction
import csv
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
DATA.mkdir(exist_ok=True)

def table(filename, header, *columns):
    x = np.column_stack(columns)
    assert np.isfinite(x).all()
    with (DATA/filename).open('w', newline='\n', encoding='ascii') as stream:
        np.savetxt(stream, x, header=header, delimiter=',', fmt='%.17g', comments='')

def towers(g):
    with (DATA/'towers.csv').open('w',newline='',encoding='ascii') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(('ell','c','tower','highlighted_level'))
        for name, arr, sign in [('plus',g['l1'],1),('minus',g['l2'],-1)]:
            for ell in arr:
                level = ell+sign
                shade = {3:'cancelled',4:'resonant'}.get(level,'')
                w.writerow((ell,level,name,shade))

def polygons(g):
    # The angle in the data is the angle in the projected disk. The first
    # vertex lies on the positive vertical axis. G expects the relative angle.
    N = np.array([i for i in g['CASES'] if isinstance(i,int) and i>=3])
    assert N.tolist()==[3,4,5,6]
    fields = np.stack([g['G'](int(i),g['TH'],g['PH']-g['PHI0']) for i in N])
    peak = np.max(np.abs(fields),axis=(1,2))
    assert np.isfinite(fields).all() and (peak>0).all()
    np.savez_compressed(DATA/'polygons.npz',theta=g['th'],phi=g['ph'],
                        phi0=g['PHI0'],N=N,G=fields,maximum=peak)
    with (DATA/'polygon_coefficients.csv').open('w',newline='',encoding='ascii') as stream:
        w = csv.writer(stream,lineterminator='\n')
        w.writerow(('N','alpha_N','alpha_N_plus_2','cos_squared_zero'))
        for i in N:
            a,b=g['alphas'](int(i))
            zero=(1-a/b)/(2*int(i)+3)
            if i==3:
                assert zero==Fraction(37,399)
            w.writerow((i,a,b,zero))

def regularity(g):
    table('regularity.csv','xi,W_over_t3,O_over_t3,E_over_t3',g['xi'],g['w'],g['o'],g['e'])

def charge(g):
    table('charge.csv','Q_over_M,N3,Phi3,N5,Phi5',g['q'],g['n3'],g['p3'],g['n5'],g['p5'])

def tilt_signed(g):
    # Both the unnormalized response in the fixed frame and the two plotted ratios.
    table('tilt_signed.csv','alpha_deg,P_0,D51_0,H51',g['alpha'],g['p'],g['d'],g['h'])
    table('tilt_ratios.csv','alpha_deg,P_over_P90,D51_over_D51_90',
          g['alpha'],g['p']/g['p'][-1],g['d']/g['d'][-1])

def tilt(g):
    table('tilt.csv','alpha_deg,normalized_P_z0,normalized_P_z040,normalized_P_z065',g['alpha'],*g['curves'])

def shape(g):
    t=g['t']
    table('shape_curves.csv','epsilon,P_z0,P_z003,P_z020',t,
          *(g['proj'](t,z) for z in (0,0.03,0.20)))

if __name__ == '__main__':
    jobs={'figRN1_towers':towers,'figRN2_polygons':polygons,'figRN3_regularity':regularity,
          'figRN4_love':charge,'figRN5_tilt':tilt_signed,'figS1a_tilt':tilt,'figS1b_shape':shape}
    which=sys.argv[1]
    export=jobs[which]
    export(runpy.run_path(str(HERE/(which+'.py')),run_name='__main__'))
