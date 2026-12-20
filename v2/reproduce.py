"""Regenerate paper data in a clean scratch directory. No network access required."""
from pathlib import Path
import argparse
import contextlib
import os
import shutil
import subprocess
import sys
import tempfile

V2 = Path(__file__).resolve().parent
REPO = V2.parent
CHECKS = V2 / 'checks'
AFFINE = REPO / 'non_axisymmetric' / 'implementation_a' / 'exact_logs.json'
FIGURES = {
    'figRN1_towers':'towers', 'figRN2_polygons':'polygons',
    'figRN3_regularity':'radial', 'figRN4_love':'charge',
    'tilt_signed':'tilt_signed', 'tilt':'tilt', 'shape_order':'shape_order'
}
def execute(folder, log, program, *args):
    print('Running', program.name, flush=True)
    env = {**os.environ,'MPLBACKEND':'Agg','SOURCE_DATE_EPOCH':'1797724800',
           'MPLCONFIGDIR':str(folder/'.mplconfig')}
    cmd = [sys.executable,'-B','-X','utf8',str(program),*map(str,args)]
    r = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, encoding='utf8')
    if r.returncode:
        print(r.stdout, r.stderr, file=sys.stderr)
        r.check_returncode()
    if r.stderr:
        print(r.stderr, file=sys.stderr)
    log.write_text(r.stdout, encoding='utf8', newline='\n')

def solve(folder, extended):
    out = folder/'data'
    for label,program,args in [
        ('triangle','triangle.py',()),
        ('tilt_test','tilt_test.py',(REPO,out/'tilt_seeds.csv')),
        ('shape_test','shape_test.py',(REPO,out/'shape_samples.csv',out/'shape_seeds.csv')),
        ('signed_direct','signed_direct.py',(REPO,)),
        ('archive_project','horizon/archive_project.py',(AFFINE,)),
        ('rank_check','horizon/rank_check.py',(AFFINE,)),
        ('compare_release','response/compare_release.py',(REPO,)),
        ('strong_rows','response/strong_rows.py',(REPO,)),
        ('radial_samples','radial_samples.py',(REPO,out))]:
        if label=='radial_samples' and not extended:
            continue
        execute(folder,folder/'results'/(label+'.txt'),CHECKS/program,*args)

def make_plots(folder):
    plot = folder/'plots'
    shutil.copytree(V2/'plots',plot)
    if not (folder/'data/shape_samples.csv').exists():
        shutil.copyfile(V2/'data/shape_samples.csv',folder/'data/shape_samples.csv')
    for name,out in FIGURES.items():
        execute(folder,folder/'results'/(name+'.txt'),plot/'export_plot.py',name)
        shutil.copyfile(plot/(name+'.pdf'),folder/'figures'/(out+'.pdf'))

def compare(folder, profiles):
    import numpy as np
    status = []
    numeric = {'regularity.csv','charge.csv','tilt_signed.csv','tilt.csv',
               'shape_curves.csv','tilt_ratios.csv'}
    for file in sorted((folder/'data').iterdir()):
        ref = V2/'data'/file.name
        if not ref.is_file():
            raise AssertionError('Missing reference data: '+file.name)
        if file.name=='polygons.npz':
            with np.load(file,allow_pickle=False) as new, np.load(ref,allow_pickle=False) as old:
                assert set(new.files)==set(old.files)
                for key in new.files:
                    np.testing.assert_allclose(new[key],old[key],atol=2e-13,rtol=2e-13,equal_nan=False)
        elif file.name in numeric:
            assert file.read_bytes().splitlines()[0]==ref.read_bytes().splitlines()[0]
            load=lambda p:np.loadtxt(p,delimiter=',',skiprows=1)
            np.testing.assert_allclose(load(file),load(ref),rtol=1e-11,atol=1e-15,equal_nan=False)
        else:
            assert file.read_bytes()==ref.read_bytes(),file.name
        status.append(file.name)
    if profiles=='all':
        assert set(status)=={p.name for p in (V2/'data').iterdir() if p.suffix in {'.csv','.npz'}}
    print('Matched',len(status),'datasets:',', '.join(status))
    if profiles!='checks':
        assert set(p.stem for p in (folder/'figures').glob('*.pdf'))==set(FIGURES.values())

def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--mode',choices=('figures','checks','all'),default='all',
                     help='figures reuses the stored markers, checks omits plotting and high-precision fits')
    arg.add_argument('--out',type=Path,help='keep outputs in a new directory outside this repository')
    args = arg.parse_args()
    if not __debug__:
        arg.error('Run with assertions enabled (do not use -O).')
    if args.out:
        out=args.out.resolve()
        if out.exists() or out.is_relative_to(REPO):
            arg.error('--out must name a new directory outside the repository')
        out.mkdir(parents=True)
        target=contextlib.nullcontext(str(out))
    else:
        target=tempfile.TemporaryDirectory(prefix='rn-reproduction-')
    with target as path:
        folder=Path(path)
        for sub in ('data','results','figures'):
            (folder/sub).mkdir()
        if args.mode!='figures':
            solve(folder,args.mode=='all')
        if args.mode!='checks':
            make_plots(folder)
        compare(folder,args.mode)
        print('Checks passed.' if not args.out else 'Checks passed. Results in '+str(folder))
if __name__=='__main__':
    main()
