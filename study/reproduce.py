"""One command for independent regeneration in a separate, user-selected directory."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=root/'rerun')
    parser.add_argument('--compare',action='store_true',help='compare all numerical arrays to the delivered run')
    options=parser.parse_args()
    out=options.out.resolve()
    if out in [root,root/'data']:raise ValueError('Choose an independent output directory.')
    data=out/'data'
    data.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def run(*args):
        print('Running',args[0],flush=True)
        subprocess.run([sys.executable,*args],check=True,cwd=root,env=env)
    run('experiments.py','--out',data)
    for name in ('stats.py','controls.py','confirm.py'):run(name,'--data',data)
    run('export_check.py','--data',data)
    run('figures.py','--data',data,'--out',out/'figures')
    if options.compare:
        import numpy as np
        total=0
        for p in sorted((root/'data').glob('*.npz')):
            with np.load(p) as a,np.load(data/p.name) as b:
                assert a.files==b.files
                for key in a.files:
                    np.testing.assert_allclose(a[key],b[key],rtol=1e-8,atol=1e-8,err_msg=f'{p.name}/{key}')
                    total+=1
        print('Numerical arrays matching:',total)
        for pattern,loc in (('*.png','figures'),('*.csv','data')):
            files=sorted((root/loc).glob(pattern))
            same=sum(p.read_bytes()==(out/loc/p.name).read_bytes() for p in files)
            print(f'Byte-identical {pattern}: {same}/{len(files)}')
    print('Done:',out)
if __name__=='__main__':main()
