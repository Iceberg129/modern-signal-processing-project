"""Export generated short-window observations for the independent OMP implementation."""
from pathlib import Path
from scipy.io import savemat
import argparse
from stats import read,root

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=root/'data')
    args=p.parse_args()
    r=read('resolution',args.data)
    savemat(args.data/'short_window.mat',
            {'samples':r['signals'][[2,5],:,1,:64],'snr':r['snr'][[2,5]],
             'py_freq':r['freq'][[2,5],:,0,5,:]},do_compression=True)
