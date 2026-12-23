"""Confirm full-chain short-window performance on 1,000 additional phase/noise draws."""
from experiments import rng,root
from radar import test,subspace,errors,refine,FU
from radar import pursuit
from stats import np,prop,contrast,write,read
from pathlib import Path
import argparse

def confirm(base):
    seed=int(read('run',base)['seed']);T=1000
    E=np.empty((2,T,2,4));rows=[]
    for j,snr in enumerate([6,15]):
        for i in range(T):
            _,x,_=test(rng(98,i,seed),snr=snr)
            x=x[:64]
            E[j,i,0]=errors(subspace(x)[0],FU)[0]
            E[j,i,1]=errors(refine(x,pursuit(x,4))[0],FU)[0]
        b=E[j,:,:,1:3].max(-1)<5.5
        rows.append([snr,*prop(b[:,0]),*prop(b[:,1]),*contrast(b[:,1],b[:,0])])
    np.savez_compressed(base/'confirm.npz',errors=E)
    write('confirm','snr tls_pct lo_tls hi_tls omp_fit_pct lo_omp hi_omp pairs gained lost diff_pp lo_diff hi_diff',rows,base)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=root/'data')
    confirm(p.parse_args().data)
