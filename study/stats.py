"""Compute statistics and source tables from array files. No random resampling."""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import t,norm
import argparse
from radar import AU,FU,threshold,phasor,FS
root=Path(__file__).resolve().parent
methods=['raw_TLS','periodogram','TLS','TLS_fit','dual_fit','OMP_fit']
scores=['raw_peak','raw_band','MWF_peak','MWF_band']
filters=['MWF1','MWF2','MWF3','MWF4','full','loaded']
def read(name,base=root/'data'):
    with np.load(base/(name+'.npz'),allow_pickle=False) as r:
        return dict(r)
def write(name,columns,rows,base):
    with open(base/(name+'.csv'),'w',newline='',encoding='utf-8-sig') as file:
        w=csv.writer(file);w.writerow(columns.split());w.writerows(rows)
def ci(x,axis=0):
    m=x.mean(axis);n=x.shape[axis]
    h=t.ppf(.975,n-1)*x.std(axis,ddof=1)/np.sqrt(n)
    return np.array([m,m-h,m+h])
def prop(b,axis=0):
    n=b.shape[axis];p=b.mean(axis)
    z=norm.ppf(.975);c=p+z*z/(2*n);h=z*np.sqrt((p*(1-p)+z*z/(4*n))/n);w=1+z*z/n
    return np.clip(100*np.array([p,(c-h)/w,(c+h)/w]),0,100)
def contrast(a,b):
    d=100*(a.astype(float)-b.astype(float))
    return [len(d),sum(d>0),sum(d<0),*ci(d)]
def process(base):
    r=read('resolution',base);c=read('classification',base);v=read('varied',base);u=read('training',base)
    T=int(read('run',base)['trials'])
    E=r['errors'];A=r['amp']
    assert np.isfinite(E).all() and np.isfinite(A).all() and E.shape==(7,T,3,6,4)
    np.testing.assert_allclose(abs((r['freq']-FU+500)%1000-500),E,atol=1e-10)
    e=E[...,1:3].max(-1);ok=e<5.5
    stat=[];con=[];gain=[]
    for j,snr in enumerate(r['snr']):
        s=r['sinr'][j]
        np.testing.assert_allclose(s,20*np.log10(np.linalg.norm(r['signals'][j,:,2],axis=-1)[:,None]/
                                     np.linalg.norm(r['signals'][j,:,:2]-r['signals'][j,:,2:3],axis=-1)),atol=1e-10)
        gain.append([snr,*ci(s[:,0]),*ci(s[:,1]),*ci(s[:,1]-s[:,0])])
        for l,n in enumerate(r['N']):
            for k,method in enumerate(methods):
                err=e[j,:,l,k]
                a=100*abs(A[j,:,l,k]/AU-1).mean(-1)
                b=ok[j,:,l,k]
                stat.append([snr,n,method,len(b),sum(b),*prop(b),sum(err<2),sum(E[j,:,l,k].max(-1)<5.5),
                             np.median(err),np.quantile(err,.9),np.median(a),np.mean(a)])
                if k!=4:con.append([snr,n,method,*contrast(ok[j,:,l,4],b)])
    write('enhancement','snr in_db in_lo in_hi out_db out_lo out_hi gain_db gain_lo gain_hi',gain,base)
    write('frequency','snr N method trials resolved pct lo hi within_2Hz all_four median_max_Hz p90_max_Hz median_APE_pct mean_APE_pct',stat,base)
    write('paired','snr N dual_minus trials gained lost diff_pp lo hi',con,base)
    write('training','N method mean_db lo hi',[[n,k,*ci(u['sinr'][:,j,i])]for j,n in enumerate(u['length']) for i,k in enumerate(filters)],base)
    gap=v['params'][:,2]; e2=v['errors'][:,:,1:3].max(-1)
    varied=[]
    for g0,g1 in [(8,18),(8,10),(10,12),(12,14),(14,16),(16,18)]:
        ind=(gap>=g0)&(gap<g1)
        if not ind.any():continue
        for k,name in enumerate(methods[1:]):
            b=e2[ind,k]<gap[ind]/2
            varied.append([g0,g1,name,len(b),sum(b),*prop(b),sum(e2[ind,k]<2)])
    write('gap','min_incl max_excl method trials resolved pct lo hi within_2Hz',varied,base)
    z=c['scores'];cal=c['calibration']
    assert z.shape==(3,2,T,2,4)
    result=[];individual=[]
    for j,snr in enumerate(c['snr']):
        for l,n in enumerate(c['N']):
            for k,name in enumerate(scores):
                cut=c['cut'][l,k]
                assert cut==threshold(cal[1,:,l,k],cal[0,:,l,k])
                pred=z[j,:,:,l,k]>cut; good=pred==np.arange(2)[:,None]
                result.append([snr,n,name,cut,T-pred[0].sum(),pred[0].sum(),T-pred[1].sum(),pred[1].sum(),good.sum(),100*good.mean(),
                               *prop(good[1]),*prop(good[0])])
            for y in range(2):
                for i in range(T):
                    individual.append([snr,n,y,i,*c['params'][j,y,i],*z[j,y,i,l],*(z[j,y,i,l]>c['cut'][l]).astype(int)])
    write('labels','snr N true_drone id center offset scale '+' '.join(scores)+' '+' '.join('drone_'+k for k in scores),individual,base)
    write('classification','snr N method threshold TN FP FN TP correct accuracy_pct sensitivity sens_lo sens_hi specificity spec_lo spec_hi',result,base)
    z=r['signals'][5];mat=phasor(FU,np.arange(128)/FS)
    coef=lambda x:np.linalg.lstsq(mat,x.T,rcond=None)[0].T
    g=coef(z[:,1])/coef(z[:,2])
    write('gain','frequency coherent p10 median p90',
          [[f,abs(g[:,i].mean()),*np.quantile(abs(g[:,i]),[.1,.5,.9])] for i,f in enumerate(FU)],base)
    w=np.hamming(128)
    psd=abs(np.fft.fft(z[:,:2]*w,n=4096,axis=-1))**2/(FS*sum(w*w))
    p=10*np.log10(psd.mean(0))
    write('psd','frequency raw_dB_Hz mwf_dB_Hz',np.fft.fftshift(np.c_[np.fft.fftfreq(4096,1/FS),p.T],axes=0),base)
    write('rmse','SNR N two_freq_rmse_Hz',[[v,n,np.sqrt(np.mean(E[j,:,l,-1,1:3]**2))]
          for j,v in enumerate(r['snr']) for l,n in enumerate(r['N'])],base)
    print('Input arrays checked. CSVs written to',base)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=root/'data')
    process(parser.parse_args().data)
