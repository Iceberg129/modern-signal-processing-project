"""Generate the real-IF signals and run the receiver and controlled experiments."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from pathlib import Path
import argparse
from radar import (test,receive,weights,design,subspace,fit,estimate,peak_freq,errors,
                   features,threshold,sinr,down,mix,phasor,FS,FU,AU,AB,norm)
root=Path(__file__).resolve().parent
BASE=20261224
def rng(block,i,seed=BASE):
    return np.random.default_rng([seed,block,i])

def calibrate_ddc(out):
    """Compare the demodulated complex envelope and tone shifts with theory."""
    T=np.arange(4*(1024+64))/4000
    sig=phasor(FU,T)
    def measure(df):
        z=np.array([down(mix(v,df))[32:-32] for v in sig.T])
        slope=np.polyfit(np.arange(1024)/FS,np.unwrap(np.angle(z),axis=1).T,1)[0]
        return z,slope/(2*np.pi)
    z,g=measure(0); _,ff=measure(12)
    rel=norm(AU@z-sig[::4][32:-32]@AU)/norm(sig[::4][32:-32]@AU)
    assert max(abs(ff-g+12))<.001
    np.testing.assert_allclose(g,FU,atol=.001,rtol=0)
    assert rel < .001
    np.savez(out/'ddc.npz',freq=FU,ideal=g,offset=ff,rel=rel)
    print('DDC relative RMS',rel,'shift',ff-g,flush=True)

def trainstudy(out,T,seed):
    lens=np.array([32,64,128,256,512,1024])
    S=np.empty((T,len(lens),6))
    for i in range(T):
        g=rng(1,i,seed); u,y,_=receive(g,1024,FU,AU)
        r,d,s=receive(g,135,FU,AU); X=design(r,8)
        for j,n in enumerate(lens):
            W=weights(u[:n],y[:n],others=True)
            S[i,j]=20*np.log10(norm(s[7:])/norm((d[7:]-s[7:])[:,None]-X@W,axis=0))
    np.savez_compressed(out/'training.npz',sinr=S,length=lens)
    print('training',S.mean(0).round(2),flush=True)

def resolution(out,T,seed):
    snrs=np.array([0,3,6,9,12,15,18])
    Ns=np.array([64,96,128])
    F=np.empty((len(snrs),T,len(Ns),6,4)); A=np.empty(F.shape)
    E=np.empty(F.shape); pick=np.zeros(F.shape[:3],int)
    S=np.empty((len(snrs),T,2)); X=np.empty((len(snrs),T,3,128),complex)
    for i in range(T):
        for j,snr in enumerate(snrs):
            # Common phase and noise draws across SNR, independent between trials.
            d,x,s=test(rng(2,i,seed),snr=snr)
            X[j,i]=[d,x,s]; S[j,i]=sinr(d,s),sinr(x,s)
            for l,n in enumerate(Ns):
                z=x[:n]; f=subspace(z)[0]
                (fc,ac),(fb,ab),pick[j,i,l],(fo,ao)=estimate(z,f)
                raw=subspace(d[:n])[0]
                for k,(u,q) in enumerate([(d[:n],raw),(z,peak_freq(z)),(z,f),(z,fc),(z,fb),(z,fo)]):
                    a=ac if k==3 else (ab if k==4 else (ao if k==5 else abs(fit(u,q))))
                    e,ix=errors(q,FU)
                    F[j,i,l,k]=q[ix]; A[j,i,l,k]=a[ix]; E[j,i,l,k]=e
    np.savez_compressed(out/'resolution.npz',snr=snrs,N=Ns,freq=F,amp=A,errors=E,sinr=S,signals=X,choice=pick)
    print('pair success',np.round((E[:,:,:,:,1:3].max(-1)<5.5).mean(1)*100,1),flush=True)
    print('enhance',S.mean(1).round(2),flush=True)

def variable(g,uav):
    body=g.uniform(20,60)
    if uav:
        space=g.uniform(60,160); scale=g.uniform(.3,1)
        f=body+np.array([0,space,space+11,-space])
        a=AU*np.array([1,scale,scale,scale])
    else:
        space=g.uniform(5,15);scale=g.uniform(.7,1.3)
        f=body+np.array([0,space,-space]);a=AB*np.array([1,scale,scale])
    return f,a,(body,space,scale)

def classify(out,T,seed):
    # Stage 1: freeze thresholds at a separate set of varied scenes.
    # Stage 2: evaluate at three input SNR values with two window sizes.
    N=[64,128];SNR=[0,6,15];ncal=T
    def one(g,label,snr):
        f,a,p=variable(g,label)
        d,x,s=test(g,f,a,snr)
        scores=[]
        for n in N:
            scores.append([*features(d[:n]),*features(x[:n])])
        return scores,p
    cal=np.empty((2,ncal,2,4));ct=np.empty((2,ncal,4))
    for y in range(2):
        for i in range(ncal):
            g=rng(10+y,i,seed);snr=g.uniform(6,15)
            cal[y,i],par=one(g,y,snr);ct[y,i]=[*par,snr]
    cut=np.array([[threshold(cal[1,:,l,k],cal[0,:,l,k]) for k in range(4)] for l in range(2)])
    Q=np.empty((len(SNR),2,T,2,4));P=np.empty((len(SNR),2,T,3))
    for j,snr in enumerate(SNR):
        for y in range(2):
            for i in range(T):
                Q[j,y,i],P[j,y,i]=one(rng(20+y,i,seed),y,snr)
    np.savez_compressed(out/'classification.npz',snr=SNR,N=N,calibration=cal,cal_params=ct,
                        cut=cut,scores=Q,params=P)
    ok=(Q>cut)==np.arange(2)[None,:,None,None,None]
    print('thresholds',cut,'accuracy',100*ok.mean((1,2)),'weak drone',
          [100*ok[j,1,P[j,1,:,2]<.5].mean(0) for j in range(3)],flush=True)


def varied(out,T,seed):
    # A new test set varies the unknown gap, including spacings below one DFT bin.
    G=np.empty((T,4)); E=np.empty((T,5,4)); pick=np.zeros(T,int)
    F=np.empty(E.shape)
    for i in range(T):
        g=rng(3,i,seed)
        body=g.uniform(20,60);offset=g.uniform(80,160)
        gap=g.uniform(8,18); scale=g.uniform(.6,1)
        f=body+np.array([0,offset,offset+gap,-offset])
        a=AU*np.array([1,scale,scale,scale])
        G[i]=body,offset,gap,scale
        _,x,_=test(g,f,a,snr=15)
        z=x[:64];init=subspace(z)[0]
        (fc,_),(fb,_),pick[i],(fo,_)=estimate(z,init)
        for k,q in enumerate([peak_freq(z),init,fc,fb,fo]):
            E[i,k],ix=errors(q,f);F[i,k]=q[ix]
    np.savez_compressed(out/'varied.npz',params=G,errors=E,freq=F,choice=pick)
    print('varied rate', (E[:,:,1:3].max(-1)<G[:,2,None]/2).mean(0),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=root/'rerun')
    parser.add_argument('--trials',type=int,default=500)
    parser.add_argument('--seed',type=int,default=BASE)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    calibrate_ddc(args.out)
    for fn in (trainstudy,varied,classify,resolution):
        fn(args.out,args.trials,args.seed)
    np.savez(args.out/'run.npz',seed=args.seed,trials=args.trials)
