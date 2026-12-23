"""Complex baseband is in Hz and seconds. Deterministic functions for the receiver."""
import numpy as np
from numpy.linalg import eigh, svd, lstsq, eigvals, solve, norm
from scipy.signal import firwin, lfilter, resample_poly, find_peaks
from scipy.optimize import linear_sum_assignment
from numpy.lib.stride_tricks import sliding_window_view

FS=1000.
H=firwin(65,400,fs=4000,window='hamming')
HI=firwin(65,440,fs=4000,window='hamming')
AR=np.poly([.94,.92*np.exp(2j*np.pi*.012),.92*np.exp(-2j*np.pi*.012)]).real
CH=np.array([1,.65*np.exp(.4j),-.35*np.exp(-.7j),.20*np.exp(1.1j)])
FU=np.array([40,180,191,-100.])
AU=np.array([1,.75,.65,.55])
FB=np.array([35,46,24.])
AB=np.array([.90,.28,.25])

def phasor(f,t):
    return np.exp(2j*np.pi*np.outer(t,f))

def cn(g,n):
    return (g.standard_normal(n)+1j*g.standard_normal(n))/np.sqrt(2.)

def mix(z,df=0.):
    t=np.arange(len(z))/4000.
    return np.real(z*np.exp(2j*np.pi*1000*t))*2*np.exp(-2j*np.pi*(1000+df)*t)

def down(x):
    return resample_poly(x,1,4,window=H,axis=-1)

def receive(g,n,f,a,snr=15,csr=25,target_present=True):
    """Independent real-IF record. Return reference, main and undistorted target.
    The AWGN variance at the IF compensates the DDC noise bandwidth.
    """
    L=n+64
    A=a*np.exp(2j*np.pi*g.random(len(f)))
    s=phasor(f,np.arange(4*L)/4000.)@A
    c=lfilter([1.],AR,cn(g,L+504))[500:]
    d=lfilter(CH,[1.],c)[4:]
    scale=norm(a)*10**(csr/20)*np.sqrt(L)/norm(d)
    u=scale*c[4:]
    u+=cn(g,L)*norm(u)/np.sqrt(L)*10**(-35/20)
    z=resample_poly(np.vstack([u,scale*d]),4,1,window=HI,axis=-1)
    if target_present:z[1]+=s
    osc=np.array([1,1j,-1,-1j])
    carrier=np.tile(osc,L)
    y=(z*carrier).real
    y[1]+=g.normal(size=4*L)*norm(a)*10**(-snr/20)/(2*norm(H))
    r,b=down(2*y*carrier.conj())[:,32:-32]
    return r,b,s[::4][32:-32]*int(target_present)

def design(u,m):
    return sliding_window_view(u,m)[:,::-1].copy()

def weights(u,y,m=8,D=4,others=False):
    """Krylov form of the multistage Wiener solution. Rows act on FIR taps.
    Two projection passes keep the basis orthogonal. Fit in the reduced data space.
    """
    A=design(u,m); z=y[m-1:]
    R=A.conj().T@A/len(A); p=A.conj().T@z/len(A)
    V=np.zeros((m,D),complex); v=p
    for i in range(D):
        for _ in range(2):
            v=v-V[:,:i]@(V[:,:i].conj().T@v)
        if norm(v)<1e-13: raise ArithmeticError('degenerate Krylov basis')
        V[:,i]=v/norm(v); v=R@V[:,i]
    def mw(k):
        B=V[:,:k]
        return B@lstsq(A@B,z,rcond=None)[0]
    if not others:return mw(D)
    return np.array([mw(1),mw(2),mw(3),mw(4),lstsq(A,z,rcond=None)[0],
                     solve(R+1e-3*np.trace(R).real/m*np.eye(m),p)]).T

def test(g,f=FU,a=AU,snr=15,csr=25,train=1024,n=128,m=8):
    u,y,_=receive(g,train,f,a,snr,csr)
    w=weights(u,y,m)
    r,d,s=receive(g,n+m-1,f,a,snr,csr)
    return d[m-1:],d[m-1:]-design(r,m)@w,s[m-1:]

def sinr(x,s):
    return 20*np.log10(norm(s)/norm(x-s))

def subspace(x,k=4,m=32):
    """Forward-backward smoothed covariance and total least-squares ESPRIT."""
    X=sliding_window_view(x,m).T.copy()
    R=X@X.conj().T/X.shape[1]
    R=.5*(R+R[::-1,::-1].conj())
    U=eigh(R)[1][:,-k:]
    W=svd(np.column_stack([U[:-1],U[1:]]),full_matrices=False)[2].conj().T
    Phi=-solve(W[k:,k:].T,W[:k,k:].T).T
    f=np.angle(eigvals(Phi))*FS/(2*np.pi)
    return f,U

def music(U,f):
    A=phasor(f,np.arange(len(U))/FS)
    return 1/np.maximum(len(U)-np.sum(abs(U.conj().T@A)**2,axis=0),1e-14)

def fit(x,f):
    return lstsq(phasor(f,np.arange(len(x))/FS),x,rcond=1e-4)[0]

def refine(x,f,steps=5):
    """Separable nonlinear least squares. Project off the complex amplitudes.
    Guarantee nonincreasing residual norm via backtracking. No truth inputs.
    """
    t=(np.arange(len(x))-(len(x)-1)/2)/FS
    def state(f):
        E=phasor(f,t); a=lstsq(E,x,rcond=None)[0]
        r=x-E@a
        return E,a,r,norm(r)
    f=f.copy()
    E,a,r,v=state(f)
    for _ in range(steps):
        B=2j*np.pi*t[:,None]*E*a
        J=B-E@lstsq(E,B,rcond=None)[0]
        step=lstsq(np.vstack([J.real,J.imag]),np.r_[r.real,r.imag],rcond=None)[0]
        step=np.clip(step,-FS/len(x)/2,FS/len(x)/2)
        if max(abs(step))<1e-5:break
        for alpha in (1,.5,.25,.125,.0625):
            ff=(f+alpha*step+500)%1000-500
            if not separated(ff,len(x)): continue
            BB,aa,rr,vv=state(ff)
            if vv<v:
                f,E,a,r,v=ff,BB,aa,rr,vv
                break
        else:break
    return f,abs(a)

def spectrum(x,nfft=4096):
    return abs(np.fft.fft(x*np.hamming(len(x)),nfft))**2

def peak_freq(x,k=4):
    p=spectrum(x)
    ix=find_peaks(np.r_[p[-1],p,p[0]])[0]-1
    if len(ix)<k: raise ArithmeticError('too few local peaks')
    return np.fft.fftfreq(len(p),1/FS)[ix[np.argsort(-p[ix])[:k]]]

def errors(f,truth):
    d=abs((truth[:,None]-f[None,:]+500)%1000-500)
    i,j=linear_sum_assignment(d**2)
    return d[i,j],j

def features(x):
    """Two scalar features. A single-peak score and an integrated energy fraction."""
    p=spectrum(x,1024); f=np.fft.fftfreq(len(p),1/FS)
    d=abs((f-f[np.argmax(p)]+500)%1000-500)
    far=(d>=50)&(d<=210)
    noise=p[(abs(f)>260)&(abs(f)<340)].mean()
    # Subtract the same estimated noise level from every bin before summing.
    peak=p[far].max()/p.max()
    energy=(p[far].sum()-noise*far.sum())/p[d<50].sum()
    return np.array([peak,energy])

def threshold(a,b):
    """Midpoint of adjacent scores maximizing calibration balanced accuracy."""
    assert len(a)==len(b)
    v=np.unique(np.r_[a,b]);t=(v[:-1]+v[1:])/2
    gain=np.searchsorted(np.sort(b),t)-np.searchsorted(np.sort(a),t)
    ix=np.flatnonzero(gain==gain.max())
    return t[ix[len(ix)//2]]

def separated(f,n):
    delta=abs((f[:,None]-f[None,:]+500)%1000-500)
    return np.min(delta+1000*np.eye(len(f)))>=.2*FS/n

def pursuit(x,k):
    """Orthogonal matching pursuit on a dense grid. Refit after each new line."""
    n=len(x); q=[]; r=x; axis=np.fft.fftfreq(4096,1/FS)
    t=np.arange(n)/FS
    for _ in range(k):
        p=abs(np.fft.fft(r,4096))
        for v in q:
            p[abs((axis-v+500)%1000-500)<.2*FS/n]=0.
        q.append(axis[p.argmax()])
        E=phasor(q,t); r=x-E@lstsq(E,x,rcond=None)[0]
    return np.array(q)

def estimate(x,f):
    """Compare the two starts, without using true frequencies or amplitudes."""
    v=refine(x,f) if separated(f,len(x)) else (f,abs(fit(x,f)))
    u=refine(x,pursuit(x,len(f)))
    def rss(pair):
        fi=pair[0]
        if not separated(fi,len(x)):return np.inf
        return norm(x-phasor(fi,np.arange(len(x))/FS)@fit(x,fi))
    pick=int(rss(u)<rss(v))
    return v,(v,u)[pick],pick,u
