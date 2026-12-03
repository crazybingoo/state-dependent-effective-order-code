"""All-source Fourier integral regression for the frozen phase-model target."""
from itertools import combinations, product
import numpy as np
from scipy.linalg import eigh
from scipy.signal import hilbert

FS=1024
RIDGES=np.array([1e-5,1e-4,.001,.01,.1,1.,10.,100.])

def frequencies(n, receiver):
    sources=[j for j in range(n) if j!=receiver]
    modes=[];orders=[]
    for j in sources:
        for h in range(1,13):
            k=np.zeros(n,dtype=np.int16);k[j]=h;k[receiver]=-h
            modes.append(k);orders.append(2)
    for size in [2,3]:
        for js in combinations(sources,size):
            for signs in product([-1,1],repeat=size-1):
                vals=(1,)+signs;k=np.zeros(n,dtype=np.int16)
                k[list(js)]=vals;k[receiver]=-sum(vals)
                modes.append(k);orders.append(size+1)
    return np.array(modes),np.repeat(orders,2)

def design(ph,k,chunk=128):
    out=np.empty((len(ph),2*len(k)))
    for j in range(0,len(k),chunk):
        z=ph@k[j:j+chunk].T
        out[:,2*j:2*(j+len(k[j:j+chunk]))]=np.stack([np.sin(z),np.cos(z)],axis=-1).reshape(len(ph),-1)
    return out

def observe(x):
    # Channels x samples. No additional filter is applied to saved Gamma.
    pad=min(2*FS,x.shape[1]-1)
    z=hilbert(np.pad(x,((0,0),(pad,pad)),mode='reflect'),axis=1)[:,pad:-pad]
    return np.unwrap(np.angle(z),axis=1).T,abs(z).T

def past_quality(amp,threshold):
    # A one-sided rolling minimum over exactly the last 257 samples.
    good=np.all(amp>np.asarray(threshold)[None,:],axis=1).astype(np.uint8)
    cumulative=np.r_[0,np.cumsum(1-good)]
    t=np.arange(len(good));left=np.maximum(t-256,0)
    return ((cumulative[t+1]-cumulative[left])==0)&(t>=256)

def anchors(ph,amp,threshold,stride=16,h=16):
    ix=np.arange(2*FS+256,len(ph)-2*FS-h,stride)
    return ix[past_quality(amp,threshold)[ix]]

def integral_design(ph,ix,k,h):
    A=np.zeros((len(ix),2*len(k)))
    for u in range(h+1):
        A+=design(ph[ix+u],k)*(.5 if u in (0,h) else 1.)/h
    return A

def fit_grid(A,y,w=None):
    if w is None:w=np.full(len(A),1/len(A))
    w=np.asarray(w);w=w/w.sum();m=w@A;ym=float(w@y)
    scale=np.sqrt(np.maximum(w@(A*A)-m*m,1e-12))
    Z=(A-m)/scale
    B=Z*np.sqrt(w[:,None]);v=(y-ym)*np.sqrt(w)
    if A.shape[1]<=len(A):
        ev,U=eigh(B.T@B,check_finite=False)
        ev=np.maximum(ev,0);rhs=U.T@(B.T@v)
        bs=(U@(rhs[:,None]/(ev[:,None]+RIDGES))).T/scale
    else:
        ev,U=eigh(B@B.T,check_finite=False)
        ev=np.maximum(ev,0);rhs=U.T@v
        bs=(B.T@(U@(rhs[:,None]/(ev[:,None]+RIDGES)))).T/scale
    return bs,ym-bs@m

def select_fit(A,y,V,yv,w=None,wv=None):
    bs,ics=fit_grid(A,y,w)
    if wv is None:wv=np.full(len(V),1/len(V))
    risks=np.asarray(wv)@((V@bs.T+ics-yv[:,None])**2)
    best=np.flatnonzero(risks<=risks.min()+1e-12)[-1]
    return bs[best],float(ics[best]),float(RIDGES[best]),risks


def own_features(z,ix,i):
    phase=z['phase'];amp=z['amp'].astype(float)
    rates=np.stack([(phase[ix,i]-phase[ix-lag,i])*1024/lag for lag in [4,8,16,32,64,128,256]],axis=1)
    logs=np.stack([np.log(np.maximum(amp[ix,i],1e-20)/np.maximum(amp[ix-lag,i],1e-20)) for lag in [8,32,128]],axis=1)
    phi=phase[ix,i]
    harmonics=np.stack([f(h*phi) for h in range(1,5) for f in [np.sin,np.cos]],axis=1)
    raw=np.c_[rates,logs,harmonics]
    return raw


def task_classification(mses,ratio,q,support):
    own,full=mses[:2];eq=np.asarray(mses[3:7]);D=own-full;M=.1*own+.9*full-eq
    eta=(own-eq)/D if D>0 else None
    if not support:label='insufficient_support'
    elif D<=0:label='full_model_no_gain'
    elif M[q-1]<0:label='selected_loses_benefit'
    elif np.any(M[:q-1]>=0):label='lower_candidate_sufficient'
    else:label='task_supports_selected'
    return dict(label=label,full_gain=D,full_relative_gain=D/own if own>0 else None,
        eta=eta.tolist() if eta is not None else None,task_margins=M.tolist(),
        selected_sufficient=bool(D>0 and M[q-1]>=0),all_lower_insufficient=bool(D>0 and np.all(M[:q-1]<0)),
        selected_compression_pass=bool(ratio[q-1]<=.05),q=q)
