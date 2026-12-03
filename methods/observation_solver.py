"""Estimate a zero-mean coupling increment with instantaneous-feature scaling."""
import numpy as np
from scipy.linalg import eigh

def solve(A,P,y,w,lambdas):
    w=np.asarray(w,dtype=float);w=w/w.sum()
    mean=w@P;scale=np.sqrt(np.maximum(w@(P*P)-mean*mean,1e-12))
    X=(A-mean)/scale;T=X*np.sqrt(w[:,None]);v=y*np.sqrt(w)
    if T.shape[1]<=T.shape[0]:
        ev,U=eigh(T.T@T,check_finite=False);ev=np.maximum(ev,0)
        coef=(U@((U.T@(T.T@v))[:,None]/(ev[:,None]+np.asarray(lambdas)))).T
        branch='primal'
    else:
        ev,U=eigh(T@T.T,check_finite=False);ev=np.maximum(ev,0)
        coef=(T.T@(U@((U.T@v)[:,None]/(ev[:,None]+np.asarray(lambdas))))).T
        branch='dual'
    rhs=T.T@v;norm=max(float(np.linalg.norm(rhs)),1e-12)
    errors=[float(np.linalg.norm(T.T@(T@b-v)+lam*b)/norm) for lam,b in zip(lambdas,coef)]
    assert max(errors)<1e-6,(branch,max(errors))
    beta=coef/scale
    return beta,-beta@mean,errors,branch

def select(A,P,y,V,yv,w,wv,lambdas):
    beta,intercept,errors,branch=solve(A,P,y,w,lambdas)
    risks=wv@((V@beta.T+intercept-yv[:,None])**2)
    best=int(np.flatnonzero(risks<=risks.min()+1e-12)[-1])
    return beta[best],float(intercept[best]),float(lambdas[best]),risks,float(errors[best]),branch
