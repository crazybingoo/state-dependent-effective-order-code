"""无需Schur矩阵求逆的AR(1)桥核，用作独立风险计算和强关联分析。"""
import numpy as np


def kernel(positions,anchors,rho):
    pos=np.asarray(positions,int);anchors=sorted(set(anchors));Q=np.zeros((len(pos),len(pos)))
    if rho==0:
        return np.array([[float(s==t and s not in anchors) for t in pos] for s in pos])
    lr=np.log(rho)
    def one_minus(n):return -np.expm1(n*lr)
    for i,s0 in enumerate(pos):
        for j,t0 in enumerate(pos):
            s,t=sorted((s0,t0))
            if any(s<=a<=t for a in anchors):continue
            left=[a for a in anchors if a<s];right=[b for b in anchors if b>t]
            a=max(left) if left else None;b=min(right) if right else None
            v=np.exp((t-s)*lr)
            if a is not None:v*=one_minus(2*(s-a))
            if b is not None:v*=one_minus(2*(b-t))
            if a is not None and b is not None:v/=one_minus(2*(b-a))
            Q[i,j]=v
    return Q


def risks(beta,K,m,rho,phi):
    """独立整数轨道实现，不调用原risk_matrices或原blocks/positions。"""
    d=K.shape[1];nk=len(K);m=np.asarray(m,int);anchor=int(np.flatnonzero(m)[0])
    freq=np.vstack((np.zeros((1,d),int),K,-K))
    coef=np.r_[complex(beta[0]),(beta[1+nk:]-1j*beta[1:1+nk])/2,
               (beta[1+nk:]+1j*beta[1:1+nk])/2]
    groups={}
    for f,c in zip(freq,coef):
        if c==0:continue
        t=int(f[anchor]//m[anchor]);base=tuple(f-t*m)
        groups.setdefault(base,[]).append((t,c))
    risk=np.zeros(d+1)
    for base,items in groups.items():
        pos=np.array([x[0] for x in items]);c=np.array([x[1] for x in items])*np.exp(1j*phi*pos)
        possible={-int(v//mj) for v,mj in zip(base,m) if mj and v%mj==0}
        for q in range(1,d+1):
            anchors=[t for t in possible if np.count_nonzero(np.array(base)+t*m)<q]
            risk[q-1]+=float(np.vdot(c,kernel(pos,anchors,rho)@c).real)
    return risk
