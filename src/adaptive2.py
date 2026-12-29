"""Adaptive v2. Compare a common line to a parallel line with level changes."""
import numpy as np
from .local_gls import prepare_proposals

def window(x,center,width,span,rho,scale):
    k=np.abs(x.t-center)<=span
    t=x.t[k]; dt=np.diff(t)
    if len(t)<6:return None
    h=np.clip((width/2+x.step/2-np.abs(t-center))/x.step,0.,1.)
    if not (np.any(h>0) and np.any(h==0)):return None
    edge=dt>1/24+x.step
    group=np.r_[0,np.cumsum(edge)]
    # Avoid a large or underdetermined fit on very fragmented observations.
    ng=int(group[-1])
    if ng>12 or len(t)<ng+5:return None
    design=np.column_stack([np.ones(len(t)),(t-center)/width,-h]+[(group==i) for i in range(1,ng+1)]+[x.y[k]-1])
    design/=x.e[k,None]*scale
    if rho>0:
        r=np.where(edge,0.,rho**(dt/x.step))[:,None]
        design[1:]=(design[1:]-r*design[:-1])/np.sqrt(1-r*r)
    def solve(a):
        u,s,v=np.linalg.svd(a,full_matrices=False)
        if s[-1]<1e-8*s[0]:return None
        b=(v.T/s)@u.T
        return b@design[:,-1],b@b.T
    base=solve(design[:,:3])
    if base is None:return None
    a,c=base
    w=0.;score=0.;d=a[2];variance=c[2,2]
    if ng:
        alt=solve(design[:,:-1])
        if alt is None:return None
        b,f=alt
        # Mean squared standardized level change, with the transit fitted jointly.
        score=max(0.,float(b[3:]@np.linalg.solve(f[3:,3:],b[3:])/ng))
        w=score**2/(score**2+1.65**4)
        d+=w*(b[2]-a[2])
        variance+=w*w*max(0.,f[2,2]-c[2,2])
    return dict(midpoint_btjd=float(center),gaps=ng,weight=float(w),one_ppm=float(a[2]*1e6),
                depth_ppm=float(d*1e6),scale_ppm=float(np.sqrt(variance)*1e6))

def refit(x,p,t,width):
    _,rho,scale=prepare_proposals(x)
    rows=[]
    for n in range(int(np.floor((x.t[0]-t)/p)),int(np.ceil((x.t[-1]-t)/p))+1):
        q=window(x,t+n*p,width,min(.45*p,2.5*width),rho,scale)
        if q:rows.append(q)
    return rows
