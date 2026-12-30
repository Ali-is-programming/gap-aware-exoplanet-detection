"""Joint local GLS with exposure-integrated trapezoids, selected by held-out orbits."""
import numpy as np
from .local_gls import prepare_proposals
from .processing import phase

def profile(x,p,t0,d):
    _,rho,s=prepare_proposals(x)
    u=phase(x.t,p,t0)
    durations,edges=np.meshgrid(d*np.array([.85,1.,1.15,1.3,1.5]),[0.,.1,.2,.3])
    durations=durations.ravel();edges=edges.ravel()
    records=[]
    epochs=np.rint((x.t-t0)/p).astype(int)
    for orbit in np.unique(epochs):
        k=(epochs==orbit)&(abs(u)<=min(.45*p,2.5*d))
        if k.sum()<7:continue
        v=u[k];dt=np.diff(v)
        group=np.r_[0,np.cumsum(dt>x.step+1/24)]
        if group.max()>12:continue
        # Each orbit has a local slope and an independent level in each fragment.
        base=np.column_stack([np.eye(group.max()+1)[group],v/d])
        dist=np.abs(v[:,None,None]+x.step*np.linspace(-.45,.45,10)[None,:,None])
        shape=np.clip((durations/2-dist)/np.maximum(durations*edges,1e-10),0,1).mean(axis=1)
        z=np.column_stack([base,shape,1-x.y[k]])/(x.e[k,None]*s)
        if rho>0:
            r=np.where(np.diff(group)==0,rho**(dt/x.step),0.)[:,None]
            z[1:]=(z[1:]-r*z[:-1])/np.sqrt(1-r*r)
        b=z[:,:base.shape[1]];a=z[:,base.shape[1]:]
        a=a-b@np.linalg.lstsq(b,a,rcond=None)[0]
        h=a[:,:-1];y=a[:,-1]
        records.append((np.sum(h*h,axis=0),y@h))
    if len(records)<3:return None
    info,num=np.array(records).transpose(1,0,2)
    I=info.sum(0);N=num.sum(0)
    # Cross-validated improvement over the no-dip model. Predict each event from all other events.
    pred=np.maximum(0,(N-num)/np.maximum(1e-12,I-info))
    score=(2*pred*num-info*pred**2).sum(0)
    score[(info>1e-5).sum(0)<3]=-np.inf
    if not np.isfinite(score).any():return None
    i=np.argmax(score)
    return dict(v3=1e6*N[i]/I[i],hours3=24*durations[i],edge3=edges[i],cv=score[i],events3=int((info[:,i]>1e-5).sum()))
