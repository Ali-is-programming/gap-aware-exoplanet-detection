"""Phase 13. Local transit contrast with irregular-time AR(1) innovations."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from .processing import Series,phase
from .detection import result,bls

VARIANTS=("Median BLS","Local WLS","Unsplit GLS","Local GLS")

def breaks(x):
    return np.r_[True,np.diff(x.t)>1/24+x.step]

def prepare_proposals(x):
    """Only this proposal search uses the 12 h median. All local refits use original y."""
    cuts=np.flatnonzero(breaks(x))
    trend=np.empty_like(x.y,dtype=float)
    for i,j in zip(cuts,np.r_[cuts[1:],len(x.t)]):
        idx=pd.to_timedelta(x.t[i:j]-x.t[i],unit="D")
        trend[i:j]=pd.Series(x.y[i:j],index=idx).rolling("12h",center=True,min_periods=1).median().to_numpy()
    residual=x.y-trend
    scaled=residual/x.e
    med=np.median(scaled)
    scale=max(1.,1.4826*np.median(abs(scaled-med)))
    v=np.clip((scaled-med)/scale,-3.,3.)
    adj=(np.abs(np.diff(x.t)/x.step-1)<.3)&~breaks(x)[1:]
    a,b=v[:-1][adj],v[1:][adj]
    denom=np.sqrt((a@a)*(b@b))
    rho=float(np.clip((a@b)/denom,0.,.85)) if len(a)>=20 and denom>0 else 0.
    return Series(x.t,1+residual,x.e,x.step),rho,float(scale)

def local_profile(x,p,t0,duration,rho,scale=1.,split=True):
    """Return additive depth information and numerator for each orbit."""
    u=phase(x.t,p,t0)
    inside=np.abs(u)<=min(2.5*duration,.45*p)
    ids=np.flatnonzero(inside)
    if not len(ids):
        return np.array([]),np.array([]),np.array([])
    t=x.t[ids]
    epoch=np.rint((t-t0)/p).astype(int)
    new=np.r_[True,np.diff(epoch)!=0]
    cut=new.copy()
    if split:
        cut[1:]|=np.diff(t)>1/24+x.step
    group=np.cumsum(cut)-1
    time=u[ids]/duration
    h=np.clip((duration/2+x.step/2-np.abs(u[ids]))/x.step,0.,1.)
    # Apply the same inverse square-root covariance to data, box and both nuisance columns.
    matrix=np.column_stack((np.ones(len(t)),time,h,x.y[ids]-1))/(x.e[ids,None]*scale)
    if rho>0:
        r=np.r_[0.,np.exp(np.log(rho)*np.diff(t)/x.step)]
        r[cut]=0.
        matrix[1:]=(matrix[1:]-matrix[:-1]*r[1:,None])/np.sqrt(1-r[1:,None]**2)
    intercept,slope,box,y=matrix.T
    def remove(z,col):
        numer=np.bincount(group,weights=z*col)
        denom=np.bincount(group,weights=col*col)
        beta=np.divide(numer,denom,out=np.zeros_like(numer),where=denom>1e-12)
        return z-col*beta[group]
    slope=remove(slope,intercept)
    box=remove(remove(box,intercept),slope)
    y=remove(remove(y,intercept),slope)
    # No information from fragments without a sampled transit and a baseline.
    contrast=(np.bincount(group,weights=(h>0).astype(float))>0)&(np.bincount(group,weights=(h==0).astype(float))>0)
    valid=(np.bincount(group)>=3)&contrast
    box=box*valid[group]
    orbit=np.cumsum(new)-1
    info=np.bincount(orbit,weights=box*box)
    num=-np.bincount(orbit,weights=box*y)
    keep=info>1e-8
    return epoch[new][keep],info[keep],num[keep]

def estimate(orbit,info,num):
    total=float(info.sum())
    if total<=0 or len(info)<2:
        return None
    d=max(0.,float(num.sum())/total)
    shares=info/total
    # Sensitivity to dropping any single informative transit at a fixed template.
    rest=total-info
    leave=np.divide(num.sum()-num,rest,out=np.zeros_like(info),where=rest>0)
    return dict(depth=d,err=total**-.5,snr=d*np.sqrt(total),
        effective_events=float(1/(shares@shares)),informative_events=len(info),
        max_event_share=float(shares.max()),min_leave_one_depth_ppm=float(leave.min()*1e6),
        orbit_leverage=float(np.sqrt(np.sum(shares*(orbit-shares@orbit)**2))))

def shortlist(power):
    a=np.where(np.isfinite(power),power,-np.inf)
    indices=np.flatnonzero((a>=np.r_[-np.inf,a[:-1]])&(a>=np.r_[a[1:],-np.inf]))
    return indices[np.argsort(a[indices])[::-1][:24]]

def search_local(x,lo,hi,methods=VARIANTS):
    clean,rho,scale=prepare_proposals(x)
    first,r=bls(clean,lo,hi)
    fits=[]; spectra={}; errors={}
    if "Median BLS" in methods:
        first["method"]="Median BLS"
        fits.append(first)
        spectra["Median BLS"]=(r.period,r.power)
    indices=shortlist(r.power)
    for name in ("Local WLS","Unsplit GLS","Local GLS"):
        if name not in methods:
            continue
        corr=0. if name=="Local WLS" else rho
        candidates=[]
        for i in indices:
            stats=estimate(*local_profile(x,r.period[i],r.transit_time[i],r.duration[i],
                                          corr,scale,split=name!="Unsplit GLS"))
            if stats and stats["snr"]>0:
                candidates.append((i,stats))
        if not candidates:
            errors[name]="No positive local contrast supported by two distinct events."
            continue
        i,best=max(candidates,key=lambda q:q[1]["snr"])
        f=result(name,x,r.period[i],r.transit_time[i],r.duration[i],best["depth"],best["err"],best["snr"])
        f.update({k:v for k,v in best.items() if k not in ("depth","err","snr")})
        f.update(rho=corr,noise_scale=scale,peaks_checked=len(indices),positive_peaks=len(candidates))
        fits.append(f)
        spectra[name]=(np.array([r.period[j] for j,_ in candidates]),np.array([q["snr"]**2 for _,q in candidates]))
    return fits,spectra,errors
