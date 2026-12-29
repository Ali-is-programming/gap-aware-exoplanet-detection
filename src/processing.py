from dataclasses import dataclass
import numpy as np
import pandas as pd

@dataclass
class Series:
    t: np.ndarray
    y: np.ndarray
    e: np.ndarray
    step: float

def prepare(df, meta, column="PDCSAP_FLUX", strict=True):
    """Finite positive error, no replacement samples, preserve raw row indices."""
    if meta.get("pipeline")=="QLP" and column=="PDCSAP_FLUX" and column not in df:
        column="DET_FLUX" if "DET_FLUX" in df else "KSPSAP_FLUX"
    a=df[["TIME",column,column+"_ERR","QUALITY"]].to_numpy(float)
    t,f,e,q=a.T
    valid=np.isfinite(a).all(axis=1)&(e>0)
    keep=valid & ((q==0) if strict else True)
    idx=np.flatnonzero(keep)
    idx=idx[np.argsort(t[idx],kind="stable")]
    idx=idx[np.r_[True,np.diff(t[idx])>0]] if len(idx) else idx
    if len(idx)<20 or (med:=np.median(f[idx]))<=0:
        raise ValueError("Need at least 20 usable points and a positive median.")
    x=Series(t[idx],f[idx]/med,e[idx]/med,meta["cadence_s"]/86400)
    audit=dict(flux=column,raw=len(df),invalid=int((~valid).sum()),
               flagged_removed=int((valid&~keep).sum()),duplicates=int(keep.sum()-len(idx)),
               strict_quality=strict,kept=len(idx),median=float(med),
               first_BTJD=x.t[0],last_BTJD=x.t[-1])
    return x,audit,idx

def table(x):
    return pd.DataFrame(dict(BTJD=x.t,relative_flux=x.y,relative_error=x.e))

def gaps(x, long_hours=1.):
    dt=np.diff(x.t)
    i=np.flatnonzero(dt>1.5*x.step)
    width=dt[i]-x.step
    gap=pd.DataFrame(dict(start_BTJD=x.t[i]+x.step/2,end_BTJD=x.t[i+1]-x.step/2,
                          hours=width*24,missing_est=np.rint(width/x.step).astype(int),
                          long_gap=width*24>=long_hours))
    n=len(x.t)+gap.missing_est.sum()
    summary=dict(gaps=len(i),hours_lost=float(width.sum()*24),missing_est=int(n-len(x.t)),
                 coverage=float(len(x.t)/n),long_hours=long_hours,long_count=int(gap.long_gap.sum()))
    return gap,summary

def bin_time(x,minutes=10):
    """Inverse-variance binning. Never insert empty bins."""
    step=minutes/1440
    if step<=x.step*1.001:
        return x
    edges=np.floor((x.t-x.t[0])/step+1e-6).astype(int)
    _,i=np.unique(edges,return_inverse=True)
    w=x.e**-2
    sums=np.bincount(i,weights=w)
    def mean(a):
        return np.bincount(i,weights=w*a)/sums
    return Series(mean(x.t),mean(x.y),sums**-.5,step)

def phase(t,p,t0):
    return (t-t0+p/2)%p-p/2

def events(x,p,t0,duration):
    k=np.arange(np.ceil((x.t[0]-duration/2-t0)/p),np.floor((x.t[-1]+duration/2-t0)/p)+1)
    mid=t0+k*p
    n=np.searchsorted(x.t,mid+duration/2)-np.searchsorted(x.t,mid-duration/2)
    return pd.DataFrame(dict(center_BTJD=mid,points=n,coverage_est=np.minimum(1,n*x.step/duration)))
