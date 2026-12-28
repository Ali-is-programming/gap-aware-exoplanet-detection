"""Profile out one unknown offset per continuous observing segment."""
import numpy as np
from .processing import phase
from .detection import result

def profile(x,period,epoch,duration,break_hours=1.):
    group=np.r_[0,np.cumsum(np.diff(x.t)>max(1.5*x.step,break_hours/24+x.step))]
    w=x.e**-2
    h=(abs(phase(x.t,period,epoch))<duration/2).astype(float)
    sums=np.bincount(group,weights=w)
    def center(z):
        return z-(np.bincount(group,weights=w*z)/sums)[group]
    a,b=center(h),center(x.y)
    info=np.sum(w*a*a)
    if info<1e-10:
        return 0.,np.inf,0.,len(sums)
    d=max(0.,-np.sum(w*a*b)/info)
    return d,info**-.5,d*d*info,len(sums)

def rerank(x,r):
    power=np.nan_to_num(r.power,nan=-np.inf)
    peaks=np.flatnonzero((power>=np.r_[-np.inf,power[:-1]]) & (power>=np.r_[power[1:],-np.inf]))
    indices=peaks[np.argsort(power[peaks])[::-1][:24]]
    trials=[profile(x,r.period[i],r.transit_time[i],r.duration[i]) for i in indices]
    scores=np.array([q[2] for q in trials])
    k=int(np.argmax(scores))
    i=indices[k]
    d,se,score,n=trials[k]
    f=result("Segment",x,r.period[i],r.transit_time[i],r.duration[i],d,se,np.sqrt(score))
    f.update(segments=int(n),delta_chi2=float(score),peaks_checked=len(indices))
    return f,(r.period[indices],scores)
