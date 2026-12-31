"""Adaptive 3.4. Only fit() may select a period. check() scores fixed predictions."""
import numpy as np
from .local_gls import prepare_proposals, local_profile
from .spectra33 import BoxLeastSquares

def _depths(x,p,t,d,rho,scale):
    k,i,b=local_profile(x,p,t,d,rho,scale)
    # Demand samples on both sides. A gap is never an observation of zero depth.
    mid=t+p*k
    def count(a,z):
        return np.searchsorted(x.t,mid+z*d)-np.searchsorted(x.t,mid+a*d)
    good=(count(-.5,.5)>=max(2,.45*d/x.step))&(count(-2,-.55)>=2)&(count(.55,2)>=2)
    if good.any():
        good &= i>=.2*np.median(i[good])
    return k[good],1e6*(b[good]/i[good]),1e6/np.sqrt(i[good])

def _stats(y,e):
    if len(y)==0:return np.nan,np.nan
    return float(y.mean()),max(float(np.linalg.norm(e)/len(e)),float(y.std(ddof=1)/np.sqrt(len(y))) if len(y)>1 else 0.,1e-8)

def check(x,p,t,d):
    if not (0<d<.25*p and np.isfinite(t+p+d)):raise ValueError("Check period, midpoint and duration.")
    _,rho,scale=prepare_proposals(x)
    k,y,e=_depths(x,p,t,d,rho,scale)
    _,z,ez=_depths(x,p,t+p/2,d,rho,scale)
    depth,err=_stats(y,e)
    half,he=_stats(z,ez)
    parity=np.nan
    if min(sum(k%2==j) for j in (0,1))>=2:
        (a,ae),(b,be)=[_stats(y[k%2==j],e[k%2==j]) for j in (0,1)]
        parity=abs(a-b)/np.hypot(ae,be)
    n=len(y)
    score=depth/err
    # Thresholds are triage rules. Their scores are not calibrated probabilities.
    verdict="inconclusive"
    if n<3:verdict="too few events"
    elif score>=4 and np.mean(y>0)>=.7 and y.sum()-y.max()>0:
        verdict="repeated dip"
        if parity>=3.5:verdict="alternating depths"
        elif len(z)>=3 and half/he>=4 and half>.12*depth:verdict="midway dip"
    return dict(events=n,positive=int(sum(y>0)),depth_ppm=depth,error_ppm=err,score=score,
                parity_score=parity,midway_events=len(z),midway_ppm=half,midway_score=half/he,verdict=verdict)

def fit(training,p,t,d):
    """Refine around the v3.3 period. Guard against jumps to an unrelated phase."""
    if not 1<=len(training)<=3 or not (0<d<.25*p and .4<=p<=12 and np.isfinite(t)):
        raise ValueError("Use 1 to 3 training sectors and a duration shorter than a quarter period.")
    trials=[prepare_proposals(x)[0] for x in training.values()]
    times,flux,errors=[np.concatenate([getattr(s,a) for s in trials]) for a in ('t','y','e')]
    idx=np.argsort(times)
    if np.any(np.diff(times[idx])<=0):raise ValueError("Training observations overlap.")
    span=np.ptp(times)
    # Limit phase drift between adjacent grid points to about 1/12 duration.
    steps=int(np.clip(np.ceil(.004*span*12/d),100,6000))
    grid=p*(1+.004*np.arange(-steps,steps+1)/steps)
    bls=BoxLeastSquares(times[idx],flux[idx],dy=errors[idx])
    result=bls.power(grid,[d],oversample=12)
    q=np.asarray(result.period)
    epochs=np.asarray(result.transit_time)
    anchor=next(iter(training.values()))
    at=t+round((np.median(anchor.t)-t)/p)*p
    shift=(epochs-at+q/2)%q-q/2
    power=np.where((np.abs(shift)<=.7*d)&np.isfinite(result.power),result.power,0.)
    best=int(np.argmax(power))
    out=dict(seed_days=p,period=p,epoch=t,width=d,ratio=0.,action="seed retained",steps=len(grid))
    if power[best]<=0:return out
    far=np.abs(q-q[best])*span/q[best]>.55*q[best]
    ratio=float(power[far].max()/power[best]) if far.any() else 0.
    out['ratio']=ratio
    if best in (0,len(q)-1):out['action']="edge of search - seed retained"
    elif d>=.25*q[best]:out["action"]="trial too broad - seed retained"
    elif ratio>=.97:out['action']="competing cycle counts - seed retained"
    else:
        pp=float(q[best]);tt=float(at+shift[best])
        tt+=round((t-tt)/pp)*pp
        before=[check(s,p,t,d) for s in training.values()]
        after=[check(s,pp,tt,d) for s in training.values()]
        votes=sum(r['events']>=2 and r['score']>=3 for r in after)
        if votes<len(training) or any(a['score']>=4 and b['score']<.8*a['score'] for a,b in zip(before,after)):
            out['action']="weak training support - seed retained"
        else:out.update(period=pp,epoch=tt,action="timing refined")
    return out
