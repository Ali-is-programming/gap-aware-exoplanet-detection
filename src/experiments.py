"""Paired trials on copies of a real light curve, with and without an injection."""
from dataclasses import dataclass,asdict
import numpy as np
import pandas as pd
from .processing import Series,phase,events
from .detection import detect,check

@dataclass(frozen=True)
class Design:
    trials:int=4
    seed:int=314
    low:float=.7
    high:float=3.
    period:float=1.62
    depth:float=900
    duration:float=2.
    noise:float=300
    gap:float=6.
    location:str="alternate"
    missing:float=.1
    cutoff:float=7.
    vary:bool=True
    mask_period:float=0.
    mask_epoch:float=0.
    mask_hours:float=3.
    matched_windows:bool=False

def pairs(x,c):
    check(x,c.low,c.high)
    if not c.low<c.period<c.high or c.duration/24>=c.period*.4:
        raise ValueError("Use an injected period inside the search range and a shorter duration.")
    if not (0<=c.missing<1 and c.trials>=1 and c.depth>0 and c.duration>0):
        raise ValueError("Invalid experiment settings.")
    base=np.ones(len(x.t),bool)
    if c.mask_period>0:
        base=abs(phase(x.t,c.mask_period,c.mask_epoch))>=c.mask_hours/48
    if base.sum()<60:
        raise ValueError("The known-signal mask removed too many samples.")
    rng=np.random.default_rng(c.seed)
    for i in range(c.trials):
        p,d,h=c.period,c.depth,c.duration
        if c.vary:
            p=rng.uniform(max(c.low,p*.8),min(c.high,p*1.2))
            d*=rng.uniform(.45,1.55)
            h*=rng.uniform(.75,1.25)
        epoch=x.t[0]+rng.uniform(0,p)
        dist=abs(phase(x.t,p,epoch))
        candidates=np.flatnonzero(base & (dist<h/48))
        center=rng.choice(x.t[candidates]) if len(candidates) else epoch
        center-=float(phase(center,p,epoch))
        loc=("on transit" if i%2==0 else "between") if c.location=="alternate" else c.location
        if loc=="between":
            center+=p/2 if center+p/2<x.t[-1] else -p/2
        elif loc=="random":
            center=rng.uniform(x.t[0],x.t[-1])
        keep=base & (abs(x.t-center)>=c.gap/48) & (rng.random(len(x.t))>=c.missing)
        if keep.sum()<60:
            raise ValueError("Too few samples after masking. Reduce the missing fraction or gap.")
        noise=rng.normal(0,c.noise*1e-6,len(x.t) if c.matched_windows else keep.sum())
        y=x.y[keep]+(noise[keep] if c.matched_windows else noise)
        null=Series(x.t[keep],y,np.hypot(x.e[keep],c.noise*1e-6),x.step)
        # Trapezoid. First and last 15 percent of the duration are ramps.
        shape=np.clip((h/48-dist[keep])/(.15*h/24),0,1)
        injected=Series(null.t.copy(),y-d*1e-6*shape,null.e.copy(),x.step)
        ev=events(null,p,epoch,h/24)
        truth=dict(trial=i+1,true_period=p,true_depth=d,true_hours=h,true_epoch=epoch,
            gap_center=center,placement=loc,visible=int((ev.points>0).sum()),
            hidden=int((ev.points==0).sum()),retained=int(keep.sum()),
            mask_removed=int((~base).sum()),extra_loss=1-keep.sum()/base.sum(),
            transit_points=int((shape>0).sum()))
        yield truth,null,injected

def run(x,c,methods,progress=None):
    rows=[]
    for truth,control,signal in pairs(x,c):
        for kind,data in [("control",control),("injection",signal)]:
            fits,_,errors=detect(data,c.low,c.high,methods)
            for method in methods:
                row={**asdict(c),**truth,"kind":kind,"method":method,"error":errors.get(method,"")}
                f=next((f for f in fits if f["method"]==method),None)
                if f:
                    alert=f["snr"]>=c.cutoff and f["sampled_events"]>=2
                    row.update(f,alert=alert)
                    if kind=="injection":
                        pe=abs(f["period_d"]-truth["true_period"])
                        dt=abs(phase(truth["true_epoch"],f["period_d"],f["epoch_BTJD"]))
                        match=pe<=.01*truth["true_period"] and dt<=truth["true_hours"]/48
                        row.update(period_error=pe,depth_error=abs(f["depth_ppm"]-truth["true_depth"]),
                                   duration_error=abs(f["duration_h"]-truth["true_hours"]),
                                   epoch_error_h=24*dt,recovered=bool(alert and match))
                rows.append(row)
            if progress:
                progress(len(rows)/(2*c.trials*len(methods)))
    return pd.DataFrame(rows)

def interval(k,n):
    if not n:
        return np.nan,np.nan
    z=1.96
    p=k/n
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return (p+z*z/(2*n)-half)/(1+z*z/n),(p+z*z/(2*n)+half)/(1+z*z/n)

def summarize(df):
    out=[]
    for name,allrows in df.groupby("method",sort=False):
        ok=allrows[allrows.error.fillna("")==""]
        a=ok[ok.kind=="injection"]
        b=ok[ok.kind=="control"]
        tp=int(a.recovered.sum()) if len(a) else 0
        fp=int(b.alert.sum()) if len(b) else 0
        wrong=int(a.alert.sum())-tp if len(a) else 0
        n=len(a); m=len(b)
        cl,ch=interval(tp,n)
        fl,fh=interval(fp,m)
        stats=dict(method=name,valid_injections=n,failed_runs=len(allrows)-len(ok),
                   TP=tp,FP_control=fp,TN=m-fp,wrong_alerts=wrong,
                   completeness=tp/n if n else np.nan,low95=cl,high95=ch,
                   FPR=fp/m if m else np.nan,FPR_low=fl,FPR_high=fh,
                   FDR=(fp+wrong)/(tp+fp+wrong) if tp+fp+wrong else np.nan)
        if n:
            for col in ["period_error","depth_error","duration_error"]:
                stats["median_"+col]=float(a[col].median())
            stats["period_error_q90"]=float(a.period_error.quantile(.9))
        out.append(stats)
    return pd.DataFrame(out)
