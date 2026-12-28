"""Locked calibration/test comparison for sector 2 (one observation per star)."""
from pathlib import Path
import numpy as np
import pandas as pd
import warnings
from itertools import product
from .archive import load
from .processing import Series,bin_time,phase,prepare,events
from .detection import detect
from .experiments import summarize

METHODS=["BLS","Segment","TLS"]
ROOT=Path("reports/study")

def disk_loss(distance,ratio):
    """Uniform source. Area common to two circles divided by the stellar area."""
    z=np.asarray(distance,float)
    out=np.zeros_like(z)
    out[z<=1-ratio]=ratio**2
    edge=(z>1-ratio)&(z<1+ratio)
    u=z[edge]
    a=np.arccos(np.clip((u*u+1-ratio**2)/(2*u),-1,1))
    b=np.arccos(np.clip((u*u+ratio**2-1)/(2*u*ratio),-1,1))
    out[edge]=(a+ratio**2*b-u*np.sin(a))/np.pi
    return np.clip(out,0,ratio**2)

def transit(t,p,t0,h,depth,impact,step):
    ratio=np.sqrt(depth*1e-6)
    speed=48*np.sqrt((1+ratio)**2-impact**2)/h
    offsets=step*np.array([-1/3,0.,1/3])
    dt=phase(t[:,None]+offsets,p,t0)
    return disk_loss(np.hypot(impact,speed*dt),ratio).mean(axis=1)

def simulations(x,tic):
    # Match the same underlying signal, mask and noise in each pair of placements.
    for block in range(2):
        seed=int(tic)*10+block
        rng=np.random.default_rng(seed)
        p=rng.uniform(1.1,2.4)
        t0=x.t[0]+rng.uniform(0,p)
        d=(450,1200)[block]
        h=(1.8,2.5)[block]
        b=(.2,.6)[block]
        fraction=(.05,.15)[block]
        loss=transit(x.t,p,t0,h,d,b,x.step)
        extra=rng.normal(0,250e-6,len(x.t))
        random_keep=rng.random(len(x.t))>=fraction
        mids=events(x,p,t0,h/24)
        good=mids.loc[(mids.coverage_est>=.8)&(mids.center_BTJD>x.t[0]+.2)&
                      (mids.center_BTJD<x.t[-1]-p/2-.2),"center_BTJD"]
        if good.empty:
            raise ValueError("No well-sampled interior transit available.")
        center=float(rng.choice(good.to_numpy()))
        for shift,loc in [(0.,"on transit"),(p/2,"between")]:
            keep=random_keep&(abs(x.t-center-shift)>=3/24)
            z=x.t[keep]
            base=x.y[keep]
            sigma=np.hypot(x.e[keep],250e-6)
            truth=dict(tic=int(tic),block=block,seed=seed,true_period=p,true_epoch=t0,true_depth=d,
                       true_hours=h,impact=b,missing=fraction,placement=loc,gap_center=center+shift,
                       kept=int(keep.sum()),transit_points=int((loss[keep]>0).sum()))
            for kind,flux in [("control",base),("injection",base*(1-loss[keep]))]:
                obs=bin_time(Series(z,flux+extra[keep],sigma,x.step),15)
                yield dict(**truth,kind=kind),obs

def evaluate(star,flux):
    raw,meta=load(Path("cache",star.product).with_suffix(".json"))
    if meta["tic"]!=int(star.tic) or meta["sha256"]!=star.sha256:
        raise ValueError("Observation identity mismatch.")
    x=prepare(raw,meta,flux,True)[0]
    rows=[]
    for truth,y in simulations(x,star.tic):
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always")
            fits,_,errors=detect(y,.9,2.7,METHODS)
        for method in METHODS:
            f=next((f for f in fits if f["method"]==method),None)
            item=dict(**truth,role=star.role,flux=flux,product=star.product,method=method,
                      error=errors.get(method,""),run_warnings=" | ".join(dict.fromkeys(str(a.message) for a in notes)))
            if f:
                item.update(f)
                if truth["kind"]=="injection":
                    pe=abs(f["period_d"]-truth["true_period"])
                    epoch_error=24*abs(phase(truth["true_epoch"],f["period_d"],f["epoch_BTJD"]))
                    item.update(period_error=pe,depth_error=abs(f["depth_ppm"]-truth["true_depth"]),
                        duration_error=abs(f["duration_h"]-truth["true_hours"]),epoch_error_h=epoch_error,
                        match=bool(pe<=.01*truth["true_period"] and epoch_error<=truth["true_hours"]/2))
            rows.append(item)
    return pd.DataFrame(rows)

def calibrate(raw):
    """Keep the two highest control peaks of 24 per method. Never read held-out rows here."""
    if set(raw.role)!={"calibration"}:
        raise ValueError("Only calibration stars may set the thresholds.")
    records=[]
    for m in METHODS:
        g=raw[raw.method.eq(m)&raw.error.fillna("").eq("")]
        c=g[(g.kind=="control")&(g.sampled_events>=2)].snr.sort_values(ascending=False)
        if len(c)<3:
            raise ValueError("Insufficient calibration controls.")
        boundary=float(c.iloc[1]/2+c.iloc[2]/2)
        ok=g[(g.kind=="injection") & g.match.eq(True) & (g.snr>=boundary)&(g.sampled_events>=2)]
        records.append(dict(method=m,threshold=boundary,n_control=len(c),cal_alerts=int((c>=boundary).sum()),
            n_matched=len(ok),period_radius_d=ok.period_error.quantile(.90,interpolation="higher") if len(ok) else np.nan))
    return pd.DataFrame(records)

def score(raw,thresholds):
    df=raw.merge(thresholds[["method","threshold","period_radius_d"]],on="method",validate="many_to_one")
    df["alert"]=(df.snr>=df.threshold)&(df.sampled_events>=2)&df.error.fillna("").eq("")
    df["recovered"]=df.alert & df.match.eq(True)
    df["within_radius"]=df.recovered & (df.period_error<=df.period_radius_d)
    return df

def summarize_test(df):
    stats=summarize(df)
    for i,row in stats.iterrows():
        g=df[(df.method==row.method)&df.recovered]
        stats.loc[i,"inside_period_band"]=g.within_radius.sum()
        stats.loc[i,"conditional_coverage"]=g.within_radius.mean() if len(g) and g.period_radius_d.notna().any() else np.nan
    return stats

def bootstrap(df,method="Segment",reference="BLS"):
    """Cluster by star to preserve the matched trial structure."""
    g=df[(df.kind=="injection") & df.error.fillna("").eq("")]
    wide=g.pivot(index=["tic","block","placement"],columns="method",values="recovered")
    paired=wide[[method,reference]].dropna().astype(float)
    deltas=(paired[method]-paired[reference]).groupby(level=0).mean().to_numpy()
    if not len(deltas):
        raise ValueError("No paired measurements.")
    draws=np.random.default_rng(2612).choice(deltas,(10000,len(deltas))).mean(axis=1)
    lo,hi=np.quantile(draws,[.025,.975])
    signs=np.array(list(product([-1,1],repeat=len(deltas))))
    p=float(np.mean(np.abs(signs@deltas)>=abs(deltas.sum())))
    return dict(method=method,against=reference,stars=len(deltas),difference=deltas.mean(),lower=lo,upper=hi,paired_sign_p=p)

def run_study(stars,flux,root):
    if stars.tic.duplicated().any() or not (stars.role.value_counts().to_dict()=={"calibration":6,"test":6}):
        raise ValueError("Need six distinct calibration and six distinct test stars.")
    root.mkdir(parents=True,exist_ok=True)
    for role in ["calibration","test"]:
        tables=[]
        for s in stars[stars.role==role].itertuples():
            print(flux,role,s.tic,flush=True)
            tables.append(evaluate(s,flux))
        raw=pd.concat(tables,ignore_index=True)
        raw.to_csv(root/(role+"-raw.csv"),index=False)
        if role=="calibration":
            thresholds=calibrate(raw)
            thresholds.to_csv(root/"thresholds.csv",index=False)
            print(thresholds.to_string(),flush=True)
        scored=score(raw,thresholds)
        scored.to_csv(root/(role+"-scored.csv"),index=False)
        stats=summarize_test(scored)
        stats.to_csv(root/(role+"-summary.csv"),index=False)
        print(stats.to_string(),flush=True)
        if role=="test":
            pd.DataFrame([bootstrap(scored,m) for m in ("Segment","TLS")]).to_csv(root/"differences.csv",index=False)
            pd.concat([summarize_test(g).assign(placement=k) for k,g in scored.groupby("placement")]).to_csv(root/"placement.csv",index=False)
