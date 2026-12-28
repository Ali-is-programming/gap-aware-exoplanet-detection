"""Locked, paired Phase 13 evaluation. Reproduce with python phase13.py."""
from pathlib import Path
import warnings
import hashlib
import numpy as np
import pandas as pd
from src.archive import load
from src.processing import Series,bin_time,events,phase,prepare
from src.study import transit,score,summarize_test,bootstrap
from src.local_gls import VARIANTS
from src.detection import detect

OUT=Path("reports/phase13")
METHODS=["BLS","Segment","TLS",*VARIANTS]
PLACES=["none","between","partial","hidden"]
FLUXES=["PDCSAP_FLUX","SAP_FLUX"]
def cases(x,tic):
    for block,depth in enumerate((350.,700.)):
        seed=100*int(tic)+block+13
        rng=np.random.default_rng(seed)
        p=rng.uniform(1.1,2.4)
        epoch=x.t[0]+rng.uniform(0,p)
        hours=2.4
        signal=transit(x.t,p,epoch,hours,depth,.45,x.step)
        noise=rng.normal(0,250e-6,len(x.t))
        retained=rng.random(len(x.t))>=.10
        mid=events(x,p,epoch,hours/24)
        mids=mid.center_BTJD.to_numpy()
        # Require both locations inside the retained span and well sampled before removal.
        def count(center,width):
            return np.searchsorted(x.t,center+width/48)-np.searchsorted(x.t,center-width/48)
        valid=(count(mids,6)>=.9*6/(24*x.step))&(count(mids+p/2,1.5)>=.9*1.5/(24*x.step))
        valid&=(mids>x.t[0]+.2)&(mids+p/2<x.t[-1]-.2)
        if not valid.any():
            raise ValueError("No event with both placements observed.")
        center=float(rng.choice(mids[valid]))
        for place,width,shift in zip(PLACES,[0.,1.5,1.5,6.],[0.,p/2,0.,0.]):
            keep=retained & (abs(x.t-center-shift)>=width/48)
            err=np.hypot(x.e[keep],250e-6)
            truth=dict(block=block,seed=seed,true_period=p,true_depth=depth,true_hours=hours,true_epoch=epoch,
                placement=place,gap_h=width,gap_center=center+shift,event_center=center,kept=int(keep.sum()),
                event_points=int(np.sum(keep & (abs(x.t-center)<hours/48))),transit_points=int(np.sum(signal[keep]>0)))
            for kind,flux in [("control",x.y),("injection",x.y*(1-signal))]:
                y=bin_time(Series(x.t[keep],flux[keep]+noise[keep],err,x.step),15)
                yield dict(**truth,kind=kind),y

def evaluate(star,col):
    raw,meta=load(Path("cache",star.product).with_suffix(".json"))
    assert meta["tic"]==star.tic and meta["sha256"]==star.sha256
    x=prepare(raw,meta,col)[0]
    rows=[]
    for truth,y in cases(x,star.tic):
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always")
            fits,_,errors=detect(y,.9,2.7,METHODS)
        for method in METHODS:
            f=next((v for v in fits if v["method"]==method),None)
            record=dict(**truth,tic=star.tic,role=star.role,flux=col,product=star.product,method=method,
                        error=errors.get(method,""),warnings=" | ".join(dict.fromkeys(str(a.message) for a in notes)))
            if f:
                record.update(f)
                if truth["kind"]=="injection":
                    pe=abs(f["period_d"]-truth["true_period"])
                    dt=24*abs(phase(truth["true_epoch"],f["period_d"],f["epoch_BTJD"]))
                    record.update(period_error=pe,depth_error=abs(f["depth_ppm"]-truth["true_depth"]),
                        duration_error=abs(f["duration_h"]-truth["true_hours"]),epoch_error_h=dt,
                        match=bool(pe<=.01*truth["true_period"] and dt<=truth["true_hours"]/2))
            rows.append(record)
    return pd.DataFrame(rows)

def fit_cutoffs(raw):
    if set(raw.role)!={"calibration"}:
        raise ValueError("Never use test stars to set cutoffs.")
    table=[]
    for m in METHODS:
        g=raw[raw.method.eq(m)&raw.error.fillna("").eq("")]
        c=g[(g.kind=="control")&(g.sampled_events>=2)].snr.sort_values(ascending=False)
        if len(c)!=48:
            raise ValueError(f"{m} requires 48 valid eligible calibration controls.")
        cutoff=float((c.iloc[3]+c.iloc[4])/2)
        # In a tie do not exceed the planned cap.
        if c.iloc[3]==c.iloc[4]:
            cutoff=np.nextafter(cutoff,np.inf)
        match=g[g.match.eq(True)&(g.sampled_events>=2)&(g.snr>=cutoff)]
        table.append(dict(method=m,threshold=cutoff,cal_alerts=int((c>=cutoff).sum()),cal_controls=len(c),
            matched=len(match),period_radius_d=match.period_error.quantile(.9,interpolation="higher") if len(match) else np.nan))
    return pd.DataFrame(table)

def outputs(df,root,role):
    stats=summarize_test(df)
    df.to_csv(root/(role+".csv"),index=False)
    stats.to_csv(root/(role+"-summary.csv"),index=False)
    print(stats[["method","TP","FP_control","wrong_alerts","failed_runs"]].to_string(),flush=True)
    if role=="test":
        for name in ["placement","true_depth","tic"]:
            pd.concat([summarize_test(g).assign(**{name:k}) for k,g in df.groupby(name)]).to_csv(root/(name+".csv"),index=False)
        pd.DataFrame([bootstrap(df,"Local GLS",m) for m in METHODS if m!="Local GLS"]).to_csv(root/"paired.csv",index=False)

def study(stars,col):
    root=OUT/col
    root.mkdir(exist_ok=True,parents=True)
    for role in ("calibration","test"):
        frames=[]
        for star in stars[stars.role==role].itertuples():
            print(col,role,star.tic,flush=True)
            frame=evaluate(star,col)
            frames.append(frame)
            frame.to_csv(root/f"raw-{star.tic}.csv",index=False)
        raw=pd.concat(frames,ignore_index=True)
        if role=="calibration":
            rules=fit_cutoffs(raw)
            rules.to_csv(root/"cutoffs.csv",index=False)
        outputs(score(raw,rules),root,role)

if __name__=="__main__":
    stars=pd.read_csv(OUT/"stars.csv")
    old=pd.read_csv("reports/study/stars.csv")
    assert set(old.tic).isdisjoint(stars.tic) and stars.tic.is_unique
    assert stars.role.value_counts().to_dict()=={"calibration":6,"test":6}
    files=["phase13.py","src/local_gls.py","src/detection.py","src/study.py","src/processing.py","src/model.py","src/experiments.py","reports/phase13/stars.csv"]
    (OUT/"protocol.sha256").write_text("".join(hashlib.sha256(Path(f).read_bytes()).hexdigest()+"  "+f+"\n" for f in files))
    for col in FLUXES:
        study(stars,col)
