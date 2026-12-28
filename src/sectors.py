"""Repeated single-sector searches and a local multi-sector period refinement."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .archive import load,cached
from .processing import prepare,bin_time,Series,gaps
from .detection import detect

def group_for(meta):
    group={}
    for path in cached():
        m=json.loads(path.read_text(encoding="utf8"))
        if (m["tic"],m["pipeline"],m["cadence_s"])==(meta["tic"],meta["pipeline"],meta["cadence_s"]):
            group[m["sector"]]=path
    return dict(sorted(group.items()))

def stack(files,col="PDCSAP_FLUX",strict=True,minutes=10):
    identity=set()
    rows=[]
    samples={}
    for path in files:
        df,meta=load(path)
        identity.add((meta["tic"],meta["pipeline"],meta["cadence_s"]))
        if len(identity)>1 or meta["sector"] in samples:
            raise ValueError("Select one product per sector for the same TIC, pipeline and cadence.")
        raw,audit,_=prepare(df,meta,col,strict)
        samples[meta["sector"]]=bin_time(raw,minutes)
        rows.append({**meta,**audit,**gaps(raw)[1],"bin_minutes":minutes,
                    "search_points":len(samples[meta["sector"]].t)})
    if not rows:
        raise ValueError("Select sectors to analyze.")
    return pd.DataFrame(rows).sort_values("sector"),samples

def combine(samples):
    ordered=sorted(samples.values(),key=lambda x:x.t[0])
    t,y,e=[np.concatenate([getattr(x,k) for x in ordered]) for k in ("t","y","e")]
    if np.any(np.diff(t)<=0):
        raise ValueError("Sector times overlap. Check for duplicate observations.")
    return Series(t,y,e,ordered[0].step)

def analyze(samples,lo,hi,methods,progress=None):
    results=[]
    for j,(sec,x) in enumerate(samples.items()):
        fits,_,errors=detect(x,lo,hi,methods)
        results.extend(dict(sector=sec,**f,error="") for f in fits)
        results.extend(dict(sector=sec,method=m,error=e) for m,e in errors.items())
        if progress:
            progress((j+1)/len(samples))
    return pd.DataFrame(results)

def refine(samples,center,half_width):
    x=combine(samples)
    fits,_,errors=detect(x,center-half_width,center+half_width,["BLS","Segment"])
    if errors:
        raise ValueError(str(errors))
    return pd.DataFrame(fits)

def joint_seed(results):
    b=results[results.method.eq("BLS") & results.error.fillna("").eq("")]
    if len(b)<2:
        raise ValueError("At least two independent BLS fits are needed.")
    return float(b.period_d.median())

def signature(frame):
    return list(zip(frame.sector,frame.sha256,frame.flux,frame.strict_quality,frame.bin_minutes))
