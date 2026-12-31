"""Weak-dip screen. The training API never accepts a test series."""
import numpy as np
from .processing import Series,bin_time
from .local_gls import prepare_proposals
from .adaptive34 import check
from .spectra33 import BoxLeastSquares

def prepare(x):
    x=bin_time(x,10)
    if (len(x.t)<250 or np.ptp(x.t)<8 or x.step>15/1440+1.e-7 or
        not np.isfinite(x.t+x.y+x.e).all() or np.any(x.e<=0) or np.any(np.diff(x.t)<=0)):
        raise ValueError("Use ordered data at 15 minutes or faster, with at least 250 usable samples over 8 days.")
    a,rho,scale=prepare_proposals(x)
    e=a.e*scale*np.sqrt((1+rho)/(1-rho))
    # Downweight individual outliers in proposal generation only.
    z=(a.y-1)/e
    y=np.clip(z,-6,4)*e
    y-=np.average(y,weights=e**-2)
    return x,Series(a.t,y,e,a.step)

def score(rows):
    z=np.array([r['score'] if r['events']>=2 and np.isfinite(r['score']) else 0 for r in rows])
    z=np.clip(z,-8,12)
    return float(z.sum()/np.sqrt(len(z))),int(sum(z>=2))

def diagnostic(x,p,t,d):
    r=check(x,p,t,d)
    return {k:(float(v) if isinstance(v,np.floating) else v) for k,v in r.items()}

def search(train,lo=.4,hi=10.,seed=None):
    if not 1<=len(train)<=4 or not .4<=lo<hi<=10:raise ValueError("Choose 1 to 4 sectors and a period range within 0.4 to 10 days.")
    data=[prepare(x) for x in train.values()]
    raw,clean=zip(*data)
    span=max(np.ptp(x.t) for x in raw)
    total=max(x.t[-1] for x in raw)-min(x.t[0] for x in raw)
    times,y,err=[np.concatenate([getattr(x,k) for x in clean]) for k in ('t','y','e')]
    order=np.argsort(times)
    if np.any(np.diff(times[order])<=0):raise ValueError("Overlapping exposure times. Choose separate sectors.")
    full=BoxLeastSquares(times[order],y[order],dy=err[order])
    widths=np.array([1.,1.5,2.25,3.25])/24
    if seed is None:
        freq=np.linspace(1/hi,1/lo,max(300,int(np.ceil((1/lo-1/hi)*span*100))))
        powers=[]
        for x in clean:
            a=BoxLeastSquares(x.t,x.y,dy=x.e).power(1/freq,widths,oversample=6)
            powers.append(np.sqrt(2*np.maximum(np.nan_to_num(a.power),0.)))
        # Keep consensus and individual peaks. Sector phases are free only at this step.
        profiles=[np.sum(np.minimum(powers,15),axis=0)]+powers
        anchors=[]
        for q,z in enumerate(profiles):
            count=0
            for j in np.argsort(z)[::-1]:
                if all(abs(freq[j]-f)>.25/span for f in anchors):
                    anchors.append(freq[j]);count+=1
                    if count>=(6 if q==0 else 2):break
        first=float(1/freq[np.argmax(powers[0])])
    else:
        first=float(seed)
        if not lo<=first<=hi:raise ValueError("Starting period is outside the search range.")
        anchors=[1/first]
    trials=[]
    for f in anchors:
        width=.003*f if seed is not None else .12*f/span
        left=max(1/hi,f-width);right=min(1/lo,f+width)
        size=int(np.clip(np.ceil((right-left)*total*75/f),51,1101))
        grid=1/np.unique(np.r_[np.linspace(left,right,size),f])
        result=full.power(grid,widths,oversample=8)
        count=0
        for j in np.argsort(np.nan_to_num(result.power))[::-1]:
            p,t,d=map(float,(grid[j],result.transit_time[j],result.duration[j]))
            if d>.2*p or any(abs(p-h['period'])*total/p<.7*d for h in trials):continue
            rows=[diagnostic(x,p,t,d) for x in raw]
            z,n=score(rows)
            trials.append(dict(period=p,epoch=t,width=d,joint=z,support=n,rows=rows,first=first))
            count+=1
            if count>=(6 if seed is not None else 2):break
    if not trials:raise ValueError("No usable narrow dip in this range.")
    trials.sort(key=lambda v:v['joint'],reverse=True)
    model=trials[0]
    model['runner']=trials[1]['period'] if len(trials)>1 else None
    model['margin']=model['joint']-trials[1]['joint'] if len(trials)>1 else None
    return model

def assess(m,test=None):
    rows=m['rows']
    out=None if test is None else diagnostic(prepare(test)[0],m['period'],m['epoch'],m['width'])
    combined=rows+([] if out is None else [out])
    if any(r['verdict'] in ('alternating depths','midway dip') for r in combined):label='Eclipse check'
    elif len(rows)<2 or m['support']<2 or m['joint']<5:label='Weak training support'
    elif out is None:label='Needs another sector'
    elif out['verdict']!='repeated dip':label='Prediction inconclusive'
    elif m['margin'] is not None and m['margin']<.5:label='Competing periods'
    elif not .4<=out['depth_ppm']/max(1.,np.median([r['depth_ppm'] for r in rows]))<=2.5:label='Depth mismatch'
    else:label='Review repeat'
    return label,out

def wave_check(data,m):
    """Fit stellar waves outside predicted dips after freezing the schedule."""
    from .adaptive33 import remove_modes
    from .v33_validation import validate_at
    p,t,d=m['period'],m['epoch'],m['width']
    results=[]
    for sector,x in data.items():
        x=bin_time(x,10)
        _,modes=remove_modes(x)
        v=validate_at(x,p,t,d,modes=modes)
        results.append(dict(sector=sector,wave=v['label'],dominant_days=1/float(modes[0]) if modes else np.nan,
                            before_ppm=v.get('raw_ppm',np.nan),after_ppm=v.get('masked_ppm',np.nan)))
    return results
