"""Blind search and wave diagnostics. The algorithm never receives an injection label."""
import numpy as np
from .spectra33 import LombScargle,BoxLeastSquares
from .processing import Series,phase
from .local_gls import prepare_proposals,local_profile
from .adaptive32 import assess,bank,decide

def mad(y):
    return max(1.e-12,1.4826*np.median(np.abs(y-np.median(y))))

def remove_modes(x):
    # Alternate half-day time blocks for a recurrence check. Estimate frequencies on the full series.
    u=x.t-np.mean(x.t)
    parity=(np.floor((x.t-x.t.min())*2).astype(int)%2)==0
    y=x.y-np.median(x.y)
    w=np.median(x.e)/x.e
    freqs=[]
    r=y.copy()
    for _ in range(6):
        a=np.clip(r,-2.75*mad(r),2.75*mad(r))
        ls=LombScargle(u,a,x.e)
        f,p=ls.autopower(minimum_frequency=.22,maximum_frequency=min(36.,.46/x.step),samples_per_peak=10)
        best=np.nanargmax(p)
        if p[best]<.032 or min(parity.sum(),(~parity).sum())<20:break
        freq=f[best]
        if any(abs(freq-v)<.65/np.ptp(u) for v in freqs):break
        b=np.column_stack([np.ones(len(u)),np.sin(2*np.pi*freq*u),np.cos(2*np.pi*freq*u)])
        def coeff(k):
            return np.linalg.lstsq(b[k]*w[k,None],a[k]*w[k],rcond=None)[0][1:]
        c,d=coeff(parity),coeff(~parity)
        if c@d<.4*np.linalg.norm(c)*np.linalg.norm(d):break
        freqs.append(freq)
        arg=2*np.pi*u[:,None]*np.array(freqs)
        X=np.column_stack([np.ones(len(u)),np.sin(arg),np.cos(arg)])
        for _ in range(3):
            wt=w*np.minimum(1.,2.5*mad(r)/np.maximum(1e-12,abs(r)))**.5
            pred=X@np.linalg.lstsq(X*wt[:,None],y*wt,rcond=None)[0]
            r=y-pred
    return Series(x.t,1+r,x.e,x.step),freqs

def contrast(x,p,t,d):
    _,rho,s=prepare_proposals(x)
    n,i,b=local_profile(x,p,t,d,rho,s)
    if not len(i):return 0.
    return float(1e6*b.sum()/i.sum())

def diagnostic(x,clean,modes,p,t,d):
    a=contrast(x,p,t,d);b=contrast(clean,p,t,d)
    loss=1-b/a if a>0 else np.nan
    aligned=[p*f for f in modes if abs(p*f-round(p*f))<.045 and round(p*f)>0]
    wave=bool(len(modes) and a>0 and (loss>.65 or (aligned and loss>.35)))
    return dict(raw_depth=a,residual_depth=b,fraction_lost=loss,wave_like=wave,
                harmonic=round(aligned[0]) if aligned else 0)

def candidates(clean,lo,hi,limit=5):
    y,_,_=prepare_proposals(clean)
    e=y.y-1
    # Limit isolated outliers in the proposal stage only.
    dy=np.clip(e,-5*mad(e),4*mad(e))
    grid=1/np.linspace(1/lo,1/hi,13500)
    b=BoxLeastSquares(y.t,dy,dy=y.e).power(grid,np.array([.75,1,1.5,2,2.5,3,4,5])/24,oversample=8)
    ix=np.flatnonzero((b.power>=np.r_[-np.inf,b.power[:-1]])&(b.power>=np.r_[b.power[1:],-np.inf]))
    peaks=[]
    for j in ix[np.argsort(-b.power[ix])]:
        p=b.period[j]
        if any(abs(p/k['p']-1)<.008 for k in peaks):continue
        peaks.append(assess(clean,p,b.transit_time[j],b.duration[j]))
        if len(peaks)>=limit:break
    return peaks

def search(x,lo=.55,hi=5.5,reference=True):
    if not (.4<=lo<hi<=12 and np.ptp(x.t)>=2*hi and x.step<=1/96):raise ValueError('Use 15-minute or finer observations spanning two periods')
    old=None
    if reference:
        peaks=bank(x,lo,hi)
        old=decide(peaks[0],peaks,blind=True)
    clean,modes=remove_modes(x)
    options=candidates(clean,lo,hi)
    def score(q):
        width=q.get('hours3',q['d']*24)/24
        return q['score']*(.68 if q['review'] else 1.)*(.45 if width/q['p']>.15 else 1.)*(.5 if q['flag'] else 1.)
    a=max(options,key=score)
    if old is None:
        # Survey mode compares the filtered proposals with the unfiltered leading box.
        first=candidates(x,lo,hi,1)[0] if modes else options[0]
        old=dict(period=first['p'],epoch=first['t'],width=first['d'])
    p,t,d=old['period'],old['epoch'],old['width']
    diag=diagnostic(x,clean,modes,p,t,d)
    base=assess(clean,p,t,d)
    raw=assess(x,p,t,d)
    # Retain an already supported dip unless another proposal provides substantially more evidence.
    switch=bool(not a['review'] and a['score']>=4.7 and score(a)>score(base)*(1.22 if not raw['review'] and not diag['wave_like'] else 1.02))
    pick=a if switch else base
    if not switch and not raw['review'] and not diag['wave_like'] and score(raw)>score(base):pick=raw
    final=diagnostic(x,clean,modes,pick['p'],pick['t'],pick['d'])
    label='oscillation-like' if final['wave_like'] else ('transit-like' if not pick['review'] and pick['score']>=5 else 'uncertain')
    return dict(previous=p,previous_t=t,previous_width=d,previous_wave=diag['wave_like'],previous_harmonic=diag['harmonic'],
                period=pick['p'],epoch=pick['t'],width=pick['d'],score=pick['score'],reason=pick['reason'],label=label,
                changed=switch,mode_count=len(modes),frequencies=' '.join(f'{i:.7f}' for i in modes),**final)
