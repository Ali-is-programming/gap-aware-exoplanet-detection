"""Fit a local period and reference epoch from training visits alone."""
import numpy as np
from . import weak36 as base
from .processing import bin_time

def _surface(train,m):
    p,t,d=m['period'],m['epoch'],m['width']
    events=[]
    for sector,x in train.items():
        raw,clean=base.prepare(x)
        for k in range(int(np.ceil((x.t[0]-t)/p)),int(np.floor((x.t[-1]-t)/p))+1):
            center=t+k*p
            wing=min(2*d,.46*p)
            i,j=np.searchsorted(x.t,[center-wing,center+wing])
            u=(x.t[i:j]-center)/d
            if min(sum(u<-.82),sum(u>.82),sum(abs(u)<.5))<max(2,.4*d/x.step):continue
            if max(np.diff(u),default=1.)>max(.35,2.5*x.step/d):continue
            e=clean.e[i:j]
            y=raw.y[i:j]-1
            # Remove the local constant and slope from both data and template.
            Q=np.linalg.qr(np.column_stack((1/e,u/e)),mode='reduced')[0]
            y=y/e
            y=y-Q@(Q.T@y)
            y=np.clip(y,-8,6)
            events.append((k,u,e,y,Q,x.step/d,sector))
    if len(events)<4 or len({r[-1] for r in events})<2:return
    ks=np.array([r[0] for r in events])
    a,b=ks.min(),ks.max()
    if b<=a:return
    # A shift at either end defines a unique linear ephemeris, without filling gaps.
    axis=np.linspace(-.38,.38,61)
    l,r=np.meshgrid(axis,axis)
    likelihood=[]
    for ratio in (1.,.83,1.17):
        num=np.zeros_like(l);info=num.copy()
        for k,u,e,y,Q,step,sec in events:
            h=np.clip((ratio/2+step/2-np.abs(u[:,None]-axis))/step,0.,1.)/e[:,None]
            h-=Q@(Q.T@h)
            at=l+(r-l)*((k-a)/(b-a))
            num+=np.interp(at,axis,-y@h)
            info+=np.interp(at,axis,(h*h).sum(0))
        likelihood.append(.5*np.maximum(num,0)**2/np.maximum(info,1.e-10))
    ll=np.stack(likelihood)
    weight=np.exp(ll-ll.max()).sum(0)
    weight/=weight.sum()
    shifts=np.array([l.ravel(),r.ravel()])*d
    mean=shifts@weight.ravel()
    mat=shifts-mean[:,None]
    cov=(mat*weight.ravel())@mat.T
    # Do not report precision below the shift grid resolution.
    cov+=np.eye(2)*(d*(axis[1]-axis[0]))**2/12
    return a,b,mean,cov,len(events),float(weight[[0,-1]].sum()+weight[:,[0,-1]].sum())

def refine(train,seed):
    """A conservative update within the chosen cycle count. No test data allowed."""
    train={s:bin_time(x,10) for s,x in train.items()}
    m=dict(seed)
    m.update(start_period=seed['period'],start_epoch=seed['epoch'],action='Insufficient timing coverage',timed=0,
             baseline=max(x.t[-1] for x in train.values())-min(x.t[0] for x in train.values()),
             last=max(x.t[-1] for x in train.values()),cov=None)
    v=_surface(train,m)
    if v is None:return m
    a,b,mean,cov,n,edge=v
    p=seed['period']+(mean[1]-mean[0])/(b-a)
    t=seed['epoch']+mean[0]-a*(p-seed['period'])
    m.update(timed=n,edge=edge)
    if edge>.35 or not .4<=p<=10 or m['width']>=.25*p:
        m['action']='Boundary solution, seed retained'
        return m
    rows=[base.diagnostic(x,p,t,m['width']) for x in train.values()]
    z,support=base.score(rows)
    if z<.75*seed['joint'] or support<max(1,seed['support']-1):
        m['action']='Unstable adjustment, seed retained'
        return m
    m.update(period=float(p),epoch=float(t),joint=z,support=support,rows=rows,
             cov=cov.tolist(),k0=int(a),k1=int(b),action='Timing refined',
             period_error_s=86400*float(np.sqrt(np.array([-1,1])@cov@np.array([-1,1]))/(b-a)))
    return m

def forecast(m,at):
    p,t=m['period'],m['epoch']
    n=int(np.ceil((at-t)/p))
    midpoint=t+n*p
    spread=None
    if m['cov'] is not None:
        f=(n-m['k0'])/(m['k1']-m['k0'])
        w=np.array([1-f,f])
        spread=float(np.sqrt(w@np.asarray(m['cov'])@w))*1440
    risk=[]
    if spread is None:risk.append('unconstrained timing')
    elif spread>720*m['width']:risk.append('spread exceeds half duration')
    if m['margin'] is not None and m['margin']<.5:risk.append('competing periods')
    if m['support']<2 or m['joint']<5:risk.append('weak support')
    if at-m['last']>m['baseline']:risk.append('long extrapolation')
    return dict(midpoint=float(midpoint),cycle=n,spread_min=spread,
                drift_min=float((midpoint-m['start_epoch']-n*m['start_period'])*1440),
                caution=', '.join(risk) or 'conditional on selected cycle count')

def plan(sectors,start,hold):
    """Choose a long time baseline using visit numbers alone, never test flux."""
    choices=sorted(set(sectors)-{start,hold})
    if hold is not None:choices=[s for s in choices if s<hold]
    if not choices:return []
    picks=list(dict.fromkeys([choices[-1],choices[0]]))
    if len(choices)>2:
        picks.append(max((s for s in choices if s not in picks),key=lambda s:min(abs(s-q) for q in picks+[start])))
    return sorted(picks)

def fit(train,seed=None):
    initial=base.search(train,seed=seed)
    m=refine(train,initial)
    # Extrapolating far beyond the measured baseline magnifies shifts in a weak local fit.
    # Keep the original shared clock if a one-year projection is uninformative.
    if m['cov'] is not None:
        spread=forecast(m,m['last']+365.25)['spread_min']
        if spread>720*m['width']:
            m.update(initial)
            m['action']='Broad annual forecast, original clock retained'
    return m

def resolve_live(train,seed=None):
    """Additional live diagnostic for exact score saturation in very deep signals."""
    m=fit(train,seed)
    m['alias_note']=''
    if seed is not None or not m['runner'] or m['margin']!=0:return m
    ratio=m['start_period']/m['runner']
    n=round(ratio)
    if n<2 or n>12 or abs(ratio-n)>.002*n or m['joint']<11.9*np.sqrt(len(train)):return m
    # A shortened period must also predict repeated dips at each additional phase.
    p=m['period']/n
    if p<.4 or m['width']>.2*p:return m
    rows=[base.diagnostic(x,p,m['epoch'],m['width']) for x in train.values()]
    if any(r['verdict']!='repeated dip' for r in rows):return m
    for candidate,prior in zip(rows,m['rows']):
        if prior['depth_ppm']<=0 or not .65<=candidate['depth_ppm']/prior['depth_ppm']<=1.5:return m
        if candidate['events']<max(4,1.5*prior['events']):return m
    alt=dict(period=p,epoch=m['epoch'],width=m['width'],runner=m['start_period'],margin=0.,rows=rows)
    alt['joint'],alt['support']=base.score(rows)
    v=refine(train,alt)
    if any(r['verdict']!='repeated dip' for r in v['rows']):return m
    if v['cov'] is not None and forecast(v,v['last']+365.25)['spread_min']>720*v['width']:
        v.update(alt)
        v['action']='Broad annual forecast, original clock retained'
    v['alias_note']=f"The capped scores tied. The shorter schedule divides the original period by {n} and covers more repeated events with similar depths in every fit sector. The longer period is still shown for comparison."
    return v
