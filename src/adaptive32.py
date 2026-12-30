"""Review a proposed period against competing peaks, retaining the input separately."""
import numpy as np
from .adaptive31 import inspect_period
from .processing import phase
from .local_gls import prepare_proposals
from .detection import bls

def assess(x,p,t,d):
    g=inspect_period(x,p,t,d)
    cv=g.get("cv",0.)
    # Cap the impact of high information when the individual events disagree.
    score=min(np.sqrt(max(cv,0)),max(g["repeat_z"],0)*1.5)
    return dict(p=float(p),t=float(t),d=float(d),score=score,**g)

def bank(x,lo=.55,hi=5.5,count=10):
    clean,_,_=prepare_proposals(x)
    _,r=bls(clean,lo,hi)
    powers=np.nan_to_num(r.power,nan=-np.inf)
    ix=np.flatnonzero((powers>=np.r_[-np.inf,powers[:-1]]) & (powers>=np.r_[powers[1:],-np.inf]))
    peaks=[]
    for i in ix[np.argsort(-powers[ix],kind='stable')]:
        p=r.period[i]
        if any(abs(p/a["p"]-1)<.008 for a in peaks):continue
        peaks.append(assess(x,p,r.transit_time[i],r.duration[i]))
        if len(peaks)>=count:break
    if not peaks:raise ValueError("No peaks in the selected range")
    return peaks

def decide(original,peaks,blind=False):
    p,t,d=[original[k] for k in ("p","t","d")]
    options=[]
    for a in peaks:
        if a["review"] or a["score"]<5 or a["windows"]<5:continue
        ratio=a["p"]/p
        if abs(ratio-1)<.008:continue
        mode=min((.5,1,2,1/3,3),key=lambda v:abs(ratio/v-1))
        near=abs(ratio/mode-1)<(.07 if mode==1 else .018)
        # For harmonics, the trains must intersect near the proposed event.
        shared=abs(phase(t,a["p"]/mode if mode>1 else a["p"],a['t']))<=.65*max(d,a['d'])
        related=near and shared
        if not original["review"]:continue
        if related:
            if a["score"]<max(5,original["score"]*1.08):continue
            label={1:'refine',.5:'halve',2:'double',1/3:'third',3:'triple'}[mode]
        else:
            # A separate peak is an alternative search result, never an automatic alias fix.
            label='alternative'
        options.append((a['score'],label,a))
    choices=sorted(options,key=lambda q:q[0],reverse=True)
    choice=original
    action='review' if original['review'] else 'keep'
    if choices:
        top,label,a=choices[0]
        if label!='alternative' and (len(choices)==1 or top>=1.15*choices[1][0]):
            action=label
            choice=a
        elif blind and label=='alternative' and top>=5.5 and top>=original['score'] and (len(choices)==1 or top>=1.15*choices[1][0]):
            action='select other peak'
            choice=a
    return dict(input_p=p,input_t=t,input_score=original['score'],warning=original['reason'],
                action=action,period=choice['p'],epoch=choice['t'],width=choice['d'],
                changed=choice is not original,alternative=choices[0][2]['p'] if choices else np.nan)

def correct(x,proposal=None,lo=.55,hi=5.5):
    peaks=bank(x,lo,hi)
    return decide(peaks[0] if proposal is None else assess(x,*proposal),peaks,blind=proposal is None)
