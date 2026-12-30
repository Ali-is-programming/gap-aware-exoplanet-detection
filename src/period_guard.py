"""Experimental v3.1 period checks. Review flags, never a planet classifier."""
import numpy as np
from .local_gls import local_profile,prepare_proposals
from .profile_warning import warning

def guard(x,p,t,d,edge=0.):
    if not (np.isfinite(p+t+d+edge) and p>0 and 0<d<p and 0<=edge<=.5):
        raise ValueError("invalid ephemeris or shape")
    wave=warning(x,p,t,d,edge)
    _,rho,scale=prepare_proposals(x)
    width=d*(1-edge)
    def sample(offset):
        n,i,b=local_profile(x,p,t+p*offset,width,rho,scale)
        if len(i):
            k=i>=.1*i.max()
            n,i,b=n[k],i[k],b[k]
        return n,i,b
    def stat(i,b):
        if len(i)<2:return np.nan,np.inf,0.
        depth=b.sum()/i.sum()
        # Inflate nominal error by excess scatter among event depths
        scatter=np.sum((b-depth*i)**2/i)/(len(i)-1)
        err=np.sqrt(max(scatter,1)/i.sum())
        return depth,err,depth/err
    n,i,b=sample(0)
    main,err,z=stat(i,b)
    odd=n%2==1
    a,sa,za=stat(i[odd],b[odd])
    c,sc,zc=stat(i[~odd],b[~odd])
    contrast=abs(a-c)/np.hypot(sa,sc)
    m,j,h=sample(.5)
    mid,sm,zm=stat(j,h)
    reasons=[]
    if len(n)<5 or min(sum(odd),sum(~odd))<2 or len(m)<2:reasons.append("limited coverage")
    if contrast>=3 or (min(za,zc)<1 and max(za,zc)>=4):reasons.append("check 2P")
    if zm>=3 and mid>.35*max(0.,main):reasons.append("check P/2 or secondary")
    if z<4 or min(za,zc)<1.5:reasons.append("weak repetition")
    if width/p>.12:reasons.append("broad dip")
    if wave['flag']:reasons.append("wave")
    return dict(**wave,review=bool(reasons),reason=" | ".join(reasons) or "no warning",
                primary_ppm=1e6*main,repeat_z=z,odd_z=za,even_z=zc,parity_z=contrast,
                mid_ppm=1e6*mid,mid_z=zm,windows=len(n),mid_windows=len(m))
