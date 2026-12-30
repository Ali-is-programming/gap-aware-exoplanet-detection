"""Test whether groups of observed events support a factor-of-two or -three alias."""
import numpy as np
from .local_gls import prepare_proposals, local_profile
from .v33_validation import validate_at

def alias_check(x,p,t,d,lo=.55,hi=12):
    _,rho,scale=prepare_proposals(x)
    rows=[]
    def groups(q,n):
        k,i,b=local_profile(x,q,t,d,rho,scale)
        if not len(i):return []
        good=i>.2*np.median(i)
        k,i,b=k[good],i[good],b[good]
        out=[]
        for j in range(n):
            a=k%n==j
            if a.sum()<3:return []
            depths=b[a]/i[a]
            # A single very precise event must not decide the period.
            dep=depths.mean()
            err=max(np.sqrt((1/i[a]).sum())/a.sum(),depths.std(ddof=1)/np.sqrt(a.sum()),1e-12)
            out.append((dep,err,np.mean(depths>0),len(depths)))
        return np.array(out)
    if d<=0 or p<=0:raise ValueError('Positive duration and period required.')
    for fac in (1/3,.5,2.,3.):
        q=p*fac
        if not lo<=q<=hi or q>np.ptp(x.t)/2 or d>.11*min(p,q):continue
        n=round(max(fac,1/fac))
        g=groups(min(q,p),n)
        row=dict(factor=fac,trial_days=q,action='insufficient sampled cycles')
        rows.append(row)
        if not len(g):continue
        depth,err,pos,count=g.T
        z=depth/err
        row.update(counts=' / '.join(str(int(v)) for v in count),depths_ppm=' / '.join(str(round(v*1.e6)) for v in depth))
        if fac<1:
            spread=abs(depth-depth[0])/np.hypot(err,err[0])
            if z.min()>=3 and pos.min()>=.75 and max(spread)<2.8 and depth.min()>.55*depth.max():
                row.update(action='supported',pivot=0)
            else:row['action']='intervening events weak or unequal'
        else:
            j=int(z.argmax())
            other=np.arange(n)!=j
            diff=(depth[j]-depth[other])/np.hypot(err[j],err[other])
            if z[j]>=6 and pos[j]>=.8 and diff.min()>=4 and abs(z[other]).max()<2 and max(abs(depth[other]))<.25*depth[j]:
                row.update(action='supported',pivot=j)
            else:row['action']='no clear pattern of missing dips'
    supported=[r for r in rows if r['action']=='supported']
    if len(supported)!=1:
        return dict(period=p,epoch=t,action='keep' if not supported else 'review competing aliases',trials=rows)
    r=supported[0]
    return dict(period=r['trial_days'],epoch=t+r['pivot']*p,action='propose',trials=rows)

def refine(x,a,lo,hi):
    """Keep the blind search result unless an alias passes the protected wave check."""
    p,t,d=a['period'],a['epoch'],a['width']
    test=alias_check(x,p,t,d,lo,hi)
    out=dict(a,uncorrected_days=p,uncorrected_epoch=t,uncorrected_label=a['label'],correction=test['action'])
    if test['action']=='propose':
        f=[float(v) for v in str(a['frequencies']).split() if v not in ('nan','None')]
        v=validate_at(x,test['period'],test['epoch'],d,f)
        if v['label']=='transit-like' and v.get('masked_score',0)>=6:
            out.update(v)
            out.update(period=test['period'],epoch=test['epoch'],correction='shorten' if test['period']<p else 'lengthen')
        else:out['correction']='review alias after wave check'
    return out,test['trials']
