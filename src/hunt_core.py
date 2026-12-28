import numpy as np,pandas as pd
from astropy.timeseries import BoxLeastSquares
from .processing import prepare,bin_time
from .local_gls import prepare_proposals
def measure(x,p,t,d,offset=0):
    t+=offset*p
    rows=[]
    for n in range(int(np.floor((x.t[0]-t)/p)),int(np.ceil((x.t[-1]-t)/p))+1):
        v=x.t-(t+n*p)
        a,b,c=abs(v)<d/2,(v>=-1.5*d)&(v<-d/2),(v>d/2)&(v<=1.5*d)
        if min(a.sum(),b.sum(),c.sum())>=max(2,.5*d/x.step):
            def avg(m):return np.average(x.y[m],weights=x.e[m]**-2)
            rows.append((n,t+n*p,1e6*(avg(b|c)-avg(a))))
    return pd.DataFrame(rows,columns=['orbit','midpoint','depth'])
def peaks(y,lo=.7,hi=10):
    periods=1/np.linspace(1/lo,1/hi,11000)
    z=BoxLeastSquares(y.t,y.y,dy=y.e).power(periods,np.array([.75,1,1.5,2,2.5,3,4,5])/24,oversample=8)
    k=np.argmax(z.power)
    return z.period[k],z.transit_time[k],z.duration[k],z.depth[k]*1e6,z.depth_snr[k]
def assess_peak(x,p,t,d):
    a=measure(x,p,t,d);b=measure(x,p,t,d,.5)
    z=a.depth.to_numpy(float)
    odd=a.query('orbit%2==1').depth;even=a.query('orbit%2==0').depth
    dep=a.depth.mean();half=b.depth.mean()
    se=a.depth.sem();err=np.hypot(odd.sem(),even.sem())
    return dict(events=len(z),positive=int((z>0).sum()),ppm=dep,sem=se,odd=odd.mean(),even=even.mean(),
       odd_even_z=abs(odd.mean()-even.mean())/err if err>0 else np.nan,half=half,half_sem=b.depth.sem(),
       half_events=len(b),weakest_mean=(sum(z)-max(z))/(len(z)-1) if len(z)>1 else np.nan)
def flags(q):
    a=[]
    if q['adj_snr']<9:a.append('low contrast')
    if q['events']<5 or q['half_events']<3:a.append('few windows')
    if q['positive']<.8*q['events'] or not q['weakest_mean']>0:a.append('inconsistent events')
    if not q['ppm']>max(0,3*q['sem']):a.append('variable depth')
    if not q['odd_even_z']<3:a.append('odd/even unresolved')
    if (q['half']>.3*q['ppm'] and q['half']>2*q['half_sem']):a.append('half-cycle dip')
    if not 75<q['ppm']<20000 or 24*q['duration']>.11*24*q['period']:a.append('depth or duration')
    if q['nearby']:a.append('period match nearby')
    return ', '.join(a) or 'review'
