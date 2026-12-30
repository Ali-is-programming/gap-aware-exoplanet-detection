"""Minimal periodograms for the research workflow when Astropy time series cannot import."""
import numpy as np
from types import SimpleNamespace

try:
    from astropy.timeseries import BoxLeastSquares,LombScargle
    backend="astropy"
except (ImportError,OSError):
    backend="numpy-scipy"

class SineSearch:
    def __init__(self,t,y,dy=None):
        self.t=np.asarray(t,float)
        self.y=np.asarray(y,float)
        self.w=np.ones(len(y)) if dy is None else np.asarray(dy,float)**-2
    def autopower(self,minimum_frequency,maximum_frequency,samples_per_peak=5):
        from scipy.signal import lombscargle
        df=1/(np.ptp(self.t)*samples_per_peak)
        f=minimum_frequency+df*np.arange(1+round((maximum_frequency-minimum_frequency)/df))
        p=np.zeros_like(f)
        for start in range(0,len(f),160):
            k=slice(start,start+160)
            p[k]=lombscargle(self.t,self.y,2*np.pi*f[k],weights=self.w,normalize=True,floating_mean=True)
        return f,p

class BoxSearch:
    def __init__(self,t,y,dy=None):
        self.t=np.asarray(t,float)
        self.w=np.ones(len(y)) if dy is None else np.asarray(dy,float)**-2
        self.y=np.asarray(y,float)-np.average(y,weights=self.w)
    def power(self,period,duration,oversample=10,objective='likelihood'):
        if objective!='likelihood':raise ValueError("Only likelihood is supported")
        p=np.atleast_1d(period).astype(float)
        ds=np.atleast_1d(duration).astype(float)
        if min(ds)<=0 or max(ds)>=min(p) or oversample<1: raise ValueError('Invalid duration or cadence')
        step=min(ds)/oversample
        widths=np.unique(np.rint(ds/step).astype(int))
        total=self.w.sum()
        t0=self.t.min()
        elapsed=self.t-t0
        out=np.zeros((len(p),5))
        for start in range(0,len(p),64):
            h=p[start:start+64]
            n=np.ceil(h/step).astype(int)
            dim=n.max()+1
            grid=np.arange(dim+widths.max())[None,:]%n[:,None]
            bins=((elapsed[None,:]%h[:,None])/step).astype(int)
            ii=(bins+dim*np.arange(len(n))[:,None]).ravel()
            def sums(a):
                mat=np.bincount(ii,np.tile(a,len(n)),minlength=dim*len(n)).reshape(len(n),dim)
                return np.pad(np.take_along_axis(mat,grid,axis=1).cumsum(1),((0,0),(1,0)))
            w=sums(self.w);b=sums(self.w*self.y)
            best=np.zeros((len(n),5))
            valid=np.arange(dim)[None,:]<n[:,None]
            idx=np.arange(len(n))
            for width in widths:
                v=w[:,width:width+dim]-w[:,:dim]
                y=b[:,width:width+dim]-b[:,:dim]
                keep=valid&(v>1.e-9*total)&(v<.999999999*total)&(y<0)
                var=np.zeros_like(v)
                np.divide(total,v*(total-v),where=keep,out=var)
                dep=-y*var
                val=.5*dep*dep*v
                i=val.argmax(1)
                k=val[idx,i]>best[:,0]
                best[k]=np.column_stack((val[idx,i],t0+((i+width/2)*step)%h,np.full(len(h),width*step),dep[idx,i],np.sqrt(var[idx,i])))[k]
            out[start:start+len(n)]=best
        power,time,width,depth,err=out.T
        return SimpleNamespace(period=p,power=power,transit_time=time,duration=width,depth=depth,depth_err=err,depth_snr=depth/np.where(err>0,err,np.inf))
if backend=='numpy-scipy':
    LombScargle=SineSearch
    BoxLeastSquares=BoxSearch
