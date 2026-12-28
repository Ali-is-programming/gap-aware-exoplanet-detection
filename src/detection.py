import numpy as np
import logging
from .processing import events

def check(x, lo, hi):
    if not .4<=lo<hi<=30 or hi>np.ptp(x.t)/2:
        raise ValueError("Use 0.4 ≤ minimum < maximum ≤ half the retained span (up to 30 days).")
    if len(x.t)<60 or not np.all(np.isfinite(x.y)) or np.std(x.y)==0:
        raise ValueError("Need at least 60 usable, varying observations.")

def result(name,x,p,t0,duration,depth,err,snr,period_width=np.nan):
    if not np.isfinite([p,t0,duration,depth,snr]).all() or min(depth,p,duration)<=0:
        raise ValueError("No finite positive transit fit.")
    ev=events(x,p,t0,duration)
    return dict(method=name,period_d=float(p),epoch_BTJD=float(t0),duration_h=float(duration*24),
                depth_ppm=float(depth*1e6),depth_se_ppm=float(err*1e6),snr=float(snr),
                period_width_d=float(period_width),sampled_events=int((ev.points>0).sum()),
                hidden_events=int((ev.points==0).sum()))

def bls(x,lo,hi):
    from astropy.timeseries import BoxLeastSquares
    check(x,lo,hi)
    durations=np.array([.75,1,1.5,2,2.5,3,4,5])/24
    durations=durations[(durations>=1.9*x.step)&(durations<lo*.4)]
    if not len(durations):
        raise ValueError("Cadence too coarse for the duration grid.")
    n=int(np.ceil((1/lo-1/hi)*4*hi*np.ptp(x.t)/min(durations)))+1
    if n>70000 or n*len(x.t)>450_000_000:
        raise ValueError("Search too large. Narrow the period range or increase bin width.")
    periods=1/np.linspace(1/lo,1/hi,n)
    model=BoxLeastSquares(x.t,x.y,dy=x.e)
    r=model.power(periods,durations,objective="likelihood",oversample=10)
    i=int(np.nanargmax(r.power))
    fit=result("BLS",x,r.period[i],r.transit_time[i],r.duration[i],r.depth[i],r.depth_err[i],r.depth_snr[i])
    fit["grid_step_d"]=float(periods[max(i,1)]-periods[max(i,1)-1])
    return fit,r

def tls(x,lo,hi):
    from transitleastsquares import transitleastsquares
    check(x,lo,hi)
    if np.any(x.y<=0):
        raise ValueError("TLS requires positive flux.")
    r=transitleastsquares(x.t.copy(),x.y.copy(),x.e.copy(),verbose=False).power(
        use_threads=1,show_progress_bar=False,verbose=False,
        period_min=lo,period_max=hi,oversampling_factor=3)
    if not lo<=r.period<=hi:
        raise ValueError("TLS returned no valid in-range peak.")
    fit=result("TLS",x,r.period,r.T0,r.duration,1-r.depth,np.nan,r.snr,r.period_uncertainty)
    fit["SDE"]=float(r.SDE)
    return fit,r

def detect(x,lo,hi,methods):
    fits=[]; spectra={}; errors={}
    if "BLS" in methods or "Segment" in methods:
        try:
            fit,scan=bls(x,lo,hi)
            if "BLS" in methods:
                fits.append(fit)
                spectra["BLS"]=(scan.period,scan.power)
            if "Segment" in methods:
                from .model import rerank
                fit,power=rerank(x,scan)
                fits.append(fit)
                spectra["Segment"]=power
        except Exception as exc:
            logging.exception("Box search")
            for name in ("BLS","Segment"):
                if name in methods and name not in spectra:
                    errors[name]=str(exc)
    if "TLS" in methods:
        try:
            fit,scan=tls(x,lo,hi)
            fits.append(fit)
            spectra["TLS"]=(scan.periods,scan.power)
        except Exception as exc:
            logging.exception("TLS search")
            errors["TLS"]=str(exc)
    extra=[name for name in methods if name in ("Median BLS","Local WLS","Unsplit GLS","Local GLS")]
    if extra:
        try:
            from .local_gls import search_local
            more,powers,problems=search_local(x,lo,hi,extra)
            fits.extend(more)
            spectra.update(powers)
            errors.update(problems)
        except Exception as exc:
            logging.exception("Local search")
            errors.update({name:str(exc) for name in extra})
    return fits,spectra,errors
