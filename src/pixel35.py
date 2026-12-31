"""Pixel localization for a fixed TESS ephemeris. Never optimize the period on a test image."""
import numpy as np

def stack_pixels(path,tic,sector,p,t,d):
    from astropy.io import fits
    from astropy.wcs import WCS
    if not (.35<=p<=15 and .025<=d<=.5 and d<=.2*p and np.isfinite(t)):
        raise ValueError("Use a 0.35 to 15 day period and a 0.6 to 12 hour duration no longer than 20% of the period.")
    with fits.open(path,memmap=True) as h:
        header=h[0].header
        if int(header['TICID'])!=int(tic) or int(header['SECTOR'])!=int(sector):
            raise ValueError("The TESS pixel file and selected observation do not match.")
        if h[1].header.get('BJDREFI')!=2457000:raise ValueError("Expected TESS time in BTJD.")
        w=WCS(h[2].header,naxis=2)
        tx,ty=w.world_to_pixel_values(header['RA_OBJ'],header['DEC_OBJ'])
        a=h[1].data
        if a['FLUX'].size>9000000:raise ValueError("Pixel array is too large for this session.")
        keep=(a['QUALITY']==0)&np.isfinite(a['TIME'])
        times=a['TIME'][keep].astype(float)
        raw=a['FLUX'][keep].astype(np.float32)
    if len(times)<100 or np.any(np.diff(times)<=0):raise ValueError('Insufficient ordered exposure times.')
    step=float(np.median(np.diff(times)))
    valid=(np.isfinite(raw).mean(0)>.98)
    if valid.sum()<16 or not np.isfinite(tx+ty):raise ValueError('Insufficient usable pixels or missing sky coordinates.')
    raw[:,~valid]=0.
    good=np.isfinite(raw).all((1,2))
    times,raw=times[good],raw[good]
    y,x=np.indices(valid.shape)
    def event_images(epoch):
        imgs=[];mids=[]
        # Symmetric local interval, clipped to remain clear of the opposite phase.
        wing=min(1.6*d,.46*p)
        for k in range(int(np.ceil((times[0]-epoch)/p)),int(np.floor((times[-1]-epoch)/p))+1):
            mid=epoch+k*p
            i,j=np.searchsorted(times,[mid-wing,mid+wing])
            u=(times[i:j]-mid)/d
            inside=abs(u)<=.5;before=u<-.6;after=u>.6
            if min(before.sum(),after.sum(),inside.sum())<max(3,.45*d/step):continue
            # Require coverage through the dip and on both sides, including at a gap boundary.
            if max(np.diff(u),default=1.)>max(.4,2.5*step/d):continue
            idx=inside|before|after
            design=np.c_[np.ones(idx.sum()),u[idx],-inside[idx].astype(float)]
            v=np.linalg.pinv(design)[2]@raw[i:j][idx].reshape(idx.sum(),-1)
            loss=v.reshape(valid.shape)
            loss=loss-np.median(loss[valid])
            imgs.append(np.where(valid,loss,0.))
            mids.append(mid)
        return np.asarray(imgs),np.asarray(mids)
    signal,mid=event_images(t)
    if len(signal)<3:raise ValueError("Fewer than three well-covered events in this pixel file. The source remains unresolved.")
    controls=[]
    for phase in np.arange(1,32)/32:
        if min(phase,1-phase)*p<2.15*d:continue
        alt,_=event_images(t+p*phase)
        if len(alt)>=max(3,len(signal)//2):controls.append(alt.mean(0))
    if not controls:raise ValueError('No usable shifted comparisons. The source remains unresolved.')
    return dict(events=signal,mids=mid,controls=np.asarray(controls),baseline=np.median(raw,axis=0),valid=valid,
                target=np.array([tx,ty],float),matrix=w.pixel_scale_matrix*3600)

def localize(arr):
    events=arr['events'];n=len(events);avg=events.mean(0)
    good=arr['valid'].astype(bool)
    ny,nx=good.shape
    y,x=np.indices(good.shape)
    tx,ty=arr['target']
    if not(0<=tx<nx and 0<=ty<ny):raise ValueError('Target is outside the image.')
    # Compare three circular templates. A centroid is a diagnostic, not an identified host.
    gy,gx=np.mgrid[0:ny-.99:.25,0:nx-.99:.25].reshape(2,-1)
    keep=good[np.rint(gy).astype(int),np.rint(gx).astype(int)]
    gy=gy[keep];gx=gx[keep]
    if len(gx)*good.sum()>4000000:raise ValueError('Cutout too large for the template scan.')
    dist=(gx[:,None]-x[good])**2+(gy[:,None]-y[good])**2
    def fit(width):
        bank=np.exp(-.5*dist/width**2)
        bank-=bank.mean(1,keepdims=True)
        bank/=np.maximum(1e-10,np.linalg.norm(bank,axis=1,keepdims=True))
        scores=events[:,good]@bank.T
        i=int(scores.mean(0).argmax())
        return i,scores,bank
    i,scores,bank=fit(.8)
    peak=float(scores[:,i].mean())
    cx,cy=gx[i],gy[i]
    control=(arr['controls'][:,good]@bank.T).max(1)
    stronger=int(sum(control>=peak))
    rng=np.random.default_rng(3501)
    weights=rng.multinomial(n,np.full(n,1/n),size=300)/n
    loc=(weights@scores).argmax(1)
    offset=np.hypot(gx-tx,gy-ty)
    lo,hi=np.quantile(offset[loc],[.1,.9])
    spread=np.quantile(np.hypot(gx[loc]-cx,gy[loc]-cy),.9)
    deviation=max(np.hypot(gx[j]-cx,gy[j]-cy) for j in (fit(w)[0] for w in [.6,1.05]))
    # Motion along a tangent plane, in arcseconds.
    east,north=arr['matrix']@np.array([cx-tx,cy-ty])
    edge=min(cx,cy,nx-1-cx,ny-1-cy)<.75
    pos=int(sum(scores[:,i]>0))
    level=peak/max(1e-8,scores[:,i].std(ddof=1)/np.sqrt(n))
    reliable=(not edge and n>=4 and pos>=.75*n and level>=4 and deviation<=.75 and spread<=1.0
              and len(control)>=10 and stronger<=.1*len(control))
    verdict='Unresolved'
    if reliable and offset[i]>=1. and lo>=.75:verdict='Off-target warning'
    elif reliable and offset[i]<=.65 and hi<=.85:verdict='Near target'
    elif edge:verdict='Edge of cutout'
    def aperture(xc,yc):
        k=(np.hypot(x-xc,y-yc)<1.4)&good
        return events[:,k].sum(1)
    result=dict(verdict=verdict,events=n,positive=pos,offset_px=float(offset[i]),east=float(east),north=float(north),
                offset_arcsec=float(np.hypot(east,north)),lo_px=float(lo),hi_px=float(hi),scatter_px=float(spread),
                template_shift=float(deviation),peak_score=float(level),stronger=stronger,controls=len(control),
                target_x=float(tx),target_y=float(ty),loss_x=float(cx),loss_y=float(cy))
    return result,dict(midpoint_BTJD=arr['mids'],target_loss=aperture(tx,ty),peak_loss=aperture(cx,cy))


def scan_neighbor(path,tic,sector):
    """Independent in-sample screen. Search one off-axis aperture for a deep repeating eclipse."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import median_filter
    from .processing import Series,bin_time
    from .adaptive34 import prepare_proposals,BoxLeastSquares,check
    with fits.open(path,memmap=True) as h:
        header=h[0].header
        if int(header["TICID"])!=tic or int(header["SECTOR"])!=sector:raise ValueError("Wrong pixel file.")
        a=h[1].data
        if a["FLUX"].size>9000000:raise ValueError("Too many pixels.")
        tx,ty=WCS(h[2].header,naxis=2).world_to_pixel_values(header['RA_OBJ'],header['DEC_OBJ'])
        ok=(a['QUALITY']==0)&np.isfinite(a['TIME'])
        t=a['TIME'][ok].astype(float)
        cube=a['FLUX'][ok].astype(np.float32)
        y,x=np.indices(cube.shape[1:])
        outside=(np.hypot(x-tx,y-ty)>=2)&np.isfinite(cube).all(0)
        if not outside.any() or len(t)<1000:return None
        flat=cube[:,outside]
        # Rank observed ten-minute bins by the lower tail relative to short-term noise.
        _,idx,counts=np.unique(np.floor((t-t[0])*144),return_index=True,return_counts=True)
        binned=(np.add.reduceat(flat,idx,axis=0)/counts[:,None])[counts>=4]
        if len(binned)<150:return None
        diff=binned-median_filter(binned,size=(81,1))
        noise=np.median(abs(np.diff(binned,axis=0)),axis=0)
        j=np.argmax(-np.quantile(diff,.01,axis=0)/np.maximum(noise,1e-6))
        cx,cy=x[outside][j],y[outside][j]
        mask=(np.hypot(x-cx,y-cy)<1.4)&np.isfinite(cube).all(0)
        f=cube[:,mask].sum(1)
        err=np.sqrt((a['FLUX_ERR'][ok][:,mask]**2).sum(1))
    valid=np.isfinite(f+err)&(err>0)
    if valid.sum()<1000:return None
    med=np.median(f[valid])
    if med<=0:return None
    series=bin_time(Series(t[valid],f[valid]/med,err[valid]/med,120/86400),10)
    s=prepare_proposals(series)[0]
    limit=min(10.,np.ptp(s.t)/3)
    if limit<.5:return None
    periods=1/np.linspace(1/limit,1/.4,12000)
    trial=BoxLeastSquares(s.t,s.y,s.e).power(periods,np.array([1,1.5,2.5,3.5,5])/24,oversample=6)
    k=int(np.argmax(trial.power))
    p,t0,d=map(float,(trial.period[k],trial.transit_time[k],trial.duration[k]))
    if d>.2*p:return None
    ev=check(series,p,t0,d)
    if not (ev['events']>=4 and ev['score']>=7 and ev['verdict']!='inconclusive'):return None
    m,_=localize(stack_pixels(path,tic,sector,p,t0,d))
    if m['verdict']!='Off-target warning' or np.hypot(m['loss_x']-cx,m['loss_y']-cy)>1.5:return None
    return dict(period=p,epoch=t0,duration=d,offset_arcsec=m['offset_arcsec'],events=m['events'],depth_ppm=ev['depth_ppm'])
