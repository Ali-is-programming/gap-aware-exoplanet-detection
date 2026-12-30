"""The public v3.3 check. Keep period selection and shape validation separate."""
import numpy as np
from .adaptive33 import search, remove_modes, contrast
from .processing import phase,Series
from .adaptive32 import assess

def validate_at(x,p,t,d,modes=None):
    if modes is None:_,modes=remove_modes(x)
    u=x.t-np.mean(x.t)
    out=abs(phase(x.t,p,t))>.8*d
    if out.sum()<max(40,8*len(modes)):return dict(label='uncertain',status='insufficient baseline')
    residual=x
    if len(modes):
        arg=2*np.pi*u[:,None]*np.array(modes)
        X=np.column_stack([np.ones(len(u)),np.cos(arg),np.sin(arg)])
        w=np.median(x.e)/x.e
        # Fit the coefficients using out-of-event points only. Small ridge penalty
        # keeps nearly coincident harmonics from extrapolating across the mask.
        W=X[out]*w[out,None]
        y=(x.y[out]-1)*w[out]
        ridge=.005*len(y)*np.eye(X.shape[1]);ridge[0,0]=0.
        fit=np.linalg.solve(W.T@W+ridge,W.T@y)
        residual=Series(x.t,x.y-X@fit,x.e,x.step)
    raw=contrast(x,p,t,d);depth=contrast(residual,p,t,d)
    lost=1-depth/raw if raw>0 else np.nan
    a=assess(residual,p,t,d)
    aligned=[p*f for f in modes if abs(p*f-round(p*f))<.045 and round(p*f)>0]
    wave=bool(len(modes) and raw>0 and (lost>.65 or (aligned and lost>.35)))
    label='oscillation-like' if wave else ('transit-like' if depth>0 and a['score']>=5 and not a['review'] else 'uncertain')
    return dict(label=label,status=a['reason'],raw_ppm=raw,masked_ppm=depth,loss=lost,masked_score=a['score'],aligned=round(aligned[0]) if aligned else 0)

def analyze(x,lo=.55,hi=5.5,reference=True):
    a=search(x,lo,hi,reference)
    a['initial_label']=a.pop('label')
    a['initial_wave_like']=a.pop('wave_like')
    a.update(validate_at(x,a['period'],a['epoch'],a['width'],[float(f) for f in a['frequencies'].split()]))
    return a
