"""Exploratory diagnostics for the local profile, no use of injected truth."""
import numpy as np
from .processing import phase
def warning(x,p,t,width,edge):
    u=phase(x.t,p,t)
    h=np.clip((width/2-abs(u))/max(edge*width,x.step),0,1)
    # Fit an intercept per cycle fragment and compare the residual sum of squares of a dip vs a smooth wave.
    cycle=np.rint((x.t-t)/p)
    g=np.r_[0,np.cumsum((np.diff(cycle)!=0)|(np.diff(x.t)>x.step+1/24))]
    w=x.e**-2
    total=np.bincount(g,weights=w)
    def center(v):
        return np.sqrt(w)*(v-(np.bincount(g,weights=v*w)/total)[g])
    y=center(1-x.y)
    def improvement(cols):
        mat=np.column_stack([center(v) for v in cols])
        pred=mat@np.linalg.lstsq(mat,y,rcond=None)[0]
        return pred@pred
    wave=improvement([np.sin(2*np.pi*u/p),np.cos(2*np.pi*u/p)])
    dip=improvement([h])
    return dict(wave_ratio=wave/max(dip,1e-20),flag=bool(wave>=dip))

