"""Look for a matching Gaia DR3 eclipsing binary in the surrounding TESS field."""
import io
import requests
import numpy as np
import pandas as pd

def lookup(ra,dec):
    from astropy.coordinates import SkyCoord
    ra,dec=float(ra),float(dec)
    if not (0<=ra<360 and -90<=dec<=90):raise ValueError('Invalid sky coordinates')
    sql=f"""SELECT TOP 300 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.phot_variable_flag,g.ruwe,e.frequency,e.model_type
    FROM gaiadr3.gaia_source AS g LEFT OUTER JOIN gaiadr3.vari_eclipsing_binary AS e ON g.source_id=e.source_id
    WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{dec},0.04166667))
    AND g.phot_g_mean_mag < 19.5 ORDER BY g.phot_g_mean_mag"""
    for host in ('https://gea.esac.esa.int/tap-server/tap/sync','https://gaia.aip.de/tap/sync'):
        try:
            r=requests.get(host,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),timeout=(5,18))
            r.raise_for_status()
            t=pd.read_csv(io.BytesIO(r.content),dtype=str)
            t.columns=[str(k).lower() for k in t]
            if 'frequency' not in t or t.empty:continue
            t['sep']=SkyCoord(ra,dec,unit='deg').separation(SkyCoord(t.ra.astype(float),t.dec.astype(float),unit='deg')).arcsec
            t['days']=1/pd.to_numeric(t.frequency,errors='coerce')
            return t
        except (requests.RequestException,ValueError,KeyError):continue
    raise ValueError("Gaia is unavailable or returned no valid field. Binary risk is unknown.")

def compare(t,period):
    z=t[np.isfinite(t.days)&(t.days>0)].copy()
    z['source_id']=z.source_id.astype(str)
    ratios=np.array([1.,.5,2.,1/3,3.])
    diff=abs(z.days.to_numpy()[:,None]/(period*ratios)-1)
    z['binary / signal']=ratios[diff.argmin(axis=1)]
    z['difference %']=100*diff.min(axis=1)
    z['match']=z['difference %']<=.5
    return z[['source_id','sep','days','binary / signal','difference %','match']].sort_values('difference %').rename(columns={'sep':'arcsec','days':'binary days'})
