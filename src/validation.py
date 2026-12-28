import re, html
from io import StringIO
import pandas as pd
import requests
from .archive import now
from .workspace import workspace,reference
TAP="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"

def catalog(tic,refresh=False):
    tic=int(tic)
    path=workspace()/f"NASA-{tic}.csv" if refresh else reference(tic)
    if path.exists() and not refresh:
        return pd.read_csv(path)
    rows=[]
    for table,where in [("ps",f"tic_id='TIC {tic}' and default_flag=1"),("toi",f"tid={tic}")]:
        r=requests.get(TAP,params={"query":f"select * from {table} where {where}","format":"csv"},timeout=45)
        r.raise_for_status()
        data=pd.read_csv(StringIO(r.text))
        confirmed=table=="ps"
        if "pl_orbper" not in data:
            raise ValueError("Unexpected TAP response. "+r.text[:160])
        for _,d in data.iterrows():
            ref=str(d.pl_refname) if confirmed else "NASA Exoplanet Archive TOI • "+str(d.rowupdate)
            link=re.search(r'href=["\x27]?([^\s"\x27>]+)',ref)
            scale=10000 if confirmed else 1
            rows.append(dict(tic=tic,source=table,object=d.pl_name if confirmed else f"TOI {d.toi}",
                status="Confirmed planet" if confirmed else f"TOI • {d.tfopwg_disp}",
                period_d=d.pl_orbper,period_plus_d=d.pl_orbpererr1,period_minus_d=d.pl_orbpererr2,
                depth_ppm=d.pl_trandep*scale,depth_plus_ppm=d.pl_trandeperr1*scale,
                depth_minus_ppm=d.pl_trandeperr2*scale,reference=html.unescape(re.sub("<[^>]*>","",ref)),
                url=link[1] if link else f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}",
                retrieved_utc=now()))
    df=pd.DataFrame(rows)
    df.reindex(columns=["tic","source","object","status","period_d","period_plus_d","period_minus_d","depth_ppm","depth_plus_ppm","depth_minus_ppm","reference","url","retrieved_utc"]).to_csv(workspace()/path.name,index=False)
    return df

def compare(fits,refs):
    return pd.DataFrame([dict(method=f["method"],object=r.object,status=r.status,
        estimate_d=f["period_d"],reference_d=r.period_d,delta_d=f["period_d"]-r.period_d,
        estimate_ppm=f["depth_ppm"],reference_ppm=r.depth_ppm,delta_ppm=f["depth_ppm"]-r.depth_ppm)
        for f in fits for r in refs.itertuples()])
