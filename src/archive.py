"""One product per download. Keep the MAST FITS bytes unchanged."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import requests
import pandas as pd
import numpy as np
from astropy.io import fits

CACHE = Path("cache")
from .workspace import workspace
MAST = "https://mast.stsci.edu/api/v0.1/Download/file"

def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")

def search(target: str, sector=None, engine="Astroquery"):
    target = target.strip()
    if not target:
        raise ValueError("Enter a name, TIC number or coordinates.")
    tic = re.fullmatch(r"(?:TIC\s*)?(\d+)", target, re.I)
    if tic:
        target = "TIC " + tic[1]
    if not tic or len(tic[1])>11:
        raise ValueError("Enter a numeric TESS ID such as TIC 100100827.")
    from astroquery.mast import Observations
    criteria = dict(obs_collection=["TESS","HLSP"],dataproduct_type="timeseries",
                    provenance_name=["SPOC","TESS-SPOC","QLP"])
    if sector:
        criteria["sequence_number"]=int(sector)
    criteria["target_name"]=tic[1]
    rows=Observations.query_criteria(**criteria)
    products = [dict(target=str(r["target_name"]),sector=int(r["sequence_number"]),
                 pipeline=str(r["provenance_name"]),seconds=float(r["t_exptime"]),
                 product=str(r["dataURL"]).split("/")[-1],uri=str(r["dataURL"]),engine=engine)
            for r in rows if str(r["dataURL"]).endswith("lc.fits")
            and str(r["target_name"]) == tic[1] and not np.ma.is_masked(r["sequence_number"])]
    return sorted(products, key=lambda p: (p["sector"], p["pipeline"] != "SPOC", p["pipeline"] == "QLP", abs(p["seconds"]-120)))

def flux_options(df):
    return [key for key in ("PDCSAP_FLUX", "DET_FLUX", "KSPSAP_FLUX", "SAP_FLUX")
            if key in df and key+"_ERR" in df]

def read_fits(path):
    with fits.open(path,memmap=False) as h:
        primary=h[0].header
        ext=h["LIGHTCURVE"]
        if primary.get("TELESCOP","").strip()!="TESS":
            raise ValueError("Expected a TESS light curve.")
        keys=["TIME","QUALITY","SAP_FLUX","SAP_FLUX_ERR","PDCSAP_FLUX","PDCSAP_FLUX_ERR",
              "DET_FLUX","DET_FLUX_ERR","KSPSAP_FLUX","KSPSAP_FLUX_ERR"]
        df=pd.DataFrame({k:np.array(ext.data[k],dtype=float) for k in keys if k in ext.columns.names})
        channels=flux_options(df)
        if not channels or not {"TIME","QUALITY"}.issubset(df):
            raise ValueError("This product lacks a supported brightness and uncertainty pair. Choose a different product.")
        hdr=ext.header
        if hdr.get("BJDREFI",2457000)!=2457000:
            raise ValueError("Expected BTJD time reference.")
        return df,dict(tic=int(primary["TICID"]),sector=int(primary["SECTOR"]),
                       cadence_s=round(hdr["TIMEDEL"]*86400,3),
                       flux_unit=str(ext.columns[channels[0]].unit or "relative flux"),time_unit="BTJD (BJD TDB - 2457000)")

def fetch(row):
    name=row["product"]
    if not re.fullmatch(r"[\w.-]+lc\.fits",name) or not row["uri"].startswith("mast:"):
        raise ValueError("Unexpected archive product.")
    if (CACHE/name).with_suffix(".json").exists():
        return (CACHE/name).with_suffix(".json")
    path=workspace()/name
    meta=path.with_suffix(".json")
    if meta.exists() and path.exists():
        return meta
    tmp=path.with_suffix(".part")
    if len(list(workspace().glob("*.fits")))>=10:
        raise ValueError("This session has ten additional files. Download your results and reload to start again.")
    with requests.get(MAST,params={"uri":row["uri"]},timeout=45,stream=True) as r:
        r.raise_for_status()
        with tmp.open("wb") as f:
            for buf in r.iter_content(262144):
                if f.tell()+len(buf)>24*1024**2:
                    raise ValueError("File exceeds 24 MiB. Choose a 120-second product.")
                f.write(buf)
    frame,header=read_fits(tmp)
    if header["sector"]!=row["sector"] or (str(row["target"]).isdigit() and int(row["target"])!=header["tic"]):
        raise ValueError("Product identification mismatch.")
    info={k:v for k,v in row.items() if k!="handle"}
    info.update(header, archive="MAST / TESS", retrieved_utc=now(),
                url=MAST+"?uri="+row["uri"],sha256=hashlib.sha256(tmp.read_bytes()).hexdigest())
    tmp.replace(path)
    meta.write_text(json.dumps(info,indent=2),encoding="utf8")
    return meta

def cached():
    return sorted(CACHE.glob("*lc.json"))+sorted(workspace().glob("*lc.json"))

def load(meta):
    info=json.loads(Path(meta).read_text(encoding="utf8"))
    if "columns_sha256" in info:
        columns=Path(meta).with_suffix(".npz")
        if hashlib.sha256(columns.read_bytes()).hexdigest()!=info["columns_sha256"]:
            raise ValueError("Bundled data checksum mismatch.")
        with np.load(columns,allow_pickle=False) as data:
            return pd.DataFrame(dict(data)),info
    path=Path(meta).with_suffix(".fits")
    if hashlib.sha256(path.read_bytes()).hexdigest()!=info["sha256"]:
        raise ValueError("Cached product does not match the recorded checksum.")
    return read_fits(path)[0],info
