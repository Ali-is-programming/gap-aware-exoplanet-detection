"""Adaptive v3.5: public SPOC pixel measurements and a catalog check."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from .pixel35 import localize,stack_pixels,scan_neighbor
from .workspace import workspace
from .processing import bin_time
from .guide import go as navigate

root=Path(__file__).parent
@st.cache_data(show_spinner=False)
def examples():
    return json.loads((root/'examples35.json').read_text())

@st.cache_data(show_spinner=False)
def catalog():
    return pd.read_csv(root/'kepler35.csv.gz')

def match(ra,dec,p):
    a=catalog()
    r=np.deg2rad(a.ra-ra);d=np.deg2rad(a.dec-dec)
    h=np.sin(d/2)**2+np.cos(np.deg2rad(a.dec))*np.cos(np.deg2rad(dec))*np.sin(r/2)**2
    sep=7200*np.rad2deg(np.arcsin(np.sqrt(h.clip(0,1))))
    q=a[sep<120].copy()
    q['arcsec']=sep[q.index]
    q['period_match']=np.min(abs(q.koi_period.to_numpy()[:,None]/(p*np.array([.333333333,.5,1,2,3]))-1),axis=1)<.005
    return q.sort_values('arcsec')

def live(meta,p,t,d):
    from .archive import MAST,search
    from astropy.io import fits
    import requests,hashlib,re
    tic=int(meta['tic']);sec=int(meta['sector'])
    info=meta
    if meta['pipeline']!='SPOC' or abs(float(meta['cadence_s'])-120)>1:
        products=[r for r in search(str(tic),sec) if r['pipeline']=='SPOC' and r['seconds']==120]
        if not products:raise ValueError("No matching two-minute SPOC pixel product located. This observation remains unchecked.")
        info=products[0]
    product=info['product'].replace('_lc.fits','_tp.fits')
    if not re.fullmatch(r'tess[0-9]+-s[0-9]+-[0-9]+-[0-9]+-s_tp[.]fits',product):
        raise ValueError("This product has no supported SPOC pixel file.")
    url=MAST+'?uri=mast:TESS/product/'+product
    path=workspace()/'pixels35.fits'
    state=st.session_state
    if state.get("tp35")!=product or not path.exists():
        part=path.with_suffix('.part')
        try:
            with requests.get(url,stream=True,timeout=(10,60)) as r:
                r.raise_for_status()
                with part.open('wb') as w:
                    for piece in r.iter_content(262144):
                        if w.tell()+len(piece)>110*1024**2:raise ValueError("The pixel file exceeds 110 MiB. Use a bundled example.")
                        w.write(piece)
            h=fits.getheader(part)
            if int(h['TICID'])!=tic or int(h['SECTOR'])!=sec:raise ValueError("MAST returned a different observation.")
            part.replace(path)
            state.tp35=product
        finally:
            if part.exists():part.unlink()
    h=fits.getheader(path)
    try:
        neighbor=scan_neighbor(path,tic,sec)
    except (ValueError,IndexError,FloatingPointError):
        neighbor="unavailable"
    try:
        data=stack_pixels(path,tic,sec,p,t,d)
        metrics,depths=localize(data)
    except ValueError as exc:
        return dict(tic=tic,sector=sec,p=p,neighbor=neighbor,issue=str(exc))
    digest=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(262144),b""):digest.update(chunk)
    sha=digest.hexdigest()
    return dict(tic=tic,sector=sec,neighbor=neighbor,p=p,t=t,d=d,ra=h['RA_OBJ'],dec=h['DEC_OBJ'],sha=sha,source=url,
        metrics=metrics,depths=depths,base=np.where(data['valid'],data['baseline'],np.nan),
        loss=np.where(data['valid'],data['events'].mean(0),np.nan))

def chart(r):
    m=r['metrics']
    fig=make_subplots(rows=1,cols=2,subplot_titles=['Average light (median)','Missing light'],horizontal_spacing=.08)
    for j,key in enumerate(('base','loss'),1):
        z=np.asarray(r[key],float)
        fig.add_trace(go.Heatmap(z=z,colorscale='Magma',showscale=False,
            hovertemplate='Column %{x}, row %{y}<br>%{z:.3f} electrons/s<extra></extra>'),1,j)
        for name,k,color,mark,size in [('Catalog position','target','#59f7e0','circle-open',21),('Dimming center','loss','white','x',10)]:
            fig.add_trace(go.Scatter(x=[m[k+'_x']],y=[m[k+'_y']],mode='markers',name=name,
              marker=dict(symbol=mark,size=size,color=color,line=dict(width=2)),legendgroup=k,showlegend=j==1,
              hovertemplate=name+'<extra></extra>'),1,j)
        fig.update_yaxes(scaleanchor='x' if j==1 else 'x2',scaleratio=1,constrain='domain',row=1,col=j)
        fig.update_xaxes(constrain='domain',row=1,col=j)
    fig.update_layout(height=375,margin=dict(l=20,r=12,t=50,b=15),legend=dict(orientation='h',y=-.09),template='plotly_dark')
    return fig

def evidence(r,graph,download):
    if 'neighbor' in r:
        n=r['neighbor']
        if isinstance(n,dict):
            ratio=n['period']/r['p']
            same=abs(ratio-1)<.005
            status="The two periods agree within 0.5%. Compare their midpoints." if same else "The periods differ. Treat this as a separate signal unless the timing connects them."
            st.warning(f"Independent field scan found a dip every {n['period']:.6f} days about {n['offset_arcsec']:.1f} arcseconds away. {status}")
            st.caption(f"Field scan / {n['events']} usable events, midpoint {n['epoch']:.5f} BTJD, width {24*n['duration']:.2f} h. This search uses the same exposures and cannot independently validate the target.")
        elif n:st.caption("Independent field scan unavailable.")
        else:st.caption("No strong off-target signal flagged in the single aperture searched separately. Other nearby sources may remain.")
    if 'issue' in r:
        st.warning(r['issue'])
        return
    m=r['metrics'];tid=int(r['tic']);sec=int(r['sector'])
    st.subheader(f"TIC {tid} / S{sec:02d}")
    st.caption(f"Fixed period {r['p']:.7f} days / midpoint {r['t']:.5f} BTJD / width {r['d']*24:.2f} hours")
    x,y,z=st.columns(3)
    x.markdown(f"Position check  \n**{m['verdict']}**")
    y.metric("Offset",f"{m['offset_arcsec']:.1f} arcsec")
    z.metric("Usable events",m['events'])
    matches=match(r['ra'],r['dec'],r['p'])
    direct=matches[(matches.arcsec<5)&matches.period_match]
    nearby=matches[matches.period_match]
    if len(direct):
        q=direct.iloc[0]
        msg=f"Kepler {q.kepoi_name} / {q.koi_disposition}. This entry is {q.arcsec:.2f} arcseconds away and has a matching period or multiple."
        if q.koi_fpflag_ss==1:msg+=" The catalog flags a possible stellar eclipse."
        st.warning(msg)
    elif len(nearby):st.warning("A nearby Kepler object has a similar period or multiple. Check the position and times before assigning the signal.")
    else:st.caption("No matching Kepler object found within 120 arcseconds. Kepler covered only a small part of the sky. This cannot establish novelty.")
    if m['verdict']=='Off-target warning':st.warning("The strongest repeated dimming is displaced from the selected star. Check nearby eclipsing systems.")
    elif m['verdict']=='Near target':st.info("The missing light is close to the target position. A close neighbor or an eclipse on the star can produce the same result.")
    else:st.info("The position test is inconclusive. Check more sectors and inspect the image edges.")
    graph(chart(r))
    st.caption("Both maps show the same TESS pixels, with separate brightness scales. Compare the turquoise ring with the white cross. One pixel spans roughly 21 arcseconds.")
    if tid==267667621 and abs(r['p']/4.15743922-1)<.005:
        st.subheader("A real eclipse mistaken for a planet signal")
        st.write("KIC 11231334 is [KOI-258.01](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-258). NASA lists this 4.157439-day signal as a false positive. The five TESS pixel checks place it near the target. A second, shallower dip is visible halfway through the Kepler cycle.")
        q=pd.read_csv(root/'fold35.csv')
        fig=go.Figure(go.Scatter(x=q.phase,y=-q['median'],mode='lines',line=dict(color='#46d8c5'),hovertemplate='Phase %{x:.3f}<br>%{y:.0f} ppm<extra></extra>'))
        fig.update_layout(height=275,xaxis_title='Orbital phase',yaxis_title='Brightness change (ppm)',margin=dict(l=15,r=15,t=30,b=25))
        for u in [0,.5]:fig.add_vline(x=u,line_dash='dot',line_color='#cfaa72')
        graph(fig)
        st.caption("15 Kepler quarters. Each curve was divided by a 99-sample rolling median, then folded at the catalog period. The plotted value is the median across quarters.")
    if tid==98931792 and abs(r['p']/1.916701-1)<.005:st.write("Gaia DR3 1836311347575207808 is an eclipsing binary about 66.5 arcseconds away. Its 1.916724-day period matches the 1.916701-day TESS signal.")
    if tid==32302778 and abs(r['p']-.64346)<.0001:
        st.info("The saved S34 dimming center lies 1.3 arcseconds from the catalog position of Gaia DR3 3040767408837136000. This eclipsing binary has a period of 0.643465 days. Its position and period both suggest contamination.")
    if tid==260265964:st.info("Five of six QLP sectors show alternating deep and shallow dips at about 0.66569 days. Check twice the period for a stellar eclipse.")
    with st.expander("Read the evidence and download measurements"):
        st.write(f"{m['positive']} of {m['events']} events lost light at the fitted position. In {m['stronger']} of {m['controls']} shifted comparisons, the strongest peak was at least as large. These comparisons overlap and do not give a false-alarm probability.")
        st.write(f"Central 80% of resampled offsets / {m['lo_px']:.2f} to {m['hi_px']:.2f} pixels. Changing the template width shifted the peak by up to {m['template_shift']:.2f} pixels.")
        st.write("Each usable event needs samples before, during and after the dip. A local linear trend is fitted per pixel. The search subtracts a common background and compares the lost light with three Gaussian templates. The simplified templates do not model every TESS camera distortion.")
        st.caption("Near target requires offset at most 0.65 pixel and 90th percentile at most 0.85 pixel. An off-target warning requires at least 1 pixel and a 10th percentile of at least 0.75 pixel. Both need repeatability, stability across template widths, usable control phases and four or more events.")
        st.markdown(f"[Original TESS pixel file]({r['source']}) / [Kepler catalog](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html)")
        if len(matches):st.dataframe(matches,hide_index=True)
        v=pd.DataFrame(r['depths'])
        st.caption("Aperture losses are in electrons per second. Light is summed within 1.4 pixels of each center. The apertures can overlap.")
        st.dataframe(v.round(5),hide_index=True)
        export=v.assign(tic=tid,sector=sec,period=r['p'],epoch=r['t'],duration_days=r['d'],source=r['source'],sha256=r['sha'],**m)
        if len(direct):export=export.assign(kepler=direct.iloc[0].kepoi_name,disposition=direct.iloc[0].koi_disposition)
        download(export,f"TIC{tid}-S{sec}-pixels35.csv")

def render(meta,bx,key,graph,download,trouble):
    st.write("**Which star dimmed?** Compare ordinary starlight with the light missing during predicted dips, then check for a previously cataloged Kepler signal.")
    mode=st.radio("Choose data",["Measured examples","Current observation","Cool-dwarf survey"],horizontal=True)
    if mode=="Cool-dwarf survey":
        cold(download)
        return
    if mode=="Measured examples":
        rows=examples()
        ids=list(dict.fromkeys([267667621,98931792,380695355,412460614]+[r['tic'] for r in rows]))
        labels={267667621:"KOI-258.01 / false positive",98931792:"Nearby eclipsing binary",380695355:"Crowded field",412460614:"Close pair",52076262:"Variable neighbor",461108721:"Off-target eclipse"}
        which=st.selectbox("Example star",ids,format_func=lambda i:f"TIC {i} / "+labels.get(i,"Cool dwarf"))
        options=sorted((r for r in rows if r['tic']==which),key=lambda r:r['sector'])
        sec=st.selectbox("Example sector",[r['sector'] for r in options],format_func=lambda s:f"S{s:02d}")
        st.caption("Saved results from original SPOC pixel files. The sidebar observation applies only to Current observation.")
        evidence(next(r for r in options if r['sector']==sec),graph,download)
        return
    st.subheader(f"Selected TIC {meta['tic']} / Sector {meta['sector']}")
    st.caption("Choose the target and sector in the sidebar. The automated search runs on the selected light curve. The pixel test always uses quality-zero SPOC exposures in the same sector.")
    st.caption("A second search chooses one variable pixel at least two pixels away, then searches its surrounding aperture over 0.4 to 10 days, limited to one third of the time span. A warning needs a repeated dip and a stable displaced position. This extra screen can miss blends.")
    method=st.selectbox("Timing source",["Find dips automatically","Use my period and epoch","Use the last v3.4 fit","Use the last v3.6 fit","Use the last v3.7 fit"])
    x=bin_time(bx,10)
    t0=float(x.t[0]);r=None
    if method.startswith("Find"):
        limit=min(10.,np.floor(np.ptp(x.t)*50)/100)
        if x.step>1/96+1.e-9 or limit<=.55:
            st.info("Choose 10-minute bins and an observation with native exposures no longer than 15 minutes.")
            return
        lo,hi=st.slider("Period range (days)",.4,limit,(.4,limit),.05)
        extra=(lo,hi)
    elif method.startswith("Use my"):
        a,b,c=st.columns(3)
        p=a.number_input("Period (days)",.35,15.,1.,format="%.8f")
        t=b.number_input("Midpoint (BTJD)",value=t0,format="%.6f")
        d=c.number_input("Duration (hours)",.6,12.,2.,format="%.3f")/24
        extra=(p,t,d)
    elif method.endswith('v3.7 fit'):
        last=st.session_state.get('result37')
        if last is None or last[0][0]!=key:
            st.info('Run Adaptive v3.7 on this observation first.')
            return
        m=last[1]
        extra=(m['period'],m['epoch'],m['width'])
        st.caption(f"Using {extra[0]:.7f} days from the last v3.7 run.")
    elif method.endswith('v3.6 fit'):
        last=st.session_state.get('result36')
        if last is None or last[0][0]!=key:
            st.info('Run Adaptive v3.6 on this observation first.')
            return
        m=last[1]
        extra=(m['period'],m['epoch'],m['width'])
        st.caption(f"Using {extra[0]:.7f} days from the last v3.6 run.")
    else:
        last=st.session_state.get('result34')
        if last is None or last[0][0]!=key:
            st.info("Run Adaptive v3.4 on this observation first, then return here without changing the sidebar settings.")
            st.button("Open Adaptive v3.4",on_click=navigate,args=("Adaptive v3.4",))
            return
        m=last[2];extra=(m['period'],m['epoch'],m['width'])
        st.caption(f"Using {extra[0]:.7f} days from the last v3.4 run.")
    runkey=(key,method,extra)
    st.caption("This downloads a public TESS pixel file up to 110 MiB. The first run can take a few minutes. A missing product is an incomplete check.")
    if st.button("Run Adaptive v3.5",type="primary"):
        st.session_state.pop("pixel35",None)
        try:
            with st.spinner("Measuring predicted dips and comparing surrounding pixels..."):
                note=""
                if method.startswith("Find"):
                    from .adaptive33_view import evaluate
                    from .adaptive34 import fit,check
                    seed,_=evaluate(x,lo,hi)
                    m=fit({meta['sector']:x},seed['period'],seed['epoch'],seed['width'])
                    p,t,d=m['period'],m['epoch'],m['width']
                    flag=check(x,p,t,d)['verdict']
                    note=f"Wave check / {seed['label']}. Timing / {m['action']}. Event check / {flag}. This is an in-sample fit."
                else:p,t,d=extra
                r=live(meta,p,t,d)
                st.session_state.pixel35=(runkey,r,note)
        except ValueError as exc:st.warning(str(exc))
        except Exception:st.error("The matching pixel file could not be loaded or analyzed. Its source is unresolved. Try a measured example.")
    last=st.session_state.get("pixel35")
    if last and last[0]==runkey:
        if last[2]:st.info(last[2])
        evidence(last[1],graph,download)

def cold(download):
    f=root/'dwarfs35.csv.gz'
    a=pd.read_csv(f)
    st.subheader("Small, cool stars")
    st.write("These are additional TESS targets. The search used radii of 0.10 to 0.75 times the Sun's radius, temperatures of 2,500 to 4,400 K and catalog surface gravity log g of at least 4.3.")
    for c,(name,num) in zip(st.columns(3),[("New targets",len(a)),("Event screen",sum(a.group=="event screen")),("Confirmed discoveries",0)]):
        c.metric(name,f"{num:,}")
    st.caption("Event screen is the first filter. Exploratory rows miss a standard threshold but show enough repeated dimming for a second look. Test results come from another QLP sector if available. Neither group is a list of confirmed planets.")
    st.write("Of 14 signals checked in a separate sector, 13 had inconclusive timing tests and one showed alternating depths. None passed a clean repeat test. Two of the three that passed the initial screen have off-target warnings.")
    st.caption("The first search covered periods of 0.4 to 10 days. Multi_days is the refined period used to predict dips in the test sector. A weak signal or a small period error can spoil that prediction.")
    src=st.selectbox("Cool-star filter",["All targets","Event screen","Exploratory"])
    tid=st.text_input("Cool-star TIC number").strip().upper().removeprefix("TIC").strip()
    if src!="All targets":a=a[a.group==src.lower()]
    if tid:a=a[a.tic.astype(str)==tid]
    if a.empty:st.info("No matching entry in this selection.")
    else:
        st.dataframe(a,hide_index=True,height=min(430,42+36*len(a)),column_config={'tic':st.column_config.NumberColumn('TIC',format='%d')})
        download(a,"adaptive35-dwarfs.csv")
    st.caption("Periods are single-sector screening estimates. Pixels and catalogs were checked selectively. Unchecked rows have no negative finding. Use Measured examples to inspect the available pixel maps.")
