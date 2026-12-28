"""Explore the independently generated, read-only research tables."""
from pathlib import Path
import json
import streamlit as st
import pandas as pd
from . import plots,archive
from .processing import prepare,bin_time
from .hunt_core import peaks,prepare_proposals,assess_peak,flags
from .guide import go

R=Path('reports/extension')
def read(file):return pd.read_csv(R/(file+'.csv'))
def jump(tic):
    st.session_state.pop('products',None)
    st.session_state.target_hint=int(tic)
    go("Observation explorer")
def board(graph,download):
    st.write("Test the same artificial 350 ppm dimming on 500 new stars. Each star contributes a copy with the dip and a control without it. The controls keep the real star’s variability.")
    settings={"Across a dip":"partial","Between dips":"between","Across + 750 ppm jump":"step750","Across + 1,500 ppm jump":"step1500"}
    choice=st.radio("Place the 90-minute gap",list(settings),horizontal=True)
    sc=settings[choice]
    s=read("summary")
    d=s[(s.scenario==sc)&s.sector.eq(0)].set_index("method").loc[["Median BLS","Unsplit GLS","Local GLS"]]
    st.caption("Median BLS searches a filtered light curve. The GLS methods refit its strongest peaks. Local GLS fits separate lines on either side of a gap. Unsplit GLS uses a single line for each event.")
    measure=st.radio("What should we compare?",["Signals recovered","Control alerts","Depth error"],horizontal=True)
    key={"Signals recovered":"recovered","Control alerts":"alerts","Depth error":"median_error"}[measure]
    for c,(name,row) in zip(st.columns(3),d.iterrows()):
        n=row['valid_controls' if key=='alerts' else 'valid_injections']
        c.metric(name,f"{row[key]:.1f} ppm" if key=="median_error" else f"{row[key]:.0f} / {n:.0f}")
    st.caption("More recovered signals is better." if key=='recovered' else "Lower is better. Depth error is the median absolute error over all valid injected fits, including misses." if key=='median_error' else "Lower is better. A control alert can be real stellar variability or an unrelated signal.")
    fig=plots.chart("TESS sector","Median absolute error (ppm)" if key=="median_error" else "Count per 50 stars",325)
    for name,color in zip(d.index,[plots.GOLD,"#9ca5ff",plots.MINT]):
        z=s[(s.scenario==sc)&(s.sector!=0)&(s.method==name)]
        fig.add_bar(x=['S'+str(i) for i in z.sector],y=z[key],marker_color=color,name=name)
    graph(fig)
    paired=read("paired")
    metric={"recovered":"recovered","alerts":"alert","median_error":"depth_error"}[key]
    ref=st.selectbox("Compare Local GLS with",["Median BLS","Unsplit GLS"])
    r=paired[(paired.scenario==sc)&(paired.outcome==metric)&(paired.reference==ref)].iloc[0]
    factor,unit=(1,"ppm") if key=='median_error' else (100,"percentage points")
    st.subheader("How large is the paired difference?")
    st.write(f"Local GLS minus {ref} on {int(r.pairs)} matched stars gave **{factor*r.difference:+.2f} {unit}**. The 95% bootstrap interval runs from {factor*r.low:+.2f} to {factor*r.high:+.2f} {unit}.")
    if key=='median_error':
        st.caption(f"Local GLS was closer on {int(r.local_lower)} stars and {ref} on {int(r.local_higher)}. There were {int(r.ties)} ties. We take the median of individual differences, so subtracting the two medians above can give a different answer.")
    if r.low<=0<=r.high:st.info("The interval includes zero. These data leave the direction of this difference uncertain.")
    with st.expander("Study design and downloads"):
        st.write("Ten sectors, 50 different stars each. We reused the Sector 2 cutoffs and three of the original seven methods. Each of four conditions used the same 500 stars. We resampled stars within each sector 10,000 times. Intervals are exploratory, with no adjustment for multiple comparisons. Sector 0 in the CSV means all sectors combined.")
        st.write("A recovery must pass the method threshold, include at least two events and match the injected period within 1% and its midpoint within 1.2 hours. Alert counts use separate controls. The 12,000 fits share data.")
        st.dataframe(d)
        download(s,"sector-summary.csv");download(paired,"paired-results.csv")
    st.caption("With a gap across one dip, Local GLS estimated depth more accurately on 306 of 500 stars than Median BLS. Recovery and alert differences were uncertain. The split alone did not show a clear depth advantage over Unsplit GLS.")
    st.button("Compare the original 50 stars",on_click=go,args=("Phase 14 · 50 stars",))

def live():
    paths=archive.cached()
    if not paths:return
    def label(p):
        meta=json.loads(p.read_text(encoding="utf8"))
        return f"TIC {meta['tic']} · Sector {meta['sector']} · {meta['pipeline']} · {meta['cadence_s']:g} s"
    st.write("Run the same checks on one of the included observations or a star you downloaded in Observation explorer.")
    path=st.selectbox("Observation to scan",paths,format_func=label,key="check_star")
    if st.button("Scan for repeating dips",type="primary"):
        try:
            data,meta=archive.load(path)
            x=prepare(data,meta)[0]
            clean,_,scale=prepare_proposals(bin_time(x,10))
            p,t,d,dep,snr=peaks(clean)
            q=dict(period=p,duration=d,adj_snr=snr/scale,nearby='',**assess_peak(bin_time(x,5),p,t,d))
            st.session_state.hunt_result=(path,q)
        except Exception:
            st.session_state.pop("hunt_result",None)
            st.warning("This file could not be scanned. Try a full 120-second SPOC sector.")
    active,q=st.session_state.get("hunt_result",(None,None))
    if path==active:
        a,b,c=st.columns(3)
        a.metric("Period",f"{q['period']:.5f} d")
        b.metric("Dimming events",f"{q['positive']} / {q['events']}")
        c.metric("Mean local depth",f"{q['ppm']:,.0f} ppm")
        st.write("Photometry checks — "+flags(q))
        st.caption("This single-file check does not query catalogs or nearby stars. A review flag means the peak passed simple checks. Confirm the location and timing using other visits.")
        st.dataframe(pd.DataFrame([q]).drop(columns=['nearby','duration']).round(4),hide_index=True)
def hunt(graph,download):
    counts=json.loads((R/'counts.json').read_text())
    a,b,c=st.columns(3)
    a.metric("Archive stars",f"{counts['stars']:,}")
    b.metric("Pipeline alerts",f"{counts['alerts']:,}")
    c.metric("Direct searches",f"{len(read('scan')):,}")
    st.caption("These samples may overlap. Each archive alert is a threshold crossing event (TCE). Neither a high score nor a missing catalog entry establishes a planet.")
    mode=st.radio("Search mode",["Review archive alerts","Direct searches","Scan one observation"],horizontal=True)
    if mode=="Scan one observation":
        live()
        return
    archive_mode=mode=="Review archive alerts"
    data=read('alerts' if archive_mode else 'scan')
    if archive_mode:
        st.write("Inspect one shortlisted alert per star. Targets already matched by TIC in the NASA planet or TOI snapshots were filtered out. Some belong to a nearby cataloged object.")
        st.caption("The archive lists the fitted transit depth and model signal-to-noise. The table puts stronger, repeated alerts first.")
    else:
        st.write("These are the strongest box fits on real observations before we added synthetic signals. A large dip can come from a stellar eclipse.")
        if st.checkbox("Only show signals that passed the initial checks",value=True):
            data=data[data.review=='review']
        st.caption("Depth here is the mean across sampled windows. The adjusted signal-to-noise accounts for extra scatter and is only a sorting aid.")
    ids=data.tic.tolist()
    if not archive_mode and 349484595 in ids:ids=[349484595]+[x for x in ids if x!=349484595]
    if not ids:
        st.info("No targets pass all the initial checks. Clear the filter to inspect the other stars.")
        return
    tic=st.selectbox("Choose a TIC number",ids,key="pick_"+str(archive_mode))
    row=data.loc[data.tic==tic].iloc[0]
    with st.container(border=True):
        st.markdown(f"**TIC {tic}  ·  Sector {int(row.sector)}**")
        a,b,c=st.columns(3)
        a.metric("Period",f"{row.period:.5f} d");b.metric("Depth",f"{row.ppm:,.0f} ppm");c.metric("Duration",f"{row.hours:.2f} h")
        st.write(row.assessment)
        visits=read("visits")
        v=visits[(visits.tic==tic)&((visits.period/row.period-1).abs()<.01)].sort_values("sector")
        if len(v):
            st.dataframe(v[['sector','found','events','positive','ppm','half','nearby']].rename(columns={'found':'Best period (d)','events':'Sampled','positive':'Dimming','ppm':'Predicted depth (ppm)','half':'Half-cycle (ppm)','nearby':'Nearby TOI'}).round(4),hide_index=True)
            st.caption("Compare independently fitted periods with the original period. A second dip halfway through the orbit can indicate an eclipsing binary. Long gaps can also shift predicted times.")
        if tic==349484595:
            wave=read('wave')
            cleaned=st.toggle("Apply the 12-hour median filter")
            fig=plots.chart("Phase at 2.33095 days","Brightness change (ppm)",290)
            for (sec,q),color in zip(wave[wave["filter"]==int(cleaned)].groupby("sector"),[plots.MINT,plots.GOLD,"#aaafff"]):
                fig.add_scatter(x=q.phase,y=q.ppm,name=f"S{sec}",mode="lines+markers",marker=dict(size=4,color=color))
            graph(fig)
            st.caption("For this diagnostic we refitted one period jointly across all three visits. The full curve resembles a wave. Filtering it leaves a narrow dip near zero that can look like a transit.")
        st.button("Look up this star in Observation explorer",on_click=jump,args=(tic,),type="primary")
        st.caption("Press Search MAST, choose a 120-second product and download it. Return here and select Scan one observation. Repeat for another sector.")
        st.markdown(f"[Check ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id={tic})  ·  [TESS archive](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html)")
    with st.expander("Browse and download these results"):
        st.dataframe(data.round(5),hide_index=True)
        download(data,'shortlist.csv' if archive_mode else 'direct-searches.csv')
        download(visits,'sector-checks.csv')
        if archive_mode:st.dataframe(read("coverage"),hide_index=True)
    with st.expander("What are the screening rules?"):
        st.write("The archive screen selects first alerts with periods 0.7–10 days, depths 100–20,000 ppm, at least two transits and model signal-to-noise of at least 9. Additional cuts examine the duration, apparent radius, impact parameter, odd/even depths, secondary signal and position. The archive sample covers sectors 31, 36, 66, 107 and 108.")
        st.write("Direct searches use median-filtered 10-minute data, then compare each dip with adjacent 5-minute data. The screen checks event count, depth stability, even and odd events, secondary dips and signal strength. The batch search also flags nearby TOIs with matching periods within 120 arcseconds. These are exploratory thresholds. Short, shallow or infrequent transits can be missed.")
