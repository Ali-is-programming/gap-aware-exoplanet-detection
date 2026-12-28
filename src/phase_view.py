"""Student-facing study view and fitted-event diagnostics."""
from pathlib import Path
import pandas as pd
import numpy as np
import streamlit as st
from . import plots
from .archive import load
from .processing import prepare
from .local_gls import local_profile
from phase13 import OUT,PLACES,cases

LABELS={"none":"No added gap","between":"Between transits","partial":"Partial transit","hidden":"Hidden transit"}
def diagnostic(x,f,graph,download):
    orbit,i,n=local_profile(x,f["period_d"],f["epoch_BTJD"],f["duration_h"]/24,
                            f["rho"],f["noise_scale"],f["method"]!="Unsplit GLS")
    details=pd.DataFrame({"orbit":orbit,"midpoint_BTJD":f["epoch_BTJD"]+orbit*f["period_d"],
        "share_percent":100*i/i.sum(),"individual_depth_ppm":n/i*1e6,
        "without_this_event_ppm":(n.sum()-n)/(i.sum()-i)*1e6})
    a,b,c=st.columns(3)
    a.metric("Informative transits",len(i))
    b.metric("Effective count",f"{f['effective_events']:.1f}")
    c.metric("Largest share",f"{f['max_event_share']:.1%}")
    st.caption("With equal evidence each event would have the same bar height. Uneven bars reduce the effective count. Missing events contribute zero. These shares describe depth precision at a fixed period.")
    fig=plots.chart("Predicted transit number","Share of information (%)",240)
    fig.add_bar(x=orbit,y=100*i/i.sum(),marker_color=plots.MINT,name="Information")
    graph(fig)
    with st.expander("How much does each event change the depth?"):
        st.write("The last column drops one event while keeping the period, duration and noise estimates fixed. A negative depth means the remaining data favor a brightening.")
        st.dataframe(details,hide_index=True)
        download(details,"event-influence.csv")

def example(graph):
    st.subheader("Move one gap across a transit")
    st.caption("Synthetic transit on a real calibration star. Only the observation window changes. You are looking at one event from a repeating signal.")
    star=next(pd.read_csv(OUT/"stars.csv").itertuples())
    raw,meta=load(Path("cache",star.product).with_suffix(".json"))
    x=prepare(raw,meta)[0]
    block=st.radio("Injected depth",[700,350],format_func=lambda d:f"{d} ppm",horizontal=True)
    place=st.radio("Missing interval",PLACES,format_func=LABELS.get,horizontal=True)
    pairs={info["placement"]:(info,z) for info,z in cases(x,star.tic) if info["kind"]=="injection" and info["true_depth"]==block}
    truth,obs=pairs[place]
    center=truth["event_center"]
    t=(obs.t-center)*24
    view=abs(t)<6
    fig=plots.chart("Hours relative to this transit","Relative flux",300)
    fig.add_vrect(x0=-1.2,x1=1.2,fillcolor=plots.MINT,opacity=.12,line_width=0)
    if place in ("partial","hidden"):
        fig.add_vrect(x0=-truth["gap_h"]/2,x1=truth["gap_h"]/2,fillcolor=plots.GOLD,opacity=.38,line_width=0)
    plots.points(fig,t[view],obs.y[view],"Retained 15-minute bins",plots.MINT,obs.e[view])
    fig.update_xaxes(range=[-6,6])
    fig.add_hline(y=1,line_dash="dot",line_color="#91a5bf")
    graph(fig)
    st.write(f"**{truth['event_points']} of {pairs['none'][0]['event_points']}** original two-minute samples inside this transit remain after the extra mask. Green marks the true duration. Gold shows time removed in this view.")
    if place=="between":
        st.caption("The 90-minute gap is half an orbit later, outside this close-up.")
    if place=="hidden":
        st.info("The six-hour gap removes the whole event. Other transits can still reveal the period. The missing flux values stay unknown.")
    st.caption(f"TIC {star.tic} · sector 2 · corrected data · 10% random loss in every view · depth in parts per million.")

def render(graph,download):
    st.write("Can a local brightness trend and a noise model help find a planet when part of the dip is missing?")
    demo,results,math=st.tabs(["Try a gap","Held-out results","How it works"])
    with demo:
        example(graph)
        st.info("To try this on your own star, open Transit detection, add Local GLS under Methods and run the search. Select Local GLS under Inspect signal to see how much each event contributes.")
    with results:
        st.subheader("Compare detectors at the same calibration alert count")
        flux=st.radio("Photometry",["PDCSAP_FLUX","SAP_FLUX"],format_func=lambda t:"Corrected" if t.startswith("P") else "Aperture",horizontal=True)
        folder=OUT/flux
        if (folder/"test-summary.csv").exists():
            summary=pd.read_csv(folder/"test-summary.csv")
            st.caption("Six calibration stars set detection thresholds. Six different stars supplied 48 paired tests. The four gap placements per signal are related observations.")
            simple=summary[["method","TP","FP_control","wrong_alerts","median_depth_error"]].copy()
            st.dataframe(simple.rename(columns={"method":"Detector","TP":"Found / 48","FP_control":"Control alerts / 48","wrong_alerts":"Wrong signal alerts","median_depth_error":"Median depth error (ppm)"}),hide_index=True)
            st.bar_chart(summary.set_index("method")[["completeness","FPR"]].rename(columns={"completeness":"Recovered fraction","FPR":"Control alert fraction"}),stack=False,color=["#50C9B7","#E8AD60"])
            st.write("Median BLS uses the same first search as Local GLS. Compare those two before attributing an improvement to the final model. More recovered signals can come with more false alerts.")
            pp=pd.read_csv(folder/"placement.csv")
            t=pp.pivot(index="method",columns="placement",values="TP").reindex(columns=PLACES)
            st.markdown("**Signals recovered out of 12 at each placement**")
            st.dataframe(t.rename(columns=LABELS))
            for name,file in [("Test metrics","test-summary"),("Control thresholds","cutoffs"),("Paired differences by star","paired"),("Trial log · selected columns","test")]:
                with st.expander(name):
                    table=pd.read_csv(folder/(file+".csv"))
                    st.dataframe(table,hide_index=True)
                    download(table,flux+"-"+file+".csv")
            if Path("PHASE13.md").exists():
                st.markdown(Path("PHASE13.md").read_text(encoding="utf8"))
        else:
            st.info("Saved results are not available yet for this flux type.")
    with math:
        info=pd.read_csv(OUT/"information-means.csv")
        info=info[(info.flux=="PDCSAP_FLUX")&(info.placement=="partial")].iloc[0]
        st.subheader("How much of one transit remains measurable?")
        st.write("For a 90-minute gap centered on a 2.4-hour transit, here is the average split of the original depth information. These are estimates for one event at a fixed time, using a white-noise box model.")
        c1,c2,c3=st.columns(3)
        c1.metric("Lost to missing time",f"{info.lost_to_mask:.1%}")
        c2.metric("Lost to fitting two lines",f"{info.lost_to_split:.1%}")
        c3.metric("Remaining",f"{info.retained:.1%}")
        download(pd.read_csv(OUT/"information.csv"),"information.csv")
        st.markdown(Path("LOCAL_MODEL.md").read_text(encoding="utf8"))
