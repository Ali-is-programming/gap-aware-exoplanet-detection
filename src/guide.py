"""A self-contained first observation. No archive connection needed."""
from pathlib import Path
import pandas as pd
import streamlit as st
from . import archive,plots
from .processing import prepare,bin_time,gaps
from .detection import detect

def go(page):
    st.session_state.page=page

def start_example(file,page):
    s=st.session_state
    s.selected=s.active=file
    s.photometry="PDCSAP_FLUX"
    s.quality_filter=True
    s.bins=10
    s.page=page
    if page=="Transit detection":
        s.guided=True

def lesson(graph):
    st.subheader("Find a planet’s repeating shadow")
    st.write("Try a real TESS observation of WASP-18. The planet is already known, so you can check your result. The data are included. No account or archive download is needed.")
    files=[p for p in archive.cached() if "s0002-0000000100100827-" in p.name]
    if not files:
        st.info("Open Observation explorer, search TIC 100100827 in sector 2 and download the SPOC 120-second product.")
        st.button("Find the observation",on_click=go,args=("Observation explorer",))
        return
    path=files[0]
    df,meta=archive.load(path)
    x,audit,_=prepare(df,meta)
    gap,stats=gaps(x)
    a,b=st.columns([1.6,1])
    with a:
        st.markdown("**1  ·  Look for dips**")
        st.write("Each dot is a brightness measurement. A planet passing in front of the star blocks a little light. Look for the narrow dips below 1.")
        fig=plots.curve(x,gap)
        fig.update_layout(height=285)
        graph(fig)
        st.caption("Sector 2  ·  TIC 100100827  ·  Gold shading marks missing time. A blank area is not a dip.")
    with b:
        with st.container(border=True):
            st.markdown("**2  ·  Measure the time between dips**")
            st.write("Use the button below. It selects this star and runs a box search called BLS. You can leave every setting alone.")
            st.button("Run my first search",on_click=start_example,args=(path,"Transit detection"),type="primary",width="stretch")
            st.caption("This loads the example and replaces the active analysis. Save any work you want to keep first.")
            st.markdown("**3  ·  Check your result**")
            st.write("Look for a period near **0.94 days**. That means the dip repeats roughly every **22.6 hours**. Then choose **Make my report**.")
    with st.container(border=True):
        st.markdown("**Try a planet candidate  ·  TOI-4478.01**")
        st.write("Can you recover a 2.76-day signal? Compare sectors 41, 55 and 56 for TIC 233823679. The NASA catalog snapshot lists it as a candidate. A repeating dip alone cannot confirm a planet.")
        target=next(p for p in archive.cached() if "s0041-0000000233823679-" in p.name)
        st.button("Search TOI-4478.01",on_click=start_example,args=(target,"Transit detection"))
    with st.expander("How to search another star and save the result"):
        st.markdown("""1. Open **Observation explorer** and enter a numeric TIC ID. Use sector 0 to see all available visits.
2. Choose a 120-second SPOC file and click **Download selected FITS**. Repeat for another sector of the same star.
3. Open **Transit detection**, choose BLS and run the search. Look for dips near zero on the folded graph. Check the NASA records at the bottom.
4. Open **Sector comparison**. Search each sector and compare periods. Test whether a second dip appears halfway around the orbit. Check nearby stars and the catalog before drawing conclusions.
5. Open **Scientific reports** and build a report. Download the PDF and ZIP to keep your work. Session data expire after you leave.""")
    st.subheader("Where do I go next?")
    left,right=st.columns(2)
    left.button("Explore the planet hunter",on_click=go,args=("Planet hunter",),width="stretch")
    right.button("See the 500-star test",on_click=go,args=("500-star validation",),width="stretch")
    st.button("Phase 14 · Compare 50 stars",on_click=go,args=("Phase 14 · 50 stars",),type="primary")
    st.button("Phase 13 · Move a gap across a transit",on_click=go,args=("Phase 13 · Local model",))
    for label,body,page in [
        ("See missing observations","Gold intervals show how much time the telescope missed or the filter excluded.","Observation gaps"),
        ("Compare different visits","A sector is one TESS observing campaign. Compare ten visits to this star.","Sector comparison"),
        ("Try a controlled experiment","Add an artificial dip to a copy, then check whether the program finds it.","Injection & recovery"),
        ("Read the study results","See how three methods performed on stars they were not calibrated on.","Research results")]:
        a,b=st.columns([1,2])
        a.button(label,width="stretch",on_click=start_example if page=="Sector comparison" else go,
                 args=(path,page) if page=="Sector comparison" else (page,))
        b.write(body)
    with st.expander("Which settings should I leave alone?"):
        st.write("Start with PDCSAP_FLUX (corrected brightness), QUALITY = 0 (discard flagged rows) and 10-minute bins (average nearby points to speed up the search). Keep the archive client on Astroquery. You can change the star from Observation on the analysis pages.")
    with st.expander("I am lost or the graph is blank"):
        st.write("Double-click a chart to reset the zoom. If the menu is hidden, expand it at the upper left. To start over, come back to Start here. Download your reports before closing or reloading the app.")

def findings(download):
    root=Path("reports/study")
    st.subheader("Did the method work on known planets?")
    st.write("A useful first check is to compare the strongest period with a published value. The table uses real observations. It does not announce a discovery.")
    known=pd.read_csv(root/"known.csv")
    table=known[["planet","sector","method","period_d","published_d","delta_seconds"]]
    st.dataframe(table.rename(columns={"period_d":"Found (days)","published_d":"Catalog (days)","delta_seconds":"Difference (s)"}),hide_index=True)
    download(known,"known-planets.csv")
    st.subheader("What happens when observations go missing?")
    st.write("Each test starts with real stellar measurements. We compare a copy with an artificial transit against a copy without one. Both have the same gaps and noise. A control alert means the detector raised a flag even without our artificial planet.")
    flux=st.radio("Study data",["PDCSAP_FLUX","SAP_FLUX"],format_func=lambda c:"Corrected brightness" if c.startswith("P") else "Aperture brightness",horizontal=True)
    folder=root/flux
    if not (folder/"test-summary.csv").exists():
        st.info("Run study.py to build the held-out results.")
        return
    st.caption("Saved experiment · independent of the sidebar selection. Six stars set the cutoffs. Six different stars provided 24 signal and control pairs. Two placements share the same underlying transit.")
    results=pd.read_csv(folder/"test-summary.csv")
    simple=results[["method","TP","FP_control","median_depth_error","median_period_error"]].copy()
    simple["median_period_error"]*=86400
    st.dataframe(simple.rename(columns={"TP":"Found / 24","FP_control":"Control alerts / 24","median_depth_error":"Median depth error (ppm)","median_period_error":"Median period error (s)"}),hide_index=True)
    st.bar_chart(results.set_index("method")[["completeness","FPR"]].rename(columns={"completeness":"Recovered fraction","FPR":"Control alert fraction"}),stack=False,color=["#50C9B7","#E8AD60"])
    st.write("More recoveries are useful only if the control alert rate stays acceptable. This sample is too small for a general ranking. Expand the tables for exact thresholds, period errors and the matched comparisons.")
    for label,file in [("How the thresholds were chosen","thresholds"),("Full test metrics","test-summary"),("Gap placement","placement"),("Paired differences by star","differences"),("Test runs · selected columns","test-scored")]:
        with st.expander(label):
            tab=pd.read_csv(folder/(file+".csv"))
            st.dataframe(tab,hide_index=True)
            download(tab,flux+"-"+file+".csv")
    with st.expander("Which stars were used?"):
        st.dataframe(pd.read_csv(root/"stars.csv"),hide_index=True)
        st.write("These comparison targets had no record in the NASA PS or TOI lookup at selection time. Uncataloged signals may remain.")
    if Path("STUDY.md").exists():
        with st.expander("Read the full study and limitations"):
            st.markdown(Path("STUDY.md").read_text(encoding="utf8"))
