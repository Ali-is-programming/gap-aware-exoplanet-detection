"""Read-only snapshot of measured survey results. No per-visitor archive calls."""
from pathlib import Path
import pandas as pd
import streamlit as st

@st.cache_data(show_spinner=False)
def read_table():
    return pd.read_csv(Path(__file__).with_name('survey34.csv.gz'))

def survey(download,go):
    a=read_table()
    st.write("Search the measured signals from the Adaptive v3.4 survey. Each row starts with a single TESS observation of a different star.")
    c1,c2,c3=st.columns(3)
    c1.metric("Distinct stars",f"{a.tic.nunique():,}")
    c2.metric("Initial review list",int(a.review.sum()))
    c3.metric("New planets confirmed",0)
    st.info("Review means a dip passed the first screens. Known binaries, stellar variability, contaminated light and instrument effects can pass. A period is a timing estimate, never a planet probability.")
    t=st.text_input("Find a TIC number",placeholder="Try 267667621 or 98931792").strip().upper().removeprefix("TIC").strip()
    c1,c2=st.columns(2)
    mode=c1.selectbox("Show",["All stars","Initial review list","Alternating depths","Midway dip","Too few events"])
    pipeline=c2.selectbox("Data source",["Both","QLP","SPOC"])
    if t:
        a=a[a.tic.astype(str)==t]
    if mode=="Initial review list":a=a[a.review]
    elif mode!="All stars":a=a[a.event_check==mode.lower()]
    if pipeline!="Both":a=a[a.pipeline==pipeline]
    cases={
        "380695355":("4.954857","S38 and S64 favor light lost about 13 arcseconds south, near TIC 380695326. In S37 the position is ambiguous. The neighbor could explain the wide-aperture dip if about 17% of its light disappeared. The host is unresolved."),
        "412460614":("2.896925","S61 and S87 favor the target. S88 favors TIC 745877716, only 1.51 arcseconds away. Either star could supply the missing light. Observations with finer spatial resolution are needed.")
    }
    if len(a)==1:
        row=a.iloc[0]
        if row.tic==267667621:st.warning("False positive in the Kepler catalog. The review flag records only the initial screening result.")
        st.subheader(f"TIC {int(row.tic)}")
        st.write(f"Single-sector period in S{int(row.sector):02d} **{row.period_days:.7f} days**. Event check / {row.event_check}.")
        visits=pd.read_csv(Path(__file__).with_name("followup34.csv"))
        found=visits[visits.tic==row.tic]
        if len(found):
            v=found.iloc[0]
            if pd.notna(v.sector):
                st.write(f"Period used to predict S{int(v.sector):02d} **{v.days:.7f} days**. This fit excluded the test sector.")
                if v.events>0:
                    st.info(f"**{v.verdict.capitalize()}** in S{int(v.sector):02d}. {int(v.positive)} of {int(v.events)} measured events were dimmer. Mean depth {v.depth_ppm:,.0f} ppm.")
                else:st.info("No usable events at the predicted times in the test sector.")
            else:st.info("No separate usable QLP sector was available for a prediction.")
            st.caption(f"Repeated dip in {int(v.QLP_hits)} of {int(v.QLP)} QLP observations and {int(v.SPOC_hits)} of {int(v.SPOC)} SPOC observations. Counts include fit sectors. The pipelines can use the same exposure.")
            if row.gaia_warning=="match":st.warning("A nearby Gaia binary matches this period or a simple multiple. Check its position before interpreting the signal.")
            download(found,"TIC"+str(int(row.tic))+"-followup.csv")
        st.caption("1 matching star. The survey row below reports the single-sector fit.")
    elif len(a)>1:st.caption(f"{len(a):,} matching stars. Scroll the table sideways for catalog flags. The download contains the filtered rows.")
    if len(a):
        st.dataframe(a,hide_index=True,height=min(420,40+36*len(a)),column_config={
            'tic':st.column_config.NumberColumn('TIC',format='%d'),
            'period_days':st.column_config.NumberColumn('Period (days)',format='%.7f'),
            'depth_ppm':st.column_config.NumberColumn('Depth (ppm)',format='%.1f')})
        download(a,'TESS-v34-selection.csv')
    elif t in cases:
        period,note=cases[t]
        st.subheader(f"TIC {t} / {period} days")
        st.info("Separate pixel investigation outside the 10,000-star survey. "+note)
    else:st.warning("No match. Clear filters or use Observation explorer for other stars.")
    st.subheader("What can fool the search?")
    st.write("**TIC 320913313** has similar dips about every 2.7346 days. A [binary catalog](https://tessebs.villanova.edu/320913313) lists an orbit twice as long. Two eclipses can look like two orbits.")
    st.write("**TIC 98931792** showed a dip near 1.917 days in four QLP observations. The same prediction failed in two SPOC reductions. The strongest dimming pixel in S41 lands 5.2 arcseconds from a Gaia eclipsing binary with a matching period. Contamination is the leading explanation.")
    st.image(str(Path(__file__).with_name("missing_light.png")),width="stretch")
    st.caption("A and B use the same detector pixels. Panel B shows what vanishes during the predicted dips. Panel C compares two equal-sized regions at those times.")
    st.write("**TIC 267667621** is [KOI-258.01](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-258). Kepler flagged this 4.157439-day signal as a stellar-eclipse false positive. See Adaptive v3.5 for the second dip and five TESS pixel maps.")
    with st.expander("How to interpret the table"):
        st.write("The first 2,000 targets use SPOC and the additional 8,000 use QLP. One identifier was retained per group of positions linked within one arcsecond. Selection rules differ. The two groups cannot be used to compare planet occurrence. Each fit uses measured samples only.")
        st.write("Period and depth describe the selected box in one sector. A negative depth is a brightening at the predicted times. Wide signals skip the timing fit. Score is a depth-to-error ratio. The review flag requires the original event screen, the wave test and a repeated dip after the timing check.")
        st.write("The planet flag compares the initial schedule with nearby NASA planet and TOI periods, including common multiples. Prior TCE means an earlier pipeline alert on the TIC, possibly at another period. Binary catalog checks are selective. Gaia warnings compare the signal with published binary periods within 150 arcseconds, allowing multiples and a 0.5% tolerance. The additional sector test uses a separately refined schedule, so its period can differ from the single-sector period. An empty result cannot establish novelty.")
        st.markdown("[TESS QLP data](https://archive.stsci.edu/hlsp/qlp)  /  [MAST](https://mast.stsci.edu/)  /  [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)")
    st.caption("Survey rows are saved measurements. To run a new analysis, load the TIC and its sectors in Observation explorer first.")
    st.button("Open Observation explorer",on_click=go,args=("Observation explorer",))
