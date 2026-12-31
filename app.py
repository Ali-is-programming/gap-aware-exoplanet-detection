import streamlit as st
from pathlib import Path
import logging
st.set_page_config(page_title="Gap-aware exoplanet detection",page_icon="🪐", layout="wide")
from src.workspace import workspace,reference
s=st.session_state
for widget in ("active","photometry","quality_filter","bins"):
    if widget in s:
        s[widget]=s[widget]
st.markdown("""<style>
.block-container{padding-top:4rem;max-width:1460px}
[data-testid=stMetric]{background:#132236;border:1px solid #233951;border-radius:12px;padding:12px 16px}
[data-testid=stMetricValue]{font-size:1.55rem}
h1,h2,h3{letter-spacing:-.035em}
.eyebrow{color:#63d7c9;letter-spacing:.18em;font:bold 12px monospace}
</style>""",unsafe_allow_html=True)
pages=["Dashboard","Observation explorer","Light curves","Observation gaps","Transit detection","Model laboratory","Injection & recovery","Literature","Scientific reports","Sector comparison","Start here","Research results","Phase 13 · Local model","Phase 14 · 50 stars"]
navigation = [pages[10],"Adaptive v3.7","Adaptive v3.6","Adaptive v3.5","Adaptive v3.4","10,000-star survey","Planet hunter","500-star validation",pages[13],pages[12],pages[0],pages[1],pages[2],pages[3],pages[4],pages[9],pages[6],pages[8],pages[11],pages[5],pages[7]]
def open_section():
    s.page = s.section_picker

with st.sidebar:
    st.markdown('<div class="eyebrow">TESS  /  RESEARCH</div>',unsafe_allow_html=True)
    st.subheader("Gap-aware exoplanet detection")
    st.caption(f"{len(navigation)} sections · Scroll here for more")
    page=st.radio("Workspace",navigation,label_visibility="collapsed",key="page")
    st.divider()
    st.caption("Public app · TESS photometry")
    st.caption("Download your work before leaving. Files from this session are temporary.")
    st.markdown("[MAST](https://mast.stsci.edu/)  ·  [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)")
# Mirror sidebar navigation, including programmatic jumps from the guided searches.
if s.get("section_picker") != page:
    s.section_picker = page
heading, picker = st.columns([3, 2], vertical_alignment="center")
with heading:
    st.markdown('<div class="eyebrow">GAP-AWARE EXOPLANET DETECTION</div>',unsafe_allow_html=True)
    st.title(page)
with picker:
    st.selectbox(f"Go to section · {len(navigation)} pages", navigation,
                 key="section_picker", on_change=open_section)
import json
import numpy as np
import pandas as pd
from src import archive,plots,validation
from src.processing import prepare,bin_time,gaps,table,events
from src.detection import detect
from src.literature import QUESTION,studies
from src.experiments import Design,run,summarize

def trouble(exc):
    logging.exception("Workspace")
    if isinstance(exc,ValueError):
        st.error(str(exc))
    else:
        st.error("Unable to complete that operation. Check the selection or try the bundled examples if the archive is unavailable.")

def download(df,name):
    st.download_button("↓ "+name,df.to_csv(index=False).encode("utf-8-sig"),name,"text/csv")

def graph(fig):
    st.plotly_chart(fig,theme=None,width="stretch",config={"displaylogo":False,"toImageButtonOptions":{"scale":2}})

def show_experiment(df):
    stats=summarize(df)
    st.dataframe(stats,hide_index=True)
    st.bar_chart(stats.set_index("method")[["completeness","FPR","FDR"]],stack=False,height=260)
    st.caption("FPR is the control alert fraction. FDR includes unmatched alerts. Error medians use every valid injected fit. Intervals are approximate Wilson limits. Empty denominators are blank.")
    st.dataframe(df,hide_index=True,height=260)
    download(df,"trials.csv")
    download(stats,"summary.csv")

from src.guide import lesson,findings,go
if page=="10,000-star survey":
    from src.survey34 import survey
    survey(download,go)
    st.stop()
if page in ("Planet hunter","500-star validation"):
    from src.research_view import hunt,board
    (hunt if page=="Planet hunter" else board)(graph,download)
    st.stop()
if page==pages[13]:
    from src.validation_view import render
    render(graph,download)
    st.stop()
if page==pages[12]:
    from src.phase_view import render
    render(graph,download)
    st.stop()
if page==pages[10]:
    st.button("Open Adaptive v3.7",on_click=go,args=("Adaptive v3.7",),type="primary")
    st.button("Open Adaptive v3.6",on_click=go,args=("Adaptive v3.6",))
    st.button("Open Adaptive v3.5",on_click=go,args=("Adaptive v3.5",))
    st.button("Open Adaptive v3.4",on_click=go,args=("Adaptive v3.4",))
    st.button("Open Adaptive v3.3 · Transit detection",on_click=go,args=("Transit detection",))
    st.button("Browse the 10,000-star survey",on_click=go,args=("10,000-star survey",))
    lesson(graph)
    st.stop()
if page==pages[11]:
    findings(download)
    st.stop()

if page==pages[7]:
    st.write(QUESTION)
    lit=studies()
    for r in lit.itertuples():
        with st.expander(f"{r.year}   ·   {r.authors}   ·   {r.title}"):
            st.caption(f"{r.source}   /   {r.type}")
            st.write(r.contribution,r.application,r.limit)
            st.markdown(f"[Read source]({r.url})")
    download(lit,"literature.csv")
    st.markdown("[Lightkurve search](https://lightkurve.github.io/lightkurve/reference/api/lightkurve.search_lightcurve.html) · [Astropy BLS](https://docs.astropy.org/en/stable/timeseries/bls.html) · [NASA TAP](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)")
    st.stop()
if page==pages[5]:
    st.info(QUESTION)
    for part in Path("MODEL.md").read_text(encoding="utf8").split("\n## "):
        if part.startswith("#"):
            st.markdown(part.split("\n",1)[1])
        else:
            heading,body=part.split("\n",1)
            with st.expander(heading,expanded="Experimental" in heading):
                st.markdown(body)
    st.stop()
if page==pages[1]:
    st.caption("Search MAST for SPOC, TESS-SPOC and QLP light curves. Set the sector to 0 for all available visits. Download a product to add it to Observation.")
    st.caption("The public version uses Astroquery. Up to ten extra products can be added in each session.")
    with st.form("search"):
        a,b=st.columns([3,1])
        target=a.text_input("TIC number",f"TIC {s.get('target_hint',100100827)}",max_chars=16)
        sector=b.number_input("Sector · 0 for all",0,9999,0)
        if st.form_submit_button("Search MAST",type="primary"):
            s.pop("products",None)
            try:
                with st.spinner("Looking up TESS light curves…"):
                    s.products=archive.search(target,sector or None)
            except Exception as exc:
                trouble(exc)
    if "products" in s:
        if not s.products:
            st.warning("No matching light curves. Check the TIC or remove the sector filter.")
        else:
            found=sorted({p["sector"] for p in s.products})
            st.write(f"**{len(found)} sectors for TIC {s.products[0]['target']}** · " + ", ".join(map(str,found)))
            st.dataframe([{k:v for k,v in p.items() if k not in ("handle","uri")} for p in s.products])
            choice=st.selectbox("Product",s.products,format_func=lambda p:f"S{p['sector']:02} · {p['pipeline']} · {p['seconds']:g} s · {p['product']}")
            if st.button("Download selected FITS",type="primary"):
                try:
                    with st.spinner("Checking FITS headers and caching the original…"):
                        s.selected=archive.fetch(choice)
                        s.active=s.selected
                        s.pop("sector_filter",None)
                    st.success("Ready. Open Light curves for the raw and processed samples.")
                except Exception as exc:
                    trouble(exc)

files=archive.cached()
if not files:
    st.info("Open Observation explorer and search for TIC 100100827 in sector 2 to start with WASP-18.")
    st.stop()
if s.get("selected") not in files:
    s.selected=next((p for p in files if "s0002-0000000100100827-" in p.name),files[0])
# Read only the small metadata files when constructing the menu.
catalog={p:json.loads(p.read_text(encoding="utf8")) for p in files}
available=sorted({m["sector"] for m in catalog.values()})
files.sort(key=lambda p:(catalog[p]["sector"],catalog[p]["tic"]!=100100827,catalog[p]["tic"],catalog[p]["pipeline"],catalog[p]["cadence_s"]))
def label(path):
    m=catalog[path]
    name={233823679:"TOI-4478",100100827:"WASP-18",402026209:"WASP-4",22529346:"WASP-121"}.get(m['tic'],"")
    return f"S{m['sector']:02} · TIC {m['tic']} · {name+' · ' if name else ''}{m['pipeline']} · {m['cadence_s']:g} s"

def focus_sector():
    sec=s.sector_filter
    if sec and s.get("active") not in [p for p in files if catalog[p]["sector"]==sec]:
        # Keep the same star when it also has a visit in the requested sector.
        matches=[p for p in files if catalog[p]["sector"]==sec]
        old=catalog.get(s.get("active"),{})
        s.active=next((p for p in matches if catalog[p]["tic"]==old.get("tic")),matches[0])
        s.selected=s.active

with st.sidebar:
    if s.get("active") not in files:
        s.active=s.selected
    if s.get("sector_filter") not in (None,0,catalog[s.active]["sector"]):
        s.sector_filter=0
    st.caption(f"{len(files)} observations · {len(available)} sectors loaded")
    sec=st.selectbox("Filter by sector",[0]+available,key="sector_filter",on_change=focus_sector,
                     help="This filters all loaded stars. If the current star has no visit in that sector, another star is selected. Check the TIC before running a search.",
                     format_func=lambda n:f"Sector {n}" if n else "All loaded sectors")
    choices=[p for p in files if not sec or catalog[p]["sector"]==sec]
    chosen=st.selectbox("Observation",choices,format_func=label,key="active")
    s.selected=chosen
    current=catalog[chosen]
    visits=sorted({m["sector"] for m in catalog.values() if m["tic"]==current["tic"]})
    st.caption(f"TIC {current['tic']} · Loaded sectors " + ", ".join(map(str,visits)))
    if page!=pages[1]:
        st.button("Find more sectors in MAST",on_click=lambda: s.update(target_hint=current["tic"], page=pages[1]))
try:
    df,meta=archive.load(chosen)
except Exception as exc:
    trouble(exc)
    st.stop()
with st.sidebar:
    channels=archive.flux_options(df)
    if s.get("photometry") not in channels:
        s.photometry=channels[0]
    col=st.selectbox("Photometry",channels,key="photometry")
    s.setdefault("quality_filter",True)
    strict=st.checkbox("Use QUALITY = 0 only",key="quality_filter")
    minutes=st.selectbox("Search bins · minutes",[10,5,15,20,0],key="bins",format_func=lambda x:str(x) if x else "Native cadence")
if page==pages[1]:
    st.subheader("Cached observation")
    st.json(meta)
    st.markdown(f"[Original product at MAST]({meta['url']})")
    st.stop()
try:
    x,audit,idx=prepare(df,meta,col,strict)
    bx=bin_time(x,minutes)
except Exception as exc:
    trouble(exc)
    st.stop()
key=(meta["sha256"],col,strict,minutes)
if key!=s.get("data_key"):
    for k in ("analysis","experiment","report","result33","result34"):
        s.pop(k,None)
    s.data_key=key
if page==pages[3]:
    before=s.get("threshold",1.)
    s.threshold=st.number_input("Long interruption threshold · hours",0.01,240.,s.get("threshold",1.))
    if s.threshold!=before:
        s.pop("report",None)
gap,stats=gaps(x,s.get("threshold",1.))
if page=="Adaptive v3.7":
    from src.timing37_view import render as render37
    render37(meta,bx,col,strict,key,graph,download,trouble)
    st.stop()
if page=="Adaptive v3.6":
    from src.weak36_view import render as render36
    render36(meta,bx,col,strict,key,graph,download,trouble)
    st.stop()
if page=="Adaptive v3.5":
    from src.pixel35_view import render as render35
    render35(meta,bx,key,graph,download,trouble)
    st.stop()
st.caption(f"OBSERVED   /   {label(chosen)}   /   {col}   /   {meta['archive']}")
def metrics():
    for c,(name,val) in zip(st.columns(4),[
        ("Retained samples",f"{len(x.t):,}"),("Coverage",f"{stats['coverage']:.2%}"),
        ("Missing time",f"{stats['hours_lost']:.1f} h"),("Long gaps",stats["long_count"])]):
        c.metric(name,val)

analysis=s.get("analysis",{})
fits=analysis.get("fits",[])
ref_path=reference(meta["tic"])
refs=pd.read_csv(ref_path) if ref_path.exists() else pd.DataFrame()
methods=["BLS","TLS","Segment"]
from src.local_gls import VARIANTS
all_methods=methods+list(VARIANTS)

if page=="Adaptive v3.4":
    from src.adaptive34_view import render
    render(meta,bx,col,strict,key,graph,download,trouble)
    st.stop()
if page==pages[9]:
    from src.sector_view import render
    try:
        render(meta,col,strict,minutes,refs,download,graph)
    except Exception as exc:
        trouble(exc)
    st.stop()
if page==pages[0]:
    from src.sectors import group_for
    group=group_for(meta)
    def visit_sectors():
        s.page=pages[9]
    st.button(f"Compare {len(group)} cached sectors  →",on_click=visit_sectors,type="primary")
    st.caption("Sectors " + ", ".join(map(str,group))+" · Metrics below refer to the single selected observation.")
    metrics()
    st.subheader("Brightness over time")
    graph(plots.curve(x,gap))
    st.caption("Gold shading marks the 60 longest interruptions or all if fewer. Scroll or drag to explore. Double-click to reset.")
    a,b=st.columns([3,2])
    with a:
        st.subheader("Research question")
        st.write(QUESTION)
        st.caption("Start with Transit detection, then compare paired experiments in Injection & recovery.")
    with b:
        st.subheader("Active analysis")
        if fits:
            st.dataframe(pd.DataFrame(fits)[["method","period_d","depth_ppm"]],hide_index=True)
        else:
            st.write(f"{len(bx.t):,} points ready for a period search.")
            st.caption("No search has run for these settings in this session.")
        st.markdown(f"[View source FITS]({meta['url']})")
    if meta["tic"]==100100827 and meta["sector"] in (2,3):
        sample=Path("reports")/("test" if meta["sector"]==3 else "development")
        if (sample/"report.html").exists():
            with st.expander("WASP-18 b · saved example on this sector"):
                st.caption("Separate saved run · PDCSAP, quality zero, 10-minute bins. These figures are independent of your active settings.")
                st.dataframe(pd.read_csv(sample/"fits.csv")[["method","period_d","depth_ppm","duration_h"]],hide_index=True)
                st.write("The saved trials include synthetic transits. Many controls contain peaks close to the known period even after masking. No reliable improvement has been demonstrated.")
                st.download_button("Download example report",(sample/"report.html").read_bytes(),"WASP-18.html")
    with st.expander("What is a transit?"):
        st.write("A transit occurs when a planet passes in front of a star and blocks some of its light. TESS records repeated brightness measurements called a light curve. A dip can also come from an eclipsing binary, stellar activity or an instrument. A peak is a candidate for investigation.")

elif page==pages[2]:
    if meta["pipeline"]=="QLP":
        st.write(f"QLP supplies {col} and its uncertainties. This is detrended relative brightness from full-frame images.")
    else:
        st.write("SAP sums background-corrected pixel flux in an aperture. PDCSAP includes pipeline corrections for systematic effects. Compare both before interpreting a dip.")
    show=st.checkbox("Draw uncertainty bars")
    graph(plots.raw(df,col,meta["flux_unit"],show))
    st.latex(r"f_i=F_i/\mathrm{median}(F)")
    st.caption(f"Each retained flux and its uncertainty are divided by {audit['median']:.5g} {meta['flux_unit']}. One is the approximate baseline. Raw rows remain unchanged.")
    graph(plots.curve(x,gap))
    st.dataframe(pd.DataFrame([audit]),hide_index=True)
    st.write(f"After cleaning, {len(x.t):,} samples become {len(bx.t):,} search points. Inverse-variance means use only observed samples.")
    with st.expander("Measurements and bit flags"):
        st.caption("QUALITY is a bit mask of pipeline warnings. Zero means no flags are set. Non-finite values, nonpositive errors and duplicate times cannot enter a fit.")
        view=df.copy()
        view["retained"]=view.index.isin(idx)
        st.dataframe(view,hide_index=True)
        st.dataframe(df.QUALITY.value_counts().rename("rows"))
    download(df,"original.csv")
    download(table(x),"normalized.csv")
    download(table(bx),"search_input.csv")

elif page==pages[3]:
    metrics()
    graph(plots.window(x,gap))
    st.write(f"{len(gap)} interruptions · approximately {stats['missing_est']:,} missing samples within the retained span.")
    st.caption("A spacing above 1.5 nominal cadences counts as a gap. Lost time excludes one cadence. Coverage divides retained samples by retained plus estimated missing samples. Edges outside the usable span are unknown. Flagged and invalid rows can also create gaps. No interpolation.")
    st.dataframe(gap.sort_values("hours",ascending=False),hide_index=True)
    download(gap,"gaps.csv")
    for f in fits:
        with st.expander(f"{f['method']} · predicted events at native cadence"):
            st.dataframe(events(x,f["period_d"],f["epoch_BTJD"],f["duration_h"]/24),hide_index=True)

elif page==pages[4]:
    st.write("Search for repeated dips in the same processed observations. All peaks are automatic transit-like signals.")
    st.button("Combine sectors with Adaptive v3.6",on_click=go,args=("Adaptive v3.6",))
    st.button("Check the pixels with Adaptive v3.5",on_click=go,args=("Adaptive v3.5",))
    st.button("Predict another sector with Adaptive v3.4",on_click=go,args=("Adaptive v3.4",))
    from src.adaptive_view import panel,demo
    from src.adaptive33_view import render as run_adaptive
    run_adaptive(bx,key,meta,graph,download,trouble)
    st.subheader("Compare other search methods")
    st.caption("Run a search to see the Adaptive depth check for each signal, or try the example below.")
    demo()
    if s.pop("guided",False):
        with st.spinner("Measuring the interval between dips…"):
            fits,spectra,errors=detect(bx,.7,3.,["BLS"])
            analysis=dict(fits=fits,spectra=spectra,errors=errors,low=.7,high=3.,methods=["BLS"])
            s.analysis=analysis
            s.pop("report",None)
    def quick_report():
        s.page="Scientific reports"
        s.quick_report=True
    if fits:
        first=fits[0]
        st.info(f"{first['method']} fitted a possible dip every {first['period_d']:.5f} days. Estimated depth {first['depth_ppm']:.0f} ppm over {first['duration_h']:.2f} hours. Check for variability and contamination.")
        st.caption("The folded graph below places the dips on top of each other. Look for a dip near zero. Compare with the catalog at the bottom of this page.")
        st.button("Make my report",on_click=quick_report,type="primary")
    with st.form("period"):
        c,d=st.columns(2)
        lo=c.number_input("Shortest period · days",.4,29.,.7)
        hi=d.number_input("Longest period · days",.41,30.,3.)
        selected=st.multiselect("Methods",all_methods,default=["BLS","Segment"])
        st.caption("Phase 13 · Add Local GLS to fit a trend near each transit. Add Median BLS to check the effect of preprocessing alone.")
        st.caption(f"{len(bx.t):,} samples · upper period limit {np.ptp(bx.t)/2:.2f} d. TLS uses one worker and may take longer on first run.")
        if st.form_submit_button("Run transit search",type="primary"):
            with st.spinner("Searching observed times…"):
                fits,spectra,errors=detect(bx,lo,hi,selected)
                analysis=dict(fits=fits,spectra=spectra,errors=errors,low=lo,high=hi,methods=selected)
                s.analysis=analysis
                s.pop("report",None)
                st.rerun()
    for method,msg in analysis.get("errors",{}).items():
        st.error(f"{method} unavailable · {msg}")
    if fits:
        st.caption(f"Last search · {analysis['low']} to {analysis['high']} d. Depth is in parts per million. Width is the TLS package period uncertainty. Grid spacing is numerical resolution. S/N definitions differ.")
        st.dataframe(pd.DataFrame(fits),hide_index=True)
        download(pd.DataFrame(fits),"candidates.csv")
        f=st.selectbox("Inspect signal",fits,format_func=lambda m:m["method"])
        a,b,c,d=st.columns(4)
        a.metric("Period",f"{f['period_d']:.6f} d")
        b.metric("Depth",f"{f['depth_ppm']:,.0f} ppm")
        c.metric("Duration",f"{f['duration_h']:.2f} h")
        d.metric("Sampled events",f["sampled_events"])
        panel(bx,f,download)
        st.subheader("Folded on the candidate period")
        graph(plots.folded(bx,f))
        st.caption("Midpoints are aligned at zero. Gold marks the fitted window and medians. The pink line indicates the depth relative to unit flux.")
        graph(plots.curve(bx,gap,f))
        if "informative_events" in f:
            from src.phase_view import diagnostic
            diagnostic(bx,f,graph,download)
        p,v=analysis["spectra"][f["method"]]
        fig=plots.chart("Trial period · days",{"BLS":"BLS likelihood power","TLS":"TLS power","Median BLS":"Median-filtered BLS power","Segment":"Change in chi-square"}.get(f["method"],"Local squared S/N"))
        fig.add_scatter(x=p,y=v,mode="markers" if f["method"] in ("Segment","Local GLS","Unsplit GLS","Local WLS") else "lines",line_color=plots.MINT,name=f["method"])
        graph(fig)
        st.dataframe(events(bx,f["period_d"],f["epoch_BTJD"],f["duration_h"]/24),hide_index=True,height=200)
    with st.expander("How to compare methods"):
        st.write("BLS finds a periodic box by comparing in-transit and out-of-transit levels. TLS models the transit edges and stellar limb darkening. Segment refits BLS peaks with a separate level after a gap longer than one hour. Missing events can favor an alias. Depth precision assumes independent errors and a fixed template. See Model laboratory for the derivation.")
    st.subheader("NASA catalog comparison")
    if st.button("Fetch or refresh NASA TAP records"):
        try:
            refs=validation.catalog(meta["tic"],True)
            s.pop("report",None)
            if refs.empty:
                st.info("No records returned for this TIC.")
        except Exception as exc:
            trouble(exc)
    if not refs.empty:
        st.dataframe(refs,hide_index=True,column_config={"url":st.column_config.LinkColumn("Source")})
        st.caption("PS lists confirmed planets. TOI rows retain the follow-up disposition, including KP for known planet, PC for candidate and FP for false positive. A TIC match alone does not identify a peak.")
        if fits:
            comparison=validation.compare(fits,refs)
            st.dataframe(comparison,hide_index=True)
            download(comparison,"comparison.csv")
elif page==pages[6]:
    st.write("Inject synthetic trapezoids into copies of the selected observations. Each paired control receives the identical window and added noise, with no injected signal.")
    with st.form("design"):
        a,b,c=st.columns(3)
        role=a.selectbox("Observation role",["development","test"])
        seed=b.number_input("Seed",0,10000000,314)
        count=c.number_input("Trial pairs",2,6,2)
        lo=a.number_input("Search from · d",.4,29.,.7)
        hi=b.number_input("Search to · d",.41,30.,3.)
        cutoff=c.number_input("S/N threshold",0.,1000.,7.)
        period=a.number_input("Injection period · d",.41,29.,1.62)
        depth=b.number_input("Depth · ppm",1.,80000.,900.)
        duration=c.number_input("Duration · h",.25,12.,2.)
        noise=a.number_input("Extra noise · ppm",0.,20000.,300.)
        width=b.number_input("Gap width · h",0.,300.,6.)
        missing=c.slider("Random missing fraction",0.,.9,.1)
        location=a.selectbox("Gap location",["alternate","on transit","between","random"])
        matched=st.checkbox("Draw noise before masking to compare gap widths or on-transit vs between-transit runs at the same seed",True)
        vary=st.checkbox("Vary period up to ±20%, depth ±55% and duration ±25% around these settings",True)
        st.caption("Alternating gaps switch between a predicted event and mid-orbit. Very wide gaps may span several events. The random mask acts on the search samples.")
        mask=st.checkbox("Exclude a known signal in both copies",bool(fits))
        base=fits[0] if fits else {}
        mp=a.number_input("Known period · d",.01,1000.,base.get("period_d",1.),format="%.8f")
        me=b.number_input("Known epoch · BTJD",value=base.get("epoch_BTJD",float(x.t[0])),format="%.6f")
        mh=c.number_input("Mask width · h",.1,48.,3.2)
        st.caption("Mask defaults use the first search result if present. Verify against a known ephemeris before use. Controls can retain genuine astrophysical signals.")
        chosen_methods=st.multiselect("Compare",all_methods,default=["BLS","Segment"])
        st.caption("Practice runs use a common threshold. See Phase 13 for separately calibrated comparisons.")
        start=st.form_submit_button("Run paired trials",type="primary")
    if start:
        cfg=Design(count,seed,lo,hi,period,depth,duration,noise,width,location,missing,cutoff,vary,mp if mask else 0.,me,mh,matched)
        try:
            if not chosen_methods:
                raise ValueError("Choose a method.")
            roles=s.setdefault("roles",{})
            product_id=(meta["tic"],meta["sector"])
            if roles.get(product_id,role)!=role:
                raise ValueError("This target and sector already have another role in this session. Choose a separate sector or star.")
            bar=st.progress(0.)
            trials=run(bx,cfg,chosen_methods,lambda v:bar.progress(v))
            trials["product"]=meta["product"]
            trials["role"]=role
            trials["flux"]=col
            trials["bin_minutes"]=minutes
            trials["strict_quality"]=strict
            roles[product_id]=role
            s.experiment=trials
            s.pop("report",None)
            st.success("Trials are ready. Use the download buttons below to keep your results.")
        except Exception as exc:
            trouble(exc)
    if "experiment" in s:
        st.subheader("Last paired experiment · synthetic signals on real observations")
        show_experiment(s.experiment)
    st.caption("Recovery requires two sampled events, the stated S/N, period within 1% and a midpoint error below half the true duration. Select another sector or star before changing roles.")
elif page==pages[8]:
    st.write("Build a downloadable report from the current observation and the last completed runs for these settings.")
    st.caption(" · ".join([f"{len(fits)} candidates",f"{len(refs)} catalog records","paired trials included" if "experiment" in s else "no experiment attached"]))
    if st.button("Build report and data bundle",type="primary") or s.pop("quick_report",False):
        try:
            from src.reporting import export
            with st.spinner("Rendering figures and report…"):
                s.pop("report",None)
                s.report=export(meta,audit,x,bx,minutes,gap,stats,analysis,refs,s.get("experiment"),folder=workspace())
        except Exception as exc:
            trouble(exc)
    if "report" in s:
        folder=s.report
        st.success("Your report is ready. Save a copy before leaving this session.")
        a,b=st.columns(2)
        a.download_button("Download PDF report",(folder/"report.pdf").read_bytes(),"report.pdf","application/pdf",type="primary",width="stretch")
        b.download_button("Download all files",(folder/"bundle.zip").read_bytes(),"bundle.zip","application/zip",width="stretch")
        with st.expander("Individual files for analysis"):
            for f in sorted(folder.iterdir()):
                if f.suffix not in (".zip",".pdf"):
                    st.download_button("↓ "+f.name,f.read_bytes(),file_name=f.name,key=f.name)

