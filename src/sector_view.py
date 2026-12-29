"""Interactive multi-sector workspace."""
from pathlib import Path
import streamlit as st
import pandas as pd
import numpy as np
from . import plots
from .sectors import stack,combine,group_for,analyze,refine,joint_seed,signature

def render(meta,col,strict,minutes,refs,download,graph):
    files=group_for(meta)
    st.caption(f"Matched observations · TIC {meta['tic']} · {meta['pipeline']} · {meta['cadence_s']:g} s · {col}")
    st.caption("This comparison groups loaded visits for one star with the same pipeline and cadence. Other visits are available separately under Observation.")
    sectors=st.multiselect("Sectors to compare",list(files),default=list(files))
    if not sectors:
        st.info("Choose at least one sector.")
        return
    sectors=sorted(sectors)
    data,samples=stack([files[k] for k in sectors],col,strict,minutes)
    x=combine(samples)
    a,b,c,d=st.columns(4)
    a.metric("Sectors",len(sectors))
    b.metric("Retained samples",f"{data.kept.sum():,}")
    c.metric("Time span",f"{np.ptp(x.t):,.1f} d")
    d.metric("Search samples",f"{len(x.t):,}")
    st.caption("Each sector is normalized and binned separately. Coverage is computed within that sector. Time between visits is excluded from the coverage figures and preserved in the joint search.")
    coverage=data[["sector","kept","coverage","hours_lost","gaps","first_BTJD","last_BTJD"]].copy()
    coverage["coverage"]=(coverage.coverage*100).round(2)
    st.dataframe(coverage.rename(columns={"coverage":"coverage (%)"}),hide_index=True)
    download(data,"observations.csv")
    with st.expander("Inspect observations on one absolute time axis"):
        fig=plots.chart("Time · BTJD","Relative flux")
        for k,v in samples.items():
            fig.add_scattergl(x=v.t,y=v.y,mode="markers",name=f"S{k}",marker=dict(size=3,opacity=.55))
        graph(fig)
    sig=signature(data)
    state=st.session_state
    if state.get("sector_signature")!=sig:
        state.sector_signature=sig
        state.sector_fits=None
        state.sector_joint=None
        root=Path("reports/sectors")
        if all((root/f).exists() for f in ("observations.csv","fits.csv","joint.csv")):
            cached=pd.read_csv(root/"observations.csv")
            if signature(cached)==sig:
                state.sector_fits=pd.read_csv(root/"fits.csv")
                state.sector_joint=pd.read_csv(root/"joint.csv")
                state.sector_range=(.7,3.)
    st.subheader("Independent sector searches")
    with st.form("individual"):
        a,b=st.columns(2)
        lo=a.number_input("From · days",.4,29.,.7,key="multi_low")
        hi=b.number_input("To · days",.41,30.,3.,key="multi_high")
        methods=st.multiselect("Run on each selected sector",["BLS","TLS","Segment"],default=["BLS","Segment"])
        start=st.form_submit_button("Search each sector")
    if start:
        if not methods or lo>=hi:
            st.warning("Choose a method and an increasing range.")
            return
        bar=st.progress(0.)
        state.sector_fits=analyze(samples,lo,hi,methods,bar.progress)
        state.sector_range=(lo,hi)
        state.sector_joint=None
    fits=state.sector_fits
    if fits is not None:
        st.caption(f"Last completed scan · {state.sector_range[0]} to {state.sector_range[1]} d. Each row is an automatic peak. See the error column for failed fits.")
        if "period_d" in fits:
            fig=plots.chart("TESS sector","Period · days",315)
            for method,group in fits.groupby("method"):
                fig.add_scatter(x=group.sector.astype(str),y=group.period_d,mode="markers",name=method,marker_size=9)
            fig.update_xaxes(type="category",categoryorder="array",categoryarray=[str(k) for k in sectors])
            for r in refs.itertuples():
                if r.source=="ps" and np.isfinite(r.period_d) and fits.period_d.min()*.95<r.period_d<fits.period_d.max()*1.05:
                    fig.add_hline(y=r.period_d,line_dash="dot",line_color=plots.GOLD,annotation_text=r.object)
            graph(fig)
        st.dataframe(fits,hide_index=True)
        download(fits,"sector_fits.csv")
    if len(samples)<2:
        st.info("Choose at least two sectors for a joint fit. Download new products in Observation explorer.")
        return
    st.subheader("Joint period refinement")
    st.caption("Fit a narrow period range using all selected observations on their original time axis. The suggested center is the median independent BLS peak. Widely separated sectors can admit several possible cycle counts. Examine each sector before accepting a peak.")
    try:
        suggested=joint_seed(fits) if fits is not None else None
    except ValueError:
        suggested=None
    with st.form("refinement"):
        a,b=st.columns(2)
        center=a.number_input("Center · days",value=suggested,format="%.8f",placeholder="Run independent BLS or enter a period")
        width=b.number_input("Half-width · days",.00001,.1,.0015,format="%.5f",step=.0001)
        submit=st.form_submit_button("Fit across sectors",type="primary")
    if submit:
        state.sector_joint=None
        if center is None:
            st.warning("Enter a period center.")
        else:
            joint=refine(samples,center,width)
            joint["center_d"]=center
            joint["half_width_d"]=width
            state.sector_joint=joint
    joint=state.sector_joint
    if joint is not None:
        f=joint.iloc[0]
        st.metric("Joint BLS period",f"{f.period_d:.8f} d")
        graph(plots.folded(x,f))
        st.dataframe(joint,hide_index=True)
        st.caption("Hidden events include predicted cycles between sectors. The grid step describes numerical resolution. TLS is reported independently per sector. A joint peak is not a confirmation.")
        download(joint,"joint.csv")
    extra=Path("reports/sectors/extra-summary.csv")
    if meta["tic"]==100100827 and extra.exists():
        with st.expander("Saved follow-up · 32 synthetic injections across eight additional WASP-18 sectors"):
            st.caption("Fixed example, independent of current selection. Four pairs per sector in 29, 30, 69, 96 and 103–106. S/N cutoff 7. The real background still produces many alerts. No evidence of an advantage for Segment.")
            summary=pd.read_csv(extra)
            st.dataframe(summary,hide_index=True)
            st.bar_chart(summary.set_index("method")[["completeness","FPR","FDR"]],stack=False)
            download(summary,"extra-summary.csv")
            download(pd.read_csv(extra.parent/"extra-trials.csv"),"extra-trials.csv")
