"""Browse the frozen external validation without refitting."""
from pathlib import Path
import pandas as pd
import streamlit as st
from . import plots
from .archive import load
from .processing import prepare
import numpy as np
ROOT=Path("reports/phase14")

OPTIONS={"Gap between dips":"between","Gap across a dip":"partial",
         "Gap + 750 ppm jump":"step750","Gap + 1,500 ppm jump":"step1500"}

def render(graph,download):
    st.subheader("Does a brightness jump change the result?")
    st.write("We added a repeating 350 ppm dip to 50 real TESS light curves from Sector 5. Each star has a second copy without the dip. A control alert means the detector raised a flag on that second copy.")
    st.caption("One part per million (ppm) is one millionth of the star’s normal brightness. The missing interval lasts 90 minutes. The extra jumps are simulated.")
    choice=st.radio("Change the experiment",list(OPTIONS),index=1,horizontal=True,key="condition")
    sc=OPTIONS[choice]
    if not (ROOT/"windows.csv").exists():
        st.warning("The experiment tables are missing. Restore reports/phase14 from the project ZIP.")
        return
    df=pd.read_csv(ROOT/"windows.csv")
    d=df[df.scenario==sc].copy()
    d["controls"]=d.FP_control+d.TN
    if d.failed_runs.sum():
        st.warning("TLS returned no valid peak in "+str(int(d.failed_runs.sum()))+" searches here. Missing fits are excluded. The chart shows counts only. Check the valid totals before comparing methods.")
    fig=plots.chart("","Count of valid outcomes",335)
    for key,name,tint in [("TP","Found",plots.MINT),("FP_control","Control alerts",plots.GOLD)]:
        fig.add_bar(x=d.method,y=d[key],name=name,marker_color=tint,text=d[key],textposition="outside")
    fig.update_yaxes(range=[0,57])
    fig.update_layout(barmode="group")
    graph(fig)
    st.write("Look for a tall green bar and a short orange bar. Compare **Local GLS** with **Unsplit GLS** to see what changes when the two sides of the gap get separate fitted lines. Each method keeps its own Sector 2 threshold.")
    st.dataframe(d[["method","TP","valid_injections","FP_control","controls","wrong_alerts","median_depth_error"]].round(1).rename(columns={
        "method":"Search","valid_injections":"Valid injections","controls":"Valid controls","TP":"Found","FP_control":"Control alerts","wrong_alerts":"Wrong injection alerts",
        "median_depth_error":"Median absolute depth error (ppm)"}),hide_index=True)
    with st.expander("See one star",expanded=True):
        stars=pd.read_csv(ROOT/"stars.csv")
        tic=st.selectbox("TESS catalog number",stars.tic.tolist(),key="case_tic")
        fig=plots.chart("Hours from the selected transit","Brightness relative to 1 (ppm)",310)
        with np.load(ROOT/"events.npz",allow_pickle=False) as tiles:
            for kind in ["control","injection"]:
                t,y=tiles[f"{tic}_{sc}_{kind}"]
                inject=kind=="injection"
                fig.add_scatter(x=t,y=y,mode="markers",name="With dip" if inject else "Control",
                marker=dict(size=6 if inject else 10,color=plots.MINT if inject else plots.GOLD))
        fig.add_vrect(x0=-1.2,x1=1.2,fillcolor=plots.MINT,opacity=.10,line_width=0)
        if sc!="between": fig.add_vrect(x0=-.75,x1=.75,fillcolor=plots.GOLD,opacity=.20,line_width=0)
        graph(fig)
        st.caption("Green shading marks the true 2.4-hour event. Gold shading marks added missing time. In the first condition the gap is outside this view. Overlapping points have identical brightness.")
        rows=pd.read_csv(ROOT/"outcomes.csv")
        r=rows[(rows.tic==tic)&(rows.scenario==sc)&(rows.kind=="injection")]
        st.write(f"True period {r.true_period.iloc[0]:.5f} days · added jump {r.step_ppm.iloc[0]:+,} ppm. All searches use the whole light curve.")
        st.dataframe(r[["method","period_d","depth_ppm","alert","recovered","error"]].assign(alert=r.alert.where(r.error.isna()),recovered=r.recovered.where(r.error.isna())).round(5),hide_index=True)
    with st.expander("Evidence and uncertainty"):
        st.write("The same 50 stars appear in every condition. The 2,800 searches share data. Paired comparisons resample stars, with differences measured as Local GLS minus the reference. The exploratory intervals have no correction for multiple comparisons.")
        pairs=pd.read_csv(ROOT/"paired.csv")
        st.dataframe(pairs[pairs.scenario==sc].round(4),hide_index=True)
        download(df,"windows.csv")
        download(pairs,"paired.csv")
        download(rows,"outcomes.csv")
    st.subheader("Prepare your talk")
    st.caption("Explain how the control alerts change when the brightness jumps across a gap.")
