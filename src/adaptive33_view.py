"""One-sector adaptive search. Only save outputs for the active session."""
import numpy as np
import pandas as pd
import streamlit as st
from . import plots
from .processing import bin_time, phase

def evaluate(x,lo,hi):
    from .v33_validation import analyze
    from .aliases33 import refine
    from .spectra33 import backend
    if len(x.t)<100 or np.ptp(x.y)==0 or not np.all(np.isfinite(x.y)):
        raise ValueError("Choose an observation with at least 100 usable brightness measurements and nonzero variation.")
    if not .4<=lo<hi<=min(12,np.ptp(x.t)/2):
        raise ValueError("Use a positive search range within the limit shown above.")
    original=analyze(x,lo,hi,reference=False)
    result,trials=refine(x,original,lo,hi)
    p,t,d=result['period'],result['epoch'],result['width']
    inside=np.abs(phase(x.t,p,t))<=.5*d
    count=len(np.unique(np.rint((x.t[inside]-t)/p)))
    result.update(sampled_events=count,backend=backend)
    return result,trials

def render(bx,key,meta,graph,download,trouble):
    st.subheader("Adaptive v3.3")
    st.write("Look for repeating dips, fit stellar waves outside the dips, then check whether every second or third dip was missed.")
    x=bin_time(bx,10)
    limit=min(12.,np.floor(np.ptp(x.t)*50)/100)
    if x.step>1/96+1.e-9 or limit<.6:
        st.info("Choose 10 or 15 minute bins and a longer observation. Native exposures must be 15 minutes or shorter. The other searches are available below.")
        return
    st.caption(f"One observation · {len(x.t):,} samples · {x.step*1440:.1f} min bins · maximum period {limit:.2f} days. Gaps stay empty.")
    with st.form('adaptive33'):
        a,b=st.columns(2)
        lo=a.number_input('Minimum period (days)',.4,12.,.55,.05,key='lo33')
        hi=b.number_input('Maximum period (days)',.41,12.,min(5.5,limit),.1,key='hi33')
        submitted=st.form_submit_button("Run Adaptive v3.3",type="primary")
    state=st.session_state
    if submitted:
        state.pop('result33',None)
        try:
            with st.spinner('Checking periods and stellar variability…'):
                result,trials=evaluate(x,lo,hi)
                state.result33=(key,lo,hi,result,trials)
        except Exception as exc:
            trouble(exc)
    if 'result33' not in state or state.result33[0]!=key:return
    _,low,high,r,trials=state.result33
    st.caption(f"Last completed v3.3 run · {low:.2f}–{high:.2f} days · {r['backend']}")
    cols=st.columns(3)
    cols[0].metric('Selected period',f"{r['period']:.6f} d")
    cols[1].metric('Sampled events',r['sampled_events'])
    cols[2].metric('Fitted waves',r['mode_count'])
    notes={'transit-like':'The dip survived the wave fit. Check other sectors and nearby stars before interpreting it.',
           'oscillation-like':'Much of the dip disappeared after fitting waves. Stellar variability may explain it.',
           'uncertain':'The remaining dip is inconclusive. Check the observation gaps and compare other sectors.'}
    st.info(f"**{r['label'].capitalize()}** · {notes[r['label']]} This test cannot confirm a planet.")
    if r['correction'] in ('shorten','lengthen'):
        st.write(f"**Period corrected** from {r['uncorrected_days']:.6f} to {r['period']:.6f} days. The predicted groups of events supported the change.")
    elif r['correction']!='keep':
        st.warning("A possible period multiple needs manual review. The search period was retained.")
    else:
        st.caption("No automatic factor-of-two or factor-of-three correction passed all checks.")
    if 'masked_ppm' in r:
        st.write(f"Local depth before fitting waves **{r['raw_ppm']:.0f} ppm** · after fitting **{r['masked_ppm']:.0f} ppm**. A depth of 1,000 ppm is a 0.1% decrease in light.")
        graph(plots.folded(x,dict(period_d=r['period'],epoch_BTJD=r['epoch'],duration_h=r['width']*24,depth_ppm=r['raw_ppm'])))
        st.caption("Observed brightness folded at the selected period. Gold marks the estimated duration. The pink line shows the local depth before fitting waves.")
    with st.expander('Period checks and limitations'):
        st.write(f"Leading unfiltered box period {r['previous']:.6f} d. Wave search period {r['uncorrected_days']:.6f} d. Final shape check · {r['status']}.")
        if trials:st.dataframe(pd.DataFrame(trials).drop(columns=['pivot'],errors='ignore'),hide_index=True)
        else:st.write("No eligible factor of two or three within the selected range.")
        st.write("Counts and depths are grouped by alternating or every third cycle. Each group needs three measured events. Unequal depths can signal an eclipsing binary. Missing coverage cannot rule out a dip.")
        st.caption("Experimental single-sector search. It does not locate the source of the dimming. The other methods and their reports run separately.")
    fields=dict(tic=meta['tic'],sector=meta['sector'],photometry=key[1],quality_zero=key[2],bin_minutes=x.step*1440,low_days=low,high_days=high)
    for k in ('previous','uncorrected_days','uncorrected_epoch','uncorrected_label','correction','period','epoch','width','sampled_events','label','status','mode_count','frequencies','raw_ppm','masked_ppm','masked_score','backend'):
        fields[k]=r.get(k)
    download(pd.DataFrame([fields]).rename(columns={'previous':'box_period_days','period':'selected_days','width':'duration_days','epoch':'epoch_BTJD','frequencies':'cycles_per_day'}),f"v33-{meta['tic']}-S{meta['sector']}.csv")
