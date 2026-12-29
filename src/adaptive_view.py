import numpy as np
import pandas as pd
import streamlit as st
from .adaptive2 import refit,window
from .processing import Series

def demo():
    with st.expander("Try a simulated gap · Adaptive v2"):
        st.write("This example removes 90 minutes from a simulated dip. Change the brightness jump to see how much the model adjusts. Your real observation stays unchanged.")
        jump=st.slider("Brightness jump after the gap (ppm)",-1500,1500,1000,100)
        t=np.arange(-37,38)/144.
        t=t[np.abs(t-1/24)>.75/24]
        width=2.5/24
        h=np.clip((width/2+1/288-np.abs(t))*144,0,1)
        y=1+(np.random.default_rng(45).normal(0,160,len(t))-350*h+jump*(t>1/24))*1e-6
        z=Series(t,y,np.full(len(t),160e-6),1/144)
        v=window(z,0,width,2.5*width,0.,1.)
        a,b,c=st.columns(3)
        a.metric("Injected depth","350 ppm")
        b.metric("One trend",f"{v['one_ppm']:.0f} ppm")
        c.metric("Adaptive v2",f"{v['depth_ppm']:.0f} ppm")
        st.caption(f"Step weight {v['weight']:.0%} · Fixed simulated noise. One example does not establish accuracy.")

        st.caption("For a real example, select sector 69 and WASP-18 (TIC 100100827), then run the default search.")
        st.markdown("**Independent depth test · 100 stars**")
        st.write("With timing fixed, we added 350 ppm dips and removed 90 minutes per case. Half the main test weight was on no added jump and half on jumps of ±1,000 ppm. Lower errors are better.")
        st.dataframe(pd.DataFrame({"Depth error (ppm)":["Main mix","No jump","±1,000 ppm","±500 ppm check"],"One trend":[261.3,142.8,370.1,213.3],"Separate trends":[173.2,173.2,173.2,173.2],"Adaptive v1":[169.9,148.5,178.7,158.6],"Adaptive v2":[151.6,146.0,180.9,167.5]}),hide_index=True)
        st.caption("Median across stars of per-star mean absolute errors. The estimated main gain over v1 was 18.3 ppm (95% paired bootstrap interval −15.8 to 36.0). The advantage is uncertain. This experiment tests depth measurement only.")

def panel(x,f,download):
    st.subheader("Adaptive depth check")
    st.caption("Adaptive v2 uses the selected period, midpoint and duration. It fits each event locally and allows brightness to jump across gaps longer than one hour while keeping a common slope within the event.")
    rows=refit(x,f["period_d"],f["epoch_BTJD"],f["duration_h"]/24)
    if not rows:
        st.info("No event had enough data to fit both the dip and the surrounding brightness.")
        return
    z=pd.DataFrame(rows)
    weights=z.scale_ppm**-2
    avg=lambda key:np.average(z[key],weights=weights)
    count=int((z.gaps>0).sum())
    a,b,c=st.columns(3)
    a.metric("One trend per event",f"{avg('one_ppm'):,.0f} ppm")
    b.metric("Adaptive v2",f"{avg('depth_ppm'):,.0f} ppm")
    c.metric("Events with gaps",f"{count} / {len(z)}")
    if count==0:
        st.caption("No usable event straddles a long gap. Both local estimates therefore agree.")
    else:
        st.caption("A higher step weight allows a larger level change. It does not measure the probability of a planet.")
    st.caption("The folded plot and main report retain the search fit. This check averages usable events with the same precision weights for both columns. Negative depth means brightening.")
    with st.expander("Inspect event depths and download CSV"):
        z.insert(0,"method",f["method"])
        z.insert(1,"period_d",f["period_d"])
        st.dataframe(z,hide_index=True)
        st.caption("Midpoints use BTJD. Scale is a working uncertainty for weighting, conditional on the fitted weight. Low-coverage or degenerate windows are omitted.")
        download(z,"adaptive-events.csv")
