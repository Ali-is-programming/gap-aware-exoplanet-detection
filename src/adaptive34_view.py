"""Predict a transit in a different sector without fitting to that sector."""
import numpy as np
import pandas as pd
import streamlit as st
from . import plots
from .sectors import group_for,stack
from .adaptive33_view import evaluate
from .adaptive34 import fit,check
from .processing import bin_time

def field(tic):
    from astroquery.mast import Catalogs
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    coord=Catalogs.query_criteria(catalog='TIC',ID=str(tic))
    if len(coord)!=1:raise ValueError("MAST could not resolve this TIC.")
    center=SkyCoord(float(coord[0]['ra']),float(coord[0]['dec']),unit='deg')
    rows=Catalogs.query_region(center,radius=45*u.arcsec,catalog='TIC')['ID','ra','dec','Tmag'].to_pandas()
    rows['ID']=rows.ID.astype(str)
    rows['arcsec']=center.separation(SkyCoord(rows.ra,rows.dec,unit='deg')).arcsec
    if str(tic) not in set(rows.ID):raise ValueError("The target was absent from the MAST field.")
    return rows.sort_values('arcsec')

def budget(rows,tic,ppm):
    main=rows[rows.ID==str(tic)].iloc[0]
    out=rows[(rows.ID!=str(tic)) & (rows.arcsec>0)].drop_duplicates(["ra","dec"]).copy()
    ratio=10**(-.4*(out.Tmag-main.Tmag))
    out['required eclipse %']=100*ppm/1e6*(1+ratio)/ratio
    return out[['ID','arcsec','Tmag','required eclipse %']].round(3)

def render(meta,bx,col,strict,key,graph,download,trouble):
    sec=meta['sector'];tic=meta['tic']
    group=group_for(meta)
    others=sorted((s for s in group if s!=sec),key=lambda s:abs(s-sec))
    x=bin_time(bx,10)
    limit=min(12.,np.floor(np.ptp(x.t)*50)/100)
    st.write("**Can one observation predict the next dips?** Find a period, refine it using selected sectors, then check a separate sector at the predicted times.")
    st.caption("Quick demo  /  Select WASP-18 in S02, keep the defaults and run the test. WASP-18 b is a known planet.")
    with st.expander("Two real examples of possible contamination"):
        st.markdown("**TIC 380695355**  /  At 4.955 days, the missing light in S38 and S64 fits sources around 13 arcseconds south better than the target. More than one source lies there. S37 is ambiguous.\n\n**TIC 412460614**  /  At 2.897 days, S61 and S87 favor the target while S88 favors a neighbor just 1.51 arcseconds away. TESS alone has not resolved which star varies.")
        st.caption("Tested with TESS pixel files, calibrated camera response templates and Gaia positions. These examples are research notes, independent of your current selection.")
    if x.step>1/96+1.e-9 or limit<.60:
        st.info("Select 10 or 15 minute bins and a longer observation with native exposures no longer than 15 minutes.")
        return
    st.subheader(f"1. Find dips in S{sec:02d}")
    st.caption(f"TIC {tic}  /  {len(x.t):,} measurements  /  {x.step*1440:.1f} min bins  /  Gaps stay empty. Only matching pipeline and cadence are offered.")
    c1,c2=st.columns(2)
    lo=c1.number_input("Minimum period (days)",.4,12.,.55,.05,key="lo34")
    hi=c2.number_input("Maximum period (days)",.41,12.,min(5.5,limit),.1,key="hi34")
    st.subheader("2. Choose the prediction test")
    hold=None;train=[]
    if others:
        hold=st.selectbox("Test sector (excluded from all fits)",others,format_func=lambda s:f"S{s:02d}",index=1 if len(others)>1 else 0)
        allowed=[s for s in others if s!=hold]
        if allowed:
            train=st.multiselect("Extra sectors for period refinement",allowed,default=list(dict.fromkeys([allowed[len(allowed)//2],allowed[-1]])),max_selections=2,format_func=lambda s:f"S{s:02d}")
        st.caption("Keep the test sector separate. If you tune settings after seeing its result, use a fresh sector for the next test.")
    else:
        st.info("Only one sector is loaded. You can refine its period now. Use Observation explorer to load another sector of this star for a prediction test.")
    runkey=(key,lo,hi,tuple(train),hold)
    state=st.session_state
    if st.button("Run Adaptive v3.4",type="primary"):
        state.pop("result34",None)
        try:
            with st.spinner("Searching for dips, testing period multiples and checking event timing..."):
                seed,_=evaluate(x,lo,hi)
                if seed["width"]>=.25*seed["period"]:
                    st.warning("The dip spans at least a quarter of the period. This is too broad for the timing model. Inspect the wave fit in Transit detection or choose a different period range.")
                    return
                data={sec:x}
                if train:data.update(stack([group[s] for s in train],col,strict,x.step*1440)[1])
                model=fit(data,seed['period'],seed['epoch'],seed['width'])
                if hold is not None:data.update(stack([group[hold]],col,strict,x.step*1440)[1])
                rows=[]
                for s,series in data.items():
                    rec=check(series,model['period'],model['epoch'],model['width'])
                    initial=check(series,seed['period'],seed['epoch'],seed['width'])
                    rows.append(dict(sector=s,role="test" if s==hold else "fit",**rec,seed_score=initial['score']))
                state.result34=(runkey,seed,model,pd.DataFrame(rows),data[hold] if hold is not None else x)
        except Exception as exc:trouble(exc)
    if 'result34' not in state or state.result34[0]!=runkey:return
    _,seed,m,table,shown=state.result34
    last=table.iloc[-1]
    st.subheader("3. Read the evidence")
    a,b,c=st.columns(3)
    a.metric("Starting period",f"{m['seed_days']:.6f} d")
    b.metric("Selected period",f"{m['period']:.6f} d")
    c.metric("Change per orbit",f"{(m['period']-m['seed_days'])*86400:+.1f} s")
    st.caption(f"v3.3 wave check / {seed['label']}  /  Multiple check / {seed['correction']}  /  v3.4 / {m['action']}")
    if hold is None:st.warning("No separate test. The displayed dip was measured on the same data used to fit it.")
    else:
        st.info(f"**S{hold:02d} prediction / {last.verdict}**  /  {last.positive} of {last.events} usable windows show less light at the predicted time. The test sector did not change the period.")
    if any(table[table.role=="fit"].verdict!="repeated dip"):
        st.warning("At least one fit sector lacks a clean repeat. Treat this schedule as uncertain.")
    if hold is not None and last.verdict=="repeated dip" and table.iloc[0].depth_ppm>0 and not .45<=last.depth_ppm/table.iloc[0].depth_ppm<=2.2:
        st.warning("The test depth differs substantially from the first sector. Check timing drift, contamination and changes in the aperture.")
    if last.verdict=="alternating depths":st.warning("Compare twice the selected period. Alternating deep and shallow eclipses can mimic a single period.")
    if last.verdict=="midway dip":st.warning("A second dip appears halfway between predictions. Check for an eclipsing binary or a shorter period.")
    st.write("A repeated dip can come from a planet, stellar variability or a nearby eclipsing binary. This test cannot establish the source.")
    st.dataframe(table.round(2),hide_index=True)
    if np.isfinite(last.depth_ppm):
        graph(plots.folded(shown,dict(period_d=m['period'],epoch_BTJD=m['epoch'],duration_h=m['width']*24,depth_ppm=last.depth_ppm)))
        st.caption(f"S{int(last.sector):02d} only. Zero marks the predicted center. The shaded region shows the fitted duration. The pink line marks the measured depth.")
    with st.expander("How the test works and what the scores mean"):
        st.write("v3.3 checks stellar waves and half, third, double and triple periods where there are enough events. v3.4 tries nearby periods within 0.4% of that seed on the fit sectors only. A competing cycle count with at least 97% of the best box power blocks an automatic change.")
        st.write("Each event uses a local trend and partial exposure model. Windows with missing baselines or too little in-transit coverage are skipped. Score is mean depth divided by the larger of propagated error and between-event standard error. Seed score uses the original timing.")
        st.write("Repeated dip requires at least three usable events, at least 70% positive, score of 4 or more and a positive total after removing the strongest dip. Check alternating and midway dips separately. Missing values mean insufficient measurements. Scores are screening rules, not discovery probabilities.")
        st.caption(f"Midpoint {m['epoch']:.6f} BTJD  /  Duration {24*m['width']:.2f} h  /  {m['steps']:,} periods  /  Competing power ratio {m['ratio']:.3f}")
    export=table.assign(tic=tic,channel=col,quality_zero=strict,bin_minutes=x.step*1440,wave=seed['label'],**m)
    download(export,f"TIC{tic}-adaptive34.csv")
    st.subheader("4. Could a neighbor explain the dip?")
    st.caption("Optional online check. MAST searches the TESS Input Catalog within 45 arcseconds.")
    if st.button("Check nearby stars in MAST"):
        state.pop("field34",None)
        try:state.field34=(tic,field(tic))
        except Exception:st.warning("The catalog query failed. Nearby stars remain unchecked.")
    if state.get("field34",(None,))[0]==tic:
        from .nearby34 import lookup,compare
        field_rows=state.field34[1]
        main=field_rows[field_rows.ID==str(tic)].iloc[0]
        st.caption("Wider search / Gaia DR3 covers up to the 300 brightest sources with G below 19.5 within 150 arcseconds. A matching period warns of a possible binary. Pixel measurements are needed to locate it.")
        if st.button("Compare periods with Gaia binaries"):
            state.pop("gaia34",None)
            try:
                with st.spinner("Checking published binary periods..."):
                    state.gaia34=(tic,lookup(main.ra,main.dec))
            except Exception:st.warning("Gaia could not be checked. Binary risk is unknown.")
        if state.get("gaia34",(None,))[0]==tic:
            data=state.gaia34[1]
            matches=compare(data,m["period"])
            st.caption(f"{len(data)} sources checked. A match means within 0.5% of the selected period or a factor of two or three in either direction. Catalog coverage is incomplete.")
            if len(data)>=300:st.warning("Crowded field. The source limit was reached.")
            if matches.match.any():st.warning("Possible binary contamination. Compare the source position with a difference image.")
            else:st.info("No matching cataloged binary in these rows. Other sources can still cause the dip.")
            if len(matches):st.dataframe(matches.round(6),hide_index=True)
            st.markdown("[Gaia DR3 eclipsing binary table](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/)")
    if state.get("field34",(None,))[0]==tic and table.iloc[0].depth_ppm>0:
        v=budget(state.field34[1],tic,table.iloc[0].depth_ppm)
        st.write("Required eclipse is the fraction of a neighbor's light that would have to disappear to explain the first sector's dip. Exact duplicate positions are excluded. The estimate assumes two stars, equal aperture throughput and uncorrected total flux. Values above 100% exceed that simple budget. Corrected flux, incomplete catalogs and different apertures can change this estimate.")
        if v.empty:st.info("No other TIC entries returned. Unresolved stars can still contribute.")
        else:st.dataframe(v,hide_index=True)
