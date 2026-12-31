"""Adaptive v3.6 research and live multi-sector search."""
from pathlib import Path
import pandas as pd
import numpy as np
import streamlit as st
import plotly.graph_objects as go
from .sectors import group_for,stack
from .weak36 import search,assess,wave_check
from .guide import go as navigate
from .plots import folded
from .processing import bin_time

def read(name):
    return pd.read_csv(Path(__file__).with_name(name+'36.csv'))

def results(graph,download):
    a=read('survey')
    st.subheader('Can a weak signal predict a later observation?')
    st.write('The search used 338 TESS light curves of small, cool stars. Where three sectors were usable, the last was kept out of the fit. Three prediction sectors showed repeated dips. The wave check flagged all three.')
    for c,(k,v) in zip(st.columns(3),[('New stars',len(a)),('Separate tests',a.test_sector.count()),('New planets confirmed',0)]):c.metric(k,v)
    st.caption('104 stars had three usable sectors, 10 had two, and 6 had one. Only the first group has a separate test. Radii range from 0.13 to 0.37 solar radii.')
    st.subheader('Why the wave check matters')
    options=[20297123,437041669,148098024]
    i=st.selectbox('Example target',options,format_func=lambda n:f'TIC {n}')
    row=a[a.tic==i].iloc[0]
    b=read('curves')
    fig=go.Figure()
    for s,z in b[b.tic==i].groupby('sector'):
        flag=s==row.test_sector
        fig.add_scatter(x=z.phase,y=z.ppm,name=f"S{s} "+('test' if flag else 'fit'),line=dict(width=3 if flag else 1.6,color='#ffd085' if flag else None),connectgaps=False)
    w=row.width_days/row.days/2
    fig.add_vrect(x0=-w,x1=w,line_width=0,fillcolor='#60cfbf',opacity=.13)
    fig.update_layout(height=320,template='plotly_dark',margin=dict(l=12,r=12,b=15,t=12),xaxis_title='Phase at the fitted period',yaxis_title='Relative brightness (ppm)',legend=dict(orientation='h'))
    graph(fig)
    st.caption('Median brightness in 80 phase bins. Zero is the predicted midpoint. The shaded region marks the fitted window. The gold curve was excluded from fitting.')
    st.warning(f"The {row.days:.6f}-day fit contains about {2 if i==148098024 else 3} brightness cycles. Fitting waves outside the dips weakened the signal in all three sectors. Its physical cause is uncertain.")
    if i==20297123:st.write('In sector 32 the local dip estimate fell from 2,824 to 208 parts per million after removing the fitted waves. A timing match alone would be misleading.')
    st.subheader('Explore all 120 stars')
    group=st.selectbox('Review filter',['All']+sorted(a.review.unique().tolist()))
    q=st.text_input('Search by TIC').strip().upper().removeprefix('TIC').strip()
    if group!='All':a=a[a.review==group]
    if q:a=a[a.tic.astype(str)==q]
    st.dataframe(a,hide_index=True,height=320)
    st.caption('Timing screen records the first decision. Review adds follow-up checks. TIC 167754525 lies about 11 arcseconds from TOI 409.01, a listed false positive near four times the fitted period. The association remains uncertain.')
    download(a,'adaptive36-survey.csv')

def tutorial(graph):
    st.subheader('How the model works')
    st.write('This is a statistical search with explicit rules. It learns the timing and noise of each observation directly from measured brightness. No neural network or labeled training set is required.')
    st.markdown("""1. **Keep real timestamps.** A missing exposure contributes no evidence. Normalize each sector and combine measurements into time bins without filling gaps.
2. **Propose periods.** Subtract a local 12-hour median within continuous stretches. A box least squares search looks for periodic dips. Each sector first gets its own phase. Keep both shared peaks and leading individual peaks.
3. **Require a common clock.** Refine the proposals with a single period, midpoint and width for all fit sectors. This step distinguishes peaks that agree in period but disagree in time.
4. **Measure the original data.** Around each predicted dip, fit local trends and account for neighboring measurements being correlated. Require observations before, during and after. Check alternating events and halfway dips.
5. **Freeze the fit.** Measure the reserved sector at the predicted times. Do not adjust the fit after reading the result. Fit brightness waves outside the windows and check whether the dips survive.
6. **Find the source.** Pass the selected schedule to Adaptive v3.5 for a pixel check. A centered dip can still be a stellar eclipse.""")
    st.latex(r"Z=\frac{1}{\sqrt{N}}\sum_{s=1}^N\mathrm{clip}\left(\frac{\bar d_s}{\sigma_s},-8,12\right)")
    st.caption("Each sector contributes its mean depth divided by its estimated error. Fewer than two usable events contribute zero. Clipping limits a dominant sector. Z ranks schedules and has no calibrated probability interpretation.")
    st.write("At least two fit sectors must score 2 or higher and Z must reach 5. A separate repeat also needs at least three covered events, a score of 4 or more and evidence across multiple events. Ambiguous periods, depth changes and eclipse signatures receive warnings.")
    b=read('bench').query('level>0')
    st.subheader('Injection tests on real light curves')
    fig=go.Figure()
    for key,title,color in [('single_period','One sector','#8198b7'),('joint_period','Two sectors','#49d5c1')]:
        fig.add_bar(x=['Faint','Intermediate','Stronger'],y=b[key],name=title,text=b[key],textposition='outside',marker_color=color)
    fig.update_layout(height=300,barmode='group',yaxis_range=[0,24],yaxis_title='Periods recovered out of 24',margin=dict(l=12,r=12,b=15,t=10),legend=dict(orientation='h'))
    graph(fig)
    st.write('Of 72 artificial dips, one-sector fits recovered 31 periods within 0.5% and two-sector fits recovered 41. Requiring both the period and the later midpoint within 45 minutes reduced these counts to 1 and 13. These are paired trials on 24 stars with three strengths per star. They compare one and two sectors of v3.6.')
    st.caption('Artificial signals were 90-minute boxes with periods from 0.8 to 4.5 days. The same stars contributed at all strengths. The test does not measure the chance that a real signal is a planet.')
    st.markdown('[Original BLS method](https://arxiv.org/abs/astro-ph/0206099) · [TESS Quick-Look Pipeline](https://tess.mit.edu/qlp/) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)')

def render(meta,bx,col,strict,key,graph,download,trouble):
    section=st.radio('Choose a workflow',['Cool-star results','Eight earlier stars','Run a search','How it works'],horizontal=True)
    if section=='Cool-star results':return results(graph,download)
    if section=='How it works':return tutorial(graph)
    if section=='Eight earlier stars':
        st.subheader('Did the eight earlier signals hold up?')
        st.write('The original periods produced a clean repeat only in their discovery sectors. Refitting near each original period also gave eight inconclusive prediction tests. These are retrospective checks because several sectors had been examined before.')
        a=read('old')
        st.dataframe(a,hide_index=True)
        st.caption('A second pixel file for each star yielded five unresolved positions and three peaks near the image edge. None identifies the source. Blind days is the leading unrestricted fit, which can select a different signal.')
        download(a,'adaptive36-eight-stars.csv')
        return
    sec=int(meta['sector']);group=group_for(meta)
    ids=sorted(s for s in group if s!=sec)
    st.subheader(f"TIC {meta['tic']} / Sector {sec}")
    st.caption("Choose the starting observation in the sidebar. Only sectors with the same pipeline and cadence are offered. Use 10-minute bins with data sampled at 15 minutes or faster.")
    if not ids:
        st.info('Load another sector of this target in Observation explorer. Three sectors let you fit two and reserve one for testing.')
        st.button('Open Observation explorer',on_click=navigate,args=('Observation explorer',))
        return
    hold=st.selectbox('Reserve for prediction',[None]+ids,index=len(ids) if len(ids)>=2 else 0,format_func=lambda s:'No separate test' if s is None else f'S{s:02d}')
    avail=sorted([s for s in ids if s!=hold],key=lambda s:abs(s-sec))
    additional=st.multiselect('Additional fit sectors',avail,default=avail[:min(2,len(avail))],max_selections=3)
    if not additional:
        st.info('Select at least one additional fit sector. With only two observations, choose No separate test.')
        return
    mode=st.selectbox('Period search',['Blind search','Refine a known period'])
    seed=st.number_input('Starting period in days',.4,10.,2.,format='%.7f') if mode.startswith('Refine') else None
    st.caption('Blind search covers 0.4 to 10 days. Refinement checks frequencies within 0.3% of the supplied frequency. The test sector never selects the period.')
    runkey=(key,tuple(additional),hold,seed)
    state=st.session_state
    if st.button('Run Adaptive v3.6',type='primary'):
        state.pop('result36',None)
        try:
            with st.spinner('Combining period evidence and measuring predicted events...'):
                train={sec:bin_time(bx,10),**stack([group[s] for s in additional],col,strict,10)[1]}
                m=search(train,seed=seed)
                test=stack([group[hold]],col,strict,10)[1][hold] if hold is not None else None
                label,r=assess(m,test)
                all_data=dict(train)
                if test is not None:all_data[hold]=test
                waves=wave_check(all_data,m)
                rows=[dict(sector=s,role='fit',**a) for s,a in zip(train,m['rows'])]
                if r is not None:rows.append(dict(sector=hold,role='prediction',**r))
                table=pd.DataFrame(rows).merge(pd.DataFrame(waves),on='sector')
                state.result36=(runkey,m,label,table,all_data)
        except ValueError as e:st.warning(str(e))
        except Exception as e:trouble(e)
    last=state.get('result36')
    if not last or last[0]!=runkey:return
    _,m,label,table,series=last
    a,b,c=st.columns(3)
    a.metric('Period',f"{m['period']:.6f} d")
    b.metric('Joint score',f"{m['joint']:.2f}")
    c.metric('Supporting sectors',f"{m['support']} / {len(m['rows'])}")
    if (table.wave=='oscillation-like').any():st.warning('Wave warning. At least one dip weakens after fitting stellar variation. Inspect the per-sector results.')
    if hold is None:st.warning('No separate prediction. More data are needed.')
    st.write('Timing screen / '+label+'. No automatic result confirms a planet.')
    st.caption(f"Midpoint {m['epoch']:.6f} BTJD / width {24*m['width']:.2f} hours")
    if m['runner'] is not None:st.caption(f"Next period {m['runner']:.6f} days / score difference {m['margin']:.2f}")
    st.dataframe(table.round(4),hide_index=True)
    shown=hold if hold is not None else sec
    if np.isfinite(table.loc[table.sector==shown,'depth_ppm'].iloc[0]):
        graph(folded(series[shown],dict(period_d=m['period'],epoch_BTJD=m['epoch'],duration_h=m['width']*24,depth_ppm=table.loc[table.sector==shown,'depth_ppm'].iloc[0])))
        st.caption(f"Sector {shown} / "+('reserved prediction' if hold is not None else 'fitted observation'))
    download(table.assign(tic=meta['tic'],period_days=m['period'],epoch_BTJD=m['epoch'],duration_h=m['width']*24,joint=m['joint'],timing_screen=label),'adaptive36-visit-results.csv')
    st.button('Check this schedule in v3.5',on_click=navigate,args=('Adaptive v3.5',))
    st.caption('Choose Current observation, then Use the last v3.6 fit. Keep the same sidebar observation.')
