"""Forecast a fixed transit clock and show limitations, survey evidence and Gaia checks."""
from pathlib import Path
from datetime import datetime,timedelta
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from .timing37 import resolve_live,plan,forecast
from .weak36 import assess,wave_check
from .sectors import group_for,stack
from .processing import bin_time
from .guide import go as navigate

def read(name):
    return pd.read_csv(Path(__file__).with_name(name+'37.csv'),dtype={'source_id':str})

def sky(graph,download):
    z=read('gaia')
    st.subheader('Could a nearby binary explain the dip?')
    st.write('Gaia DR3 eclipsing binaries within 150 arcseconds were checked for the 400 new targets, eight earlier follow-ups and a known comparison star. Positions came from IRSA. The comparison star TIC 32302778 recovered the expected 0.643465-day binary.')
    import json
    zmap=json.loads(Path(__file__).with_name('map37.json').read_text())
    st.subheader('TIC 130199380 / Sector 34')
    st.write('This 4.08180-day signal repeated in a reserved sector. Six usable events in the sector 34 pixel file put the strongest dimming 32.8 arcseconds from the target. The 4.08185-day Gaia binary is only 2.3 arcseconds from that fitted center. This is strong evidence of a blend.')
    fig=go.Figure(go.Heatmap(z=zmap['loss'],colorscale='Magma',showscale=False,hovertemplate='Missing light %{z:.2f} electrons/s<extra></extra>'))
    for k,(name,symbol,color,size) in enumerate([('TIC position','circle-open','#52f7da',20),('Dimming','x','white',11),('Gaia binary','square-open','#81d4ff',22)]):
        fig.add_scatter(x=[zmap['x'][k]],y=[zmap['y'][k]],mode='markers',name=name,marker=dict(symbol=symbol,color=color,size=size,line=dict(width=2)))
    fig.update_layout(height=390,margin=dict(t=10,l=16,r=10,b=4),template='plotly_dark',xaxis_title='Pixel column',yaxis_title='Pixel row',yaxis_scaleanchor='x',legend=dict(orientation='h'))
    graph(fig)
    st.caption(f"Gaia DR3 {zmap['source_id']} ? The fitted center and the catalog marker overlap. The separation is a geometric estimate, not the instrument's resolving power. [Original pixel file]({zmap['url']})")
    st.info('TIC 167754525 / A binary 54.1 arcseconds away has a 1.69957-day period. The TESS validation report places a similar signal 50.5 arcseconds from the target. Contamination is likely.')
    st.write('TIC 148098024 / A binary 66.9 arcseconds away has a period of 0.357292 days, almost exactly half the fitted TESS period. Check its position on the pixel map before assigning the signal.')
    st.markdown('[Gaia DR3 binary table](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/) · [TESS validation file for TIC 167754525](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206190142-s0001-s0039-0000000167754525-00493_dvr.xml)')
    if st.checkbox('Only show similar periods or multiples',value=True):z=z[z.match]
    text=st.text_input('Filter by target TIC').strip().upper().removeprefix('TIC').strip()
    if text:z=z[z.tic.astype(str)==text]
    st.dataframe(z,hide_index=True)
    st.caption('TESS / Gaia ratios tested within 0.5% of 1/4, 1/3, 1/2, 2/3, 1, 3/2, 2, 3 or 4. A period match can be coincidental. A missing row cannot rule out uncataloged binaries. These are saved comparisons for the survey, not a live Gaia query.')
    download(z,'gaia37.csv')

def survey(download):
    z=read('survey')
    st.subheader('Smaller, cooler stars')
    st.write('Each blind search covered 0.4 to 10 days. When three or more sectors were usable, the latest was reserved. The other sectors set the timing. The wave check was applied selectively.')
    for c,(name,n) in zip(st.columns(3),[('Stars searched',len(z)),('TESS light curves',int(z.visits.sum())),('Reserved tests',int(z.test_sector.count()))]):c.metric(name,f'{n:,}')
    st.write('Of 307 reserved sectors, 11 showed repeated dips. All 11 had a catalog match, an eclipse signature or a wave warning. The other 93 stars lacked a separate test.')
    st.caption('Stars were selected by catalog properties and data availability. Results cannot estimate how common planets are. No new planet is confirmed.')
    st.write("TIC 115980439 repeated at 2.30771 days. The [Villanova TESS catalog](https://tessebs.villanova.edu/115980439) already lists an eclipsing binary at the same period. TIC 130199380 repeated at 4.08180 days, close to the 4.08185-day Gaia binary 34.4 arcseconds away.")
    which=st.selectbox('Review outcome',['All']+sorted(z.review.unique()))
    text=st.text_input('Search survey by TIC').strip().upper().removeprefix('TIC').strip()
    if which!='All':z=z[z.review==which]
    if text:z=z[z.tic.astype(str)==text]
    st.dataframe(z,hide_index=True,height=400)
    st.caption('Review includes follow-up warnings. Timing screen uses only photometry. A blank prediction means no separate test. A blank spread means the local timing model could not estimate it. Wave visits counts checked sectors.')
    download(z,'cool-stars37.csv')

def benchmark(graph,download):
    t=read('tests')
    st.subheader('Does a longer baseline help?')
    st.write('We added 90-minute artificial dips at three strengths to real light curves. Each comparison reserves the same final sector. A success needs a period within 0.5% and a predicted center within 45 minutes of the injected event nearest the reserved sector midpoint.')
    z=t.iloc[-1]
    fig=go.Figure()
    for k,title,color in [('two','Two early sectors','#8092af'),('same','All selected sectors, v3.6','#e3bc73'),('updated','All selected sectors, v3.7','#49d5c1')]:
        fig.add_bar(x=t.group[:-1],y=100*t[k][:-1]/t.trials[:-1],name=title,marker_color=color,text=t[k][:-1],textposition='outside')
    fig.update_layout(barmode='group',yaxis_title='Successful forecasts (%)',yaxis_range=[0,105],height=370,margin=dict(t=8,b=12,l=20,r=15),legend=dict(orientation='h'))
    graph(fig)
    st.write(f"Across {z.trials} trials, the first two sectors gave {z.two} successful forecasts. Giving v3.6 all selected sectors yielded {z.same}. With the same data, v3.7 gave {z.updated}. The chart labels count successes.")
    st.dataframe(t,hide_index=True)
    st.info("The two all-sector totals are equal. The additional visits explain the measured gain. The timing adjustment helped two trials and hurt two. The live search also checks strong tied multiples separately. That extra check was not used in the benchmark.")
    st.caption('Original and additional trials informed development. The fresh group was evaluated after the adjustment rule was fixed. Repeated strengths on the same star are correlated. The comparison with all sectors isolates timing refinement from extra data.')
    st.write('The main practical change is choosing widely separated observations and reporting how uncertain the timing becomes. The fit tests small shifts at both ends of the observed interval. A shift that grows over time changes the period. The spread is conditional on that clock. Alternative cycle counts across gaps can still give entirely different predictions.')
    download(t,'timing-tests37.csv')

def run(meta,bx,col,strict,key,graph,download,trouble):
    s=int(meta['sector']);tic=int(meta['tic']);group=group_for(meta)
    st.subheader(f'TIC {tic} / Forecast from sector {s}')
    st.write('Choose observations that span a long interval. Keep the latest sector out of the fit to check whether the predicted dips actually occurred.')
    st.caption('Only matching pipeline and cadence are offered. Use 10-minute search bins and observations sampled at 15 minutes or faster.')
    later=sorted(k for k in group if k>s)
    if len(group)<2:
        st.info('Load another sector of this star in Observation explorer. Use at least three for a separate test.')
        st.button('Open Observation explorer',on_click=navigate,args=('Observation explorer',))
        return
    choices=[None]+[k for k in later if sum(j<k for j in group)>=2]
    hold=st.selectbox('Reserved sector',choices,index=len(choices)-1,format_func=lambda k:'No separate test' if k is None else f'S{k:02d}')
    avail=[k for k in group if k!=s and (hold is None or k<hold)]
    more=st.multiselect('Additional fit sectors',avail,default=plan(group,s,hold),max_selections=3)
    if not more:
        st.info('Select a second fit sector.')
        return
    seed=st.number_input('Starting period (days)',.4,10.,2.,format='%.8f') if st.checkbox('Refine a known period') else None
    st.caption('A blind search covers 0.4 to 10 days. Known-period mode searches within 0.3% of the supplied frequency. A wide gap can hide an extra orbit.')
    runkey=(key,tuple(more),hold,seed)
    state=st.session_state
    if st.button('Run Adaptive v3.7',type='primary'):
        state.pop('result37',None)
        try:
            with st.spinner('Fitting the clock from the selected sectors...'):
                train={s:bin_time(bx,10),**stack([group[k] for k in more],col,strict,10)[1]}
                m=resolve_live(train,seed)
                test=stack([group[hold]],col,strict,10)[1][hold] if hold is not None else None
                label,r=assess(m,test)
                rows=[dict(**v,sector=j,role='fit') for j,v in zip(train,m['rows'])]
                if r is not None:rows.append(dict(**r,sector=hold,role='prediction'))
                all_data=dict(train)
                if test is not None:all_data[hold]=test
                table=pd.DataFrame(rows).merge(pd.DataFrame(wave_check(all_data,m)),on='sector')
                state.result37=(runkey,m,label,table)
        except ValueError as exc:st.warning(str(exc))
        except Exception as exc:trouble(exc)
    last=state.get('result37')
    if not last or last[0]!=runkey:return
    _,m,label,table=last
    a,b,c=st.columns(3)
    a.metric('Period',f"{m['period']:.7f} d")
    b.metric('Fit baseline',f"{m['baseline']:.0f} days")
    c.metric('Timed events',m['timed'])
    st.caption(f"{m['action']} / period change {(m['period']-m['start_period'])*86400:+.3f} seconds per orbit")
    if m.get('alias_note'):st.info(m['alias_note'])
    if hold is None:st.warning('No separate test. Treat this as an exploratory fit.')
    else:st.write(f"**S{hold:02d} prediction / {table.iloc[-1].verdict}** · Timing screen / {label}")
    if (table.wave=='oscillation-like').any():st.warning('Stellar variability may explain the dip. Inspect wave results before interpreting the timing.')
    if m['runner'] is not None:st.caption(f"Alternative from the initial search / {m['runner']:.7f} days. Initial score difference {m['margin']:.2f}.")
    st.subheader('Predicted midpoints')
    horizon=st.slider('Days after the last fit observation',0,1825,365,step=5)
    q=forecast(m,m['last']+horizon)
    if q['caution'].startswith('conditional'):st.info('Forecast assumes a constant period and the selected orbit count.')
    else:st.warning('Timing cautions / '+q['caution'])
    def stamp(t):return (datetime(2000,1,1,12)+timedelta(days=t+5455)).strftime('%Y-%m-%d %H:%M')
    times=[]
    for k in range(5):
        z=forecast(m,q['midpoint']+(k-.1)*m['period'])
        times.append(dict(midpoint_TDB=stamp(z['midpoint']),BTJD=z['midpoint'],spread_min=z['spread_min'],change_min=z['drift_min'],cycle=z['cycle']))
    times=pd.DataFrame(times)
    st.dataframe(times.round({'BTJD':6,'spread_min':2,'change_min':2}),hide_index=True)
    st.caption("Calendar dates use barycentric dynamical time (TDB), not local time. BTJD = BJD TDB minus 2457000. Change compares the same orbit with the initial fit. Dates are relative to the data and may be in the past.")
    if m['cov'] is not None:
        days=np.linspace(0,1825,91)
        y=[forecast(m,m['last']+v)['spread_min'] for v in days]
        fig=go.Figure(go.Scatter(x=days,y=y,fill='tozeroy',line=dict(color='#59d6bd'),hovertemplate='%{x:.0f} days / %{y:.1f} min<extra></extra>'))
        fig.add_hline(y=720*m['width'],line_dash='dot',line_color='#e6bd76',annotation_text='Half duration')
        fig.add_vline(x=horizon,line_dash='dot')
        fig.update_layout(height=300,margin=dict(t=24,l=12,r=16,b=15),xaxis_title='Days beyond fit',yaxis_title='Local timing spread (minutes)',template='plotly_dark')
        graph(fig)
    st.caption('Spread measures sensitivity to small timing shifts for one cycle count. It excludes competing periods, timing variations and systematic errors. It is not a calibrated confidence interval. A retained initial clock may differ from the local model center.')
    download(times.assign(tic=tic,period_days=m['period'],epoch=m['epoch'],width_days=m['width'],caution=q['caution'],timing_screen=label),'forecast37.csv')
    with st.expander('How the fit works and sector measurements'):
        st.write('The fit uses covered events, allowing a small timing shift at the start and end of the observations. It compares three transit widths, removes a local offset and slope, and propagates the covariance of the two shifts to a later orbit. When the annual spread exceeds half a dip, the initial period is kept.')
        st.dataframe(table.round(4),hide_index=True)
        download(table.assign(tic=tic,period_days=m['period'],epoch=m['epoch'],width_days=m['width']),'visits37.csv')
    st.button('Inspect the pixels in v3.5',on_click=navigate,args=('Adaptive v3.5',))
    st.caption('Choose Current observation and Use the last v3.7 fit. Keep the sidebar observation unchanged.')

def render(meta,bx,col,strict,key,graph,download,trouble):
    tab=st.radio('Choose a workflow',['Forecast transits','Cool-star survey','Gaia checks','Timing tests'],horizontal=True)
    if tab=='Cool-star survey':return survey(download)
    if tab=='Gaia checks':return sky(graph,download)
    if tab=='Timing tests':return benchmark(graph,download)
    run(meta,bx,col,strict,key,graph,download,trouble)
