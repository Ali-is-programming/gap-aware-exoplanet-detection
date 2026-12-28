import numpy as np
import pandas as pd
import plotly.graph_objects as go
from .processing import phase

MINT="#58deca"
GOLD="#ffbb73"

def chart(xlabel,ylabel,height=370):
    fig=go.Figure()
    fig.update_layout(height=height,margin=dict(l=12,r=18,t=32,b=12),
        xaxis_title=xlabel,yaxis_title=ylabel,hovermode="closest",dragmode="zoom",
        legend=dict(orientation="h",y=1.13),plot_bgcolor="#0e1929",
        paper_bgcolor="rgba(0,0,0,0)",font_color="#c7d6e4")
    fig.update_xaxes(gridcolor="#203247",zeroline=False)
    fig.update_yaxes(gridcolor="#203247",zeroline=False)
    return fig

def points(fig,t,y,name,color=MINT,err=None,show=False):
    fig.add_trace(go.Scattergl(x=t,y=y,name=name,mode="markers",
        marker=dict(size=4,color=color,opacity=.72),
        error_y=dict(type="data",array=err,visible=show,width=0,thickness=.55),
        customdata=err,hovertemplate="%{x:.6f} · %{y:.7g}"+(" ± %{customdata:.3g}" if err is not None else "")))

def raw(df,col,unit,show):
    fig=chart("Time · BTJD",f"{col} · {unit}")
    for mask,title,color in [(df.QUALITY==0,"Unflagged",MINT),(df.QUALITY!=0,"Flagged",GOLD)]:
        points(fig,df.TIME[mask],df[col][mask],title,color,df[col+"_ERR"][mask],show)
    return fig

def curve(x,gap,fit=None):
    fig=chart("Time · BTJD","Relative flux")
    fig.add_hline(y=1,line_dash="dot",line_color="#91a5bf")
    points(fig,x.t,x.y,"Observed",MINT,x.e)
    for r in gap.nlargest(60,"hours").itertuples():
        fig.add_vrect(x0=r.start_BTJD,x1=r.end_BTJD,fillcolor=GOLD,opacity=.16,line_width=0)
    if fit:
        m=abs(phase(x.t,fit["period_d"],fit["epoch_BTJD"]))<fit["duration_h"]/48
        points(fig,x.t[m],x.y[m],"Inside fitted window",GOLD)
    return fig

def window(x,gap):
    fig=chart("Time · BTJD","Window",180)
    cuts=np.flatnonzero(np.diff(x.t)>1.5*x.step)+1
    a=np.r_[0,cuts]
    b=np.r_[cuts-1,len(x.t)-1]
    for lo,hi,color,label in [(x.t[a]-x.step/2,x.t[b]+x.step/2,MINT,"Usable"),
                                (gap.start_BTJD,gap.end_BTJD,GOLD,"Missing")]:
        fig.add_trace(go.Bar(x=np.array(hi)-lo,base=lo,y=["Cadences"]*len(lo),orientation="h",
                             marker_color=color,name=label,hovertemplate="%{base:.5f} BTJD · %{x:.5f} d"))
    fig.update_layout(barmode="overlay")
    return fig

def folded(x,fit):
    fig=chart("Hours from nearest fitted midpoint","Relative flux")
    h=phase(x.t,fit["period_d"],fit["epoch_BTJD"])*24
    points(fig,h,x.y,"Observed",MINT,x.e)
    b=pd.DataFrame(dict(h=h,y=x.y)).groupby(pd.cut(h,160),observed=True).median()
    points(fig,b.h,b.y,"Bin median",GOLD)
    w=fit["duration_h"]/2
    fig.add_vrect(x0=-w,x1=w,line_width=0,fillcolor=GOLD,opacity=.11)
    fig.add_shape(type="line",x0=-w,x1=w,y0=1-fit["depth_ppm"]/1e6,y1=1-fit["depth_ppm"]/1e6,line_color="#f08091")
    return fig
