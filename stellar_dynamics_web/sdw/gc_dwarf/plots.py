"""On-demand, paired input distributions with the actual comparison rule."""
import numpy as np
import pandas as pd
from .engine import FIELDS, UNITS


def comparison_figure(samples, detail):
    from plotly.subplots import make_subplots
    import plotly.graph_objects as go
    from ..plot_format import scientific_axes
    figure=make_subplots(rows=2,cols=2,subplot_titles=[f"{key} [{UNITS[key]}]" for key in FIELDS])
    for i,key in enumerate(FIELDS):
        row,col=i//2+1,i%2+1
        info=detail["dimensions"][key]
        x=pd.to_numeric(samples[key],errors="coerce").to_numpy(dtype=float,na_value=np.nan) if key in samples else np.array([])
        x=x[np.isfinite(x)&((x>0) if key=="distance" else True)]
        if not len(x):continue
        figure.add_trace(go.Histogram(x=x,nbinsx=50,histnorm="probability density",name="目标 MC · "+key,opacity=.6),row=row,col=col)
        if info.get("interval"):
            lo,hi=info["interval"]
            figure.add_vrect(x0=lo,x1=hi,fillcolor="green",opacity=.15,line_width=0,row=row,col=col)
        elif info.get("effective_width") and info.get("predicted_center") is not None:
            mean,sigma=info["predicted_center"],info["effective_width"]
            grid=np.linspace(mean-4*sigma,mean+4*sigma,200)
            figure.add_trace(go.Scatter(x=grid,y=np.exp(-.5*((grid-mean)/sigma)**2)/(np.sqrt(2*np.pi)*sigma),
                name="结构参考高斯 · "+key,line=dict(color="#ca5b3b")),row=row,col=col)
    figure.update_layout(height=650,title=detail["name"]+" · 观测 MC 与结构参考（密度图不改变相容度计算）",barmode="overlay")
    return scientific_axes(figure)
