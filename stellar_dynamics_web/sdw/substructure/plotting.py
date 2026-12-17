"""Visualize saved feature/flag pairs; no dynamics or random sampling of inputs."""
import uuid
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from ..fields import FIELDS
from ..paths import inside_app
from ..plot_format import scientific_axes,static_scientific_axes
from ..plots import toomre_semicircle
from .reference_frame import UNITS
from .cache import safe_name
from .derived_features import DERIVED_UNITS,VLSR_FIELDS,with_derived_features

COLORS={False:"#b8bdc7",True:"#00876c"}
LABELS={False:"未命中",True:"满足完整判据"}


def axis_label(field):
    unit = "10^5 (km/s)^2" if field == "E" else UNITS.get(field) or DERIVED_UNITS.get(field) or FIELDS.get(field, ("", "1"))[1]
    return f"{field} [{unit}]"
def display(values,field):return np.asarray(values,float)/(100000 if field=="E" else 1)


def joined_plot_data(features,flags,criterion_id,chemistry=None,*,vlsr=None):
    frame=with_derived_features(features,vlsr=vlsr)
    if chemistry is not None:
        cols=[k for k in chemistry if k!="sample_id"]
        frame=frame.drop(columns=cols,errors="ignore").merge(chemistry,on="sample_id",how="left",sort=False,validate="one_to_one")
    if set(frame.sample_id)!=set(flags.sample_id):raise ValueError("绘图的动力学与判据标记 sample_id 不一致")
    frame = frame.merge(flags[["sample_id",criterion_id]],on="sample_id",how="left",sort=False,validate="one_to_one")
    # Archived flag files can still contain the former "unresolved" value.
    frame[criterion_id] = frame[criterion_id].eq("true").fillna(False)
    return frame


def leaves(node):
    if node["op"] in {"and","or"}:
        for arg in node["args"]:yield from leaves(arg)
    else:yield node


def axis_cuts(node,field):
    name=node.get("field")
    if name!=field and name!="abs_"+field:return []
    if node["op"]=="between":values=[node["lo"],node["hi"]]
    elif node["op"] in {"lt","le","gt","ge"}:values=[node["value"]]
    else:return []
    if name=="abs_"+field:values=[-v for v in values]+values
    return [float(v)/(100000 if field=="E" else 1) for v in values]


def boundaries(criterion,x,y=None,*,vlsr=None):
    """Projection boundaries, retaining true slanted polygon/chemical edges."""
    vertical=[];horizontal=[];lines=[]
    for leaf in leaves(criterion.expression):
        vertical+=axis_cuts(leaf,x)
        if y:horizontal+=axis_cuts(leaf,y)
        if leaf["op"]=="polygon" and x==leaf["x"] and y in {leaf["y"],"E" if leaf["y"]=="E5" else leaf["y"]}:
            v=np.asarray(leaf["vertices"],float);v=np.vstack([v,v[0]])
            lines.append((v[:,0],v[:,1],"完整多边形边界"))
        if vlsr is not None and x=="vy" and y=="v_xz_zhang2024" and leaf.get("field") in VLSR_FIELDS and leaf["op"]=="lt":
            radius=leaf["value"] if leaf["field"]=="v_lsr_zhang2024" else np.sqrt(leaf["value"])
            xs,ys=toomre_semicircle(vlsr,radius)
            lines.append((xs,ys,f"Toomre 速度边界（VLSR={vlsr:g} km/s）"))
    if x=="AlFe" and y=="MgMn":
        vertical=[-.07];horizontal=[]
        lines.extend([(np.array([-.8,-.07]),np.array([.25,.25]),"AlFe < -0.07 分支"),
                      (np.array([-.07,.6]),4.25*np.array([-.07,.6])+.5475,"AlFe ≥ -0.07 分支")])
    return sorted(set(vertical)),sorted(set(horizontal)),lines


def criterion_plot(features,flags,criterion,x,y=None,chemistry=None,max_points=5000,bins=50,*,vlsr=None):
    frame=joined_plot_data(features,flags,criterion.criterion_id,chemistry,vlsr=vlsr)
    for field in [x]+([y] if y else []):
        if field not in frame:frame[field]=np.nan
    finite=np.isfinite(frame[x].to_numpy(float))
    if y:finite&=np.isfinite(frame[y].to_numpy(float))
    visible=frame.loc[finite]
    full_count=len(visible)
    if y and len(visible)>max_points:
        # Stable visual thinning only; flags/counts always use all draws.
        rows=np.linspace(0,len(visible)-1,max_points,dtype=int)
        visible=visible.iloc[rows]
    fig=go.Figure()
    for hit, color in COLORS.items():
        part = visible[visible[criterion.criterion_id] == hit]
        if not len(part):continue
        if y:
            fig.add_trace(go.Scattergl(x=display(part[x],x),y=display(part[y],y),mode="markers",name=LABELS[hit],
                marker=dict(size=4,color=color,opacity=.7),customdata=part.sample_id.map(str).to_numpy()[:,None],
                hovertemplate="sample_id=%{customdata[0]}<br>"+x+"=%{x}<br>"+y+"=%{y}<extra>%{fullData.name}</extra>"))
        else:fig.add_trace(go.Histogram(x=display(part[x],x),name=LABELS[hit],nbinsx=bins,marker_color=color,opacity=.7))
    vertical,horizontal,lines=boundaries(criterion,x,y,vlsr=vlsr)
    for value in vertical:fig.add_vline(x=value,line_dash="dash",line_color="#343a40")
    for value in horizontal:fig.add_hline(y=value,line_dash="dash",line_color="#343a40")
    for xs,ys,label in lines:fig.add_trace(go.Scatter(x=xs,y=ys,mode="lines",line=dict(color="#263238",width=2),name=label,hoverinfo="name"))
    fig.update_layout(xaxis_title=axis_label(x),yaxis_title=axis_label(y) if y else "MC 样本数",template="plotly_white",
        barmode="overlay",legend_title="完整多维判据状态",margin=dict(t=25),
        meta=dict(criterion_id=criterion.criterion_id,N_requested=len(frame),N_finite_projection=full_count,N_displayed=len(visible),
                  N_missing_projection=len(frame)-full_count,projection_only=True,toomre_vlsr_kms=vlsr))
    return scientific_axes(fig)


def export_association_plot(directory,features,flags,criterion,x,y=None,chemistry=None,max_points=5000,bins=50,*,vlsr=None):
    """Export only on request, preserving earlier files; matplotlib needs no Kaleido."""
    from matplotlib.figure import Figure
    directory=inside_app(directory)/"plots";directory.mkdir(exist_ok=True)
    stem=safe_name(criterion.criterion_id)+"_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")+"_"+uuid.uuid4().hex[:6]
    html=directory/(stem+".html");png=directory/(stem+".png")
    fig=criterion_plot(features,flags,criterion,x,y,chemistry,max_points,bins,vlsr=vlsr)
    fig.write_html(html,include_plotlyjs=True,full_html=True)
    frame=joined_plot_data(features,flags,criterion.criterion_id,chemistry,vlsr=vlsr)
    valid=np.isfinite(frame[x].to_numpy(float)) if x in frame else np.zeros(len(frame),bool)
    if y:valid&=np.isfinite(frame[y].to_numpy(float)) if y in frame else False
    frame=frame.loc[valid]
    if y and len(frame)>max_points:frame=frame.iloc[np.linspace(0,len(frame)-1,max_points,dtype=int)]
    figure=Figure(figsize=(8,5.4));ax=figure.subplots()
    for hit, color in COLORS.items():
        part = frame[frame[criterion.criterion_id] == hit]
        if not len(part):continue
        label = "Hit" if hit else "Miss"
        if y:ax.scatter(display(part[x],x),display(part[y],y),s=5,alpha=.6,color=color,label=label)
        else:ax.hist(display(part[x],x),bins=bins,alpha=.6,color=color,label=label)
    v,h,lines=boundaries(criterion,x,y,vlsr=vlsr)
    for value in v:ax.axvline(value,color="k",ls="--",lw=.8)
    for value in h:ax.axhline(value,color="k",ls="--",lw=.8)
    for xs,ys,label in lines:ax.plot(xs,ys,color="k",lw=1)
    ax.set_xlabel(axis_label(x));ax.set_ylabel(axis_label(y) if y else "MC samples")
    if ax.get_legend_handles_labels()[0]:ax.legend()
    ax.set_title(criterion.criterion_id+" (full-criterion flags)")
    static_scientific_axes(ax)
    figure.tight_layout();figure.savefig(png,dpi=180);figure.clear()
    return html,png
