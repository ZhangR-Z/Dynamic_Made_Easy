from .fields import FIELDS
from .paths import inside_app
from .common import number, write_json
from .expressions import PlotExpression
from .plot_limits import apply_axis_ranges, axis_ranges
from .plot_format import number_text,scientific_axes,static_scientific_axes
import uuid
import re
import numpy as np
import plotly.graph_objects as go
from astropy.time import Time

COLORS=["#4361ee","#f48c06","#00a896","#b5179e","#ef476f"]
PERCENTILES = (16, 50, 84)
SCATTER_PRESETS = {
    "Toomre Diagram": ("vy", "sqrt(vx**2+vz**2)"),
    "Action Diamond": ("jphi/(jr+jz+abs(jphi))", "(jz-jr)/(jr+jz+abs(jphi))"),
}
TOOMRE_RADII = (80, 180)
DIAMOND_X = (-1, 0, 1, 0, -1)
DIAMOND_Y = (0, 1, 0, -1, 0)
DIAMOND_COLOR = "#4b5563"


def candidates(samples):
    return sorted(set.intersection(*[set(df.columns)&set(FIELDS) for df in samples.values()]),key=lambda key:(key.casefold(),key)) if samples else []


def validate_variables(samples,*names):
    possible=candidates(samples)
    if not possible:raise ValueError("请先选择有实际 MC 字段的距离分支")
    return [PlotExpression(name,possible) for name in names]


def expression_data(samples,x,y=None):
    specs=validate_variables(samples,x,*([y] if y is not None else []))
    data={}
    counts={}
    for key,frame in samples.items():
        if frame.sample_id.duplicated().any():raise ValueError("sample_id 不唯一，不能配对")
        xv=specs[0].evaluate(frame)
        yv=specs[1].evaluate(frame) if y is not None else None
        mask=np.isfinite(xv)&np.isfinite(yv) if yv is not None else np.isfinite(xv)
        data[key]=dict(x=xv,y=yv,mask=mask,sample_id=frame.sample_id.to_numpy())
        counts[key]=dict(n_total=len(frame),x_valid=int(np.isfinite(xv).sum()),
                         y_valid=int(np.isfinite(yv).sum()) if yv is not None else None,
                         plotted=int(mask.sum()),excluded=int((~mask).sum()))
    metadata=dict(x=specs[0].metadata(),y=specs[1].metadata() if y is not None else None,branches=counts)
    return specs,data,metadata


def paired_values(frame,x,y):
    if frame.sample_id.duplicated().any():
        raise ValueError("sample_id 不唯一，不能配对")
    mask=np.isfinite(frame[x].to_numpy(dtype=float)) & np.isfinite(frame[y].to_numpy(dtype=float))
    return frame.loc[mask,list(dict.fromkeys(["sample_id",x,y]))].copy()


def _percentile_label(values):
    return ", ".join(f"P{p}={number_text(value, 5)}" for p, value in zip(PERCENTILES, values))


def _plotly_percentile_lines(fig, values, color, axis="x"):
    add_line = fig.add_vline if axis == "x" else fig.add_hline
    for value, dash in zip(values, ("dot", "solid", "dot")):
        add_line(float(value), line_color=color, line_dash=dash, line_width=1.5)


def _static_percentile_lines(ax, values, color, axis="x"):
    add_line = ax.axvline if axis == "x" else ax.axhline
    for value, style in zip(values, (":", "-", ":")):
        add_line(value, color=color, alpha=.7, linewidth=.9, linestyle=style)


def histogram(samples,var,bins=50):
    specs,data,metadata=expression_data(samples,var)
    fig=go.Figure()
    finite={key:d["x"][d["mask"]] for key,d in data.items()}
    nonempty=[v for v in finite.values() if len(v)]
    if not nonempty:
        raise ValueError("所选变量没有有效 MC 值")
    allvals=np.concatenate(nonempty)
    edges=np.histogram_bin_edges(allvals,bins=int(bins))
    for i,(key,vals) in enumerate(finite.items()):
        if not len(vals):
            continue
        counts,_=np.histogram(vals,bins=edges)
        color=COLORS[i%len(COLORS)]
        fig.add_trace(go.Bar(x=(edges[:-1]+edges[1:])/2,y=counts,width=np.diff(edges),
                             name=f"{key} (有效 {number_text(len(vals))}/{number_text(len(samples[key]))})",opacity=.55,marker_color=color))
        quantiles = np.percentile(vals, PERCENTILES)
        _plotly_percentile_lines(fig, quantiles, color)
        fig.add_annotation(x=1,y=1-i*.09,xref="paper",yref="paper",showarrow=False,xanchor="right",
                           text=f"{key}: {_percentile_label(quantiles)}",font_color=color)
    fig.update_layout(barmode="overlay",xaxis_title=specs[0].label,yaxis_title="MC 样本数",template="plotly_white",meta=metadata,
                      margin=dict(l=20,r=20,t=40,b=30),legend=dict(orientation="h",y=-.25),height=470)
    return scientific_axes(fig)


def scatter(samples,x,y):
    specs,data,metadata=expression_data(samples,x,y)
    if not any(d["mask"].any() for d in data.values()):raise ValueError("X/Y 表达式没有共同有效样本；请检查缺失值、除零、开根号和对数的定义域")
    fig=go.Figure()
    for i,(key,values) in enumerate(data.items()):
        mask=values["mask"]
        x_values, y_values = values["x"][mask], values["y"][mask]
        color = COLORS[i % len(COLORS)]
        fig.add_trace(go.Scattergl(x=x_values,y=y_values,mode="markers",name=f"{key} ({number_text(len(x_values))}/{number_text(len(mask))})",
                                  marker=dict(size=4,opacity=.4,color=color),customdata=values["sample_id"][mask,None],
                                  hovertemplate="sample_id=%{customdata[0]}<br>X=%{x}<br>Y=%{y}<extra>%{fullData.name}</extra>"))
        if len(x_values):
            x_quantiles, y_quantiles = np.percentile([x_values, y_values], PERCENTILES, axis=1).T
            _plotly_percentile_lines(fig, x_quantiles, color, "x")
            _plotly_percentile_lines(fig, y_quantiles, color, "y")
            fig.add_annotation(
                x=1, y=1-i*.12, xref="paper", yref="paper", showarrow=False,
                xanchor="right", yanchor="top", align="right", bgcolor="rgba(255,255,255,0.9)", font_color=color,
                text=f"{key} · X: {_percentile_label(x_quantiles)}<br>Y: {_percentile_label(y_quantiles)}",
            )
    fig.update_layout(xaxis_title=specs[0].label,yaxis_title=specs[1].label,template="plotly_white",height=500,meta=metadata,
                      margin=dict(l=20,r=20,t=35,b=30),legend=dict(orientation="h",y=-.2))
    return scientific_axes(fig)


def toomre_semicircle(vlsr, radius):
    angle = np.linspace(0, np.pi, 181)
    return vlsr + radius * np.cos(angle), radius * np.sin(angle)


def _toomre_guides(vlsr):
    if vlsr is not None:
        for radius in TOOMRE_RADII:
            x, y = toomre_semicircle(vlsr, radius)
            yield x, y, f"{radius} km/s"


def preset_scatter(samples, preset, *, vlsr=None):
    fig = scatter(samples, *SCATTER_PRESETS[preset])
    meta = dict(fig.layout.meta, scatter_preset=preset)
    if preset == "Toomre Diagram":
        meta["toomre_vlsr_kms"] = vlsr
        meta["toomre_radii_kms"] = list(TOOMRE_RADII) if vlsr is not None else []
        for x, y, label in _toomre_guides(vlsr):
            fig.add_trace(go.Scatter(x=x, y=y, mode="lines", name=label,
                                     line=dict(color="#475569", dash="dash", width=1.5)))
        fig.update_xaxes(constrain="domain")
        fig.update_yaxes(title_text="√(vx² + vz²) [km/s]", scaleanchor="x", scaleratio=1, constrain="domain")
    else:
        meta["default_axis_ranges"] = {"x": [-1, 1], "y": [-1, 1]}
        fig.add_trace(go.Scatter(x=DIAMOND_X, y=DIAMOND_Y, mode="lines", showlegend=False, hoverinfo="skip",
                                 line=dict(color=DIAMOND_COLOR, width=1.6)))
        fig.update_layout(width=550, height=550, autosize=False)
        fig.update_xaxes(title_text="Jφ / Jtot", constrain="domain")
        fig.update_yaxes(title_text="(Jz − Jr) / Jtot", scaleanchor="x", scaleratio=1, constrain="domain",
                         showgrid=False, zeroline=False)
    fig.update_layout(title=preset, meta=meta)
    if "default_axis_ranges" in meta:
        apply_axis_ranges(fig)
    return fig


def _timed_rv_rows(records):
    """Plot real timed values, including flagged measurements, without duplicates."""
    return [r for r in records if r.get("time_plot_group") and number(r.get("rv")) is not None and
            number(r.get("time_plot_value")) is not None and not r.get("duplicate_of")]


def rv_time_groups(records):
    """Only groups with a drawable, nonduplicate measurement appear as panels."""
    return sorted({r["time_plot_group"] for r in _timed_rv_rows(records)},key=lambda group:(group!="MJD UTC",group))


def rv_series(records,group="MJD UTC",display="calendar"):
    if group=="unified":
        unified=[]
        for r in records:
            value=number(r.get("time_bjd_tdb"))
            if value is not None:
                unified.append({**r,"time_plot_group":"BJD TDB","time_plot_value":value,
                                "time_note":r.get("time_note","")+"；"+r.get("time_conversion_note","")})
        return rv_series(unified,"BJD TDB",display)
    by_group={}
    for r in _timed_rv_rows(records):
        if group=="all" or r["time_plot_group"]==group:
            by_group.setdefault(r["time_plot_group"],{}).setdefault(r["survey"],[]).append(r)
    groups=sorted(by_group,key=lambda group:(group!="MJD UTC",group)) if group=="all" else [group]
    panels=len(groups)>1
    if panels:
        from plotly.subplots import make_subplots
        titles=[g+" · "+" / ".join(sorted(by_group[g])) for g in groups]
        fig=make_subplots(rows=len(groups),cols=1,shared_xaxes=False,shared_yaxes="all",subplot_titles=titles,
                          vertical_spacing=min(.2,.35/len(groups)))
    else:
        fig=go.Figure()
    surveys=sorted({r["survey"] for r in records})
    colors={survey:COLORS[i%len(COLORS)] for i,survey in enumerate(surveys)}
    legend_seen=set()
    counts={}
    for panel_index,panel_group in enumerate(groups,1):
        grouped=by_group.get(panel_group,{})
        calendar=panel_group in {"MJD UTC","BJD TDB"} and display=="calendar"
        counts[panel_group]=sum(map(len,grouped.values()))
        for survey,rows in grouped.items():
            rows=sorted(rows,key=lambda r:r["time_plot_value"])
            times=[r["time_plot_value"] for r in rows]
            x=Time(times,format="mjd" if panel_group=="MJD UTC" else "jd",scale="utc" if panel_group=="MJD UTC" else "tdb").isot.tolist() if calendar else times
            details=[[r["release"],r["observation_id"],str(r["time_raw"]),r["time_format"],r["time_scale"],r["record_type"],r["time_precision"],
                      number_text(r.get("rv_error"),None),r.get("time_note",""),"通过" if r.get("quality_ok",True) else "未通过",
                      number_text(r.get("snr"),None) if r.get("snr") is not None else "未提供",r.get("snr_band",""),r.get("snr_definition",""),number_text(r["rv"],None)] for r in rows]
            # A date/day number is a day interval, not a measured exposure time.
            widths=[r.get("time_bin_days",0.)*(86400000. if calendar else 1.) for r in rows]
            left=[0.]*len(rows)
            if panel_group=="BJD TDB":
                factor=86400000. if calendar else 1.
                widths=[max(0.,(number(r.get("time_bjd_tdb_end"),r["time_plot_value"])-r["time_plot_value"])*factor) for r in rows]
                left=[max(0.,(r["time_plot_value"]-number(r.get("time_bjd_tdb_start"),r["time_plot_value"]))*factor) for r in rows]
            errors=[number(r.get("rv_error")) for r in rows]
            symbols=["x-open" if not r.get("quality_ok",True) else
                     "diamond-open" if r["record_type"] in {"combined","systemic"} else "circle" for r in rows]
            trace=go.Scatter(x=x,y=[r["rv"] for r in rows],mode="markers",name=survey,legendgroup=survey,
                             showlegend=survey not in legend_seen,marker=dict(color=colors[survey],symbol=symbols,size=8),
                             error_y=dict(type="data",array=[e if e is not None and e>0 else np.nan for e in errors]),
                             error_x=dict(type="data",symmetric=False,array=widths,arrayminus=left,visible=any(widths) or any(left)),
                             customdata=details,hovertemplate="%{fullData.name} %{customdata[0]}<br>obs=%{customdata[1]}<br>观测时间=%{x}<br>原时间=%{customdata[2]} %{customdata[3]} %{customdata[4]}<br>%{customdata[5]} / %{customdata[6]}<br>RV=%{customdata[13]} ± %{customdata[7]} km/s<br>S/N=%{customdata[10]} [%{customdata[11]}]；%{customdata[12]}<br>质量：%{customdata[9]}<br>%{customdata[8]}<extra></extra>")
            if panels:
                fig.add_trace(trace,row=panel_index,col=1)
            else:
                fig.add_trace(trace)
            legend_seen.add(survey)
        axes=dict(row=panel_index,col=1) if panels else {}
        fig.update_xaxes(title_text=("质心到达时间 [TDB]" if panel_group=="BJD TDB" else "观测时间 [UTC]") if calendar else f"观测时间 [{panel_group}]",**axes)
        fig.update_yaxes(title_text="RV [km/s]（远离为正）",**axes)
        if calendar:
            fig.update_xaxes(type="date",tickformat="%Y-%m-%d<br>%H:%M",rangeslider_visible=not panels,**axes)
        else:
            fig.update_xaxes(type="linear",tickformat=None,**axes)
    fig.update_layout(template="plotly_white",height=320*len(groups)+120 if panels else 420,
                      legend=dict(orientation="h",y=-.2 if panels else -.25),margin=dict(t=45 if panels else 25,b=70),
                      meta=dict(rv_time_groups=groups,plotted_by_group=counts))
    return scientific_axes(fig)


def export_plot(path,samples,kind,x,y=None,bins=50,fig=None):
    """Export offline interactive HTML plus a static PNG, both from saved samples."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    path=inside_app(path)/"figures"
    path.mkdir(exist_ok=True)
    if kind not in {"histogram","scatter"}:raise ValueError("不支持的图形类型")
    specs,data,metadata=expression_data(samples,x,y if kind=="scatter" else None)
    metadata.update(kind=kind,bins=int(bins) if kind=="histogram" else None)
    slug=lambda s:re.sub(r"[^A-Za-z0-9_-]+","_",s).strip("_")[:50] or "expression"
    name=f"{kind}_{slug(specs[0].text)}"+("_"+slug(specs[1].text) if kind=="scatter" else "")+"_"+uuid.uuid4().hex[:8]
    fig=fig or (histogram(samples,x,bins) if kind=="histogram" else scatter(samples,x,y))
    plot_meta = fig.layout.meta or {}
    preset = plot_meta.get("scatter_preset")
    metadata.update({k: plot_meta[k] for k in ("scatter_preset", "toomre_vlsr_kms", "toomre_radii_kms") if k in plot_meta})
    limits=axis_ranges(fig)
    metadata["axis_ranges"]=limits
    metadata["axis_range_units"]="displayed coordinates; histogram Y is sample count"
    html=path/(name+".html")
    scientific_axes(fig).write_html(str(html),include_plotlyjs=True,full_html=True)
    static,ax=plt.subplots(figsize=(6,6) if preset=="Action Diamond" else (8,5),layout="constrained")
    edges=None
    if kind=="histogram":
        arrays=[d["x"] for d in data.values()]
        finite=np.concatenate([a[np.isfinite(a)] for a in arrays])
        if not len(finite):
            plt.close(static)
            raise ValueError("所选变量没有有效 MC 值")
        edges=np.histogram_bin_edges(finite,bins=int(bins))
    for i,(key,values) in enumerate(data.items()):
        color=COLORS[i%len(COLORS)]
        if kind=="histogram":
            vals=values["x"][values["mask"]]
            ax.hist(vals,bins=edges,histtype="step",label=key,color=color)
            if len(vals):
                quantiles = np.percentile(vals, PERCENTILES)
                _static_percentile_lines(ax, quantiles, color)
                ax.text(.015,.98-i*.055,f"{key}: {_percentile_label(quantiles)}",
                        transform=ax.transAxes,va="top",color=color,fontsize=8)
            ax.set_ylabel("MC samples")
        else:
            mask=values["mask"]
            x_values, y_values = values["x"][mask], values["y"][mask]
            ax.scatter(x_values,y_values,s=3,alpha=.3,label=key,color=color,rasterized=True)
            if len(x_values):
                x_quantiles, y_quantiles = np.percentile([x_values, y_values], PERCENTILES, axis=1).T
                _static_percentile_lines(ax, x_quantiles, color, "x")
                _static_percentile_lines(ax, y_quantiles, color, "y")
                ax.text(.98, .98-i*.12, f"{key} · X: {_percentile_label(x_quantiles)}\nY: {_percentile_label(y_quantiles)}",
                        transform=ax.transAxes, ha="right", va="top", color=color, fontsize=8,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=.9, pad=2))
            ax.set_ylabel(specs[1].label)
    ax.set_xlabel(specs[0].label)
    if preset:
        ax.set_title(preset)
        ax.set_xlabel(fig.layout.xaxis.title.text)
        ax.set_ylabel(fig.layout.yaxis.title.text)
        ax.set_aspect("equal", adjustable="box")
    if preset == "Toomre Diagram":
        for xs, ys, label in _toomre_guides(plot_meta.get("toomre_vlsr_kms")):
            ax.plot(xs, ys, color="#475569", linestyle="--", linewidth=1, label=label)
    if preset == "Action Diamond":
        ax.plot(DIAMOND_X, DIAMOND_Y, color=DIAMOND_COLOR, linewidth=1.2)
        ax.yaxis.grid(False, which="both")
    if any(v is not None for v in limits["x"]):
        ax.set_xlim(left=limits["x"][0],right=limits["x"][1])
    if any(v is not None for v in limits["y"]):
        ax.set_ylim(bottom=limits["y"][0],top=limits["y"][1])
    static_scientific_axes(ax)
    ax.legend(loc="best" if kind=="histogram" else "lower left")
    png=path/(name+".png")
    static.savefig(png,dpi=180)
    plt.close(static)
    write_json(path/(name+"_expressions.json"),metadata)
    return html,png
